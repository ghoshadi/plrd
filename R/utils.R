# OLS cluster sandwich, shared by the curvature tests and cubic pilots.
cluster_vcov <- function(X, r, clusters, bread = chol2inv(qr.R(qr(X)))) {
  if(length(unique(clusters)) < 2L)
    stop("Clustered calibration requires at least two clusters in each regression; ",
         "supply Lipschitz.constant and diff.curvatures explicitly.", call. = FALSE)
  scores = rowsum(X * as.numeric(r), clusters, reorder = FALSE)
  crossprod(scores %*% bread)
}

cubic_coefficient <- function(fit, clusters = NULL) {
  if(!is.null(clusters) && fit$rank < length(stats::coef(fit)))
    stop("Insufficient running-variable support for a clustered cubic fit; ",
         "change seed/max.window or supply Lipschitz.constant and diff.curvatures.", call. = FALSE)
  s = summary(fit)$coeff["I(xc^3)", 1:2]
  if(!is.null(clusters)) {
    X = stats::model.matrix(fit)
    j = match("I(xc^3)", colnames(X))
    s[2] = sqrt(cluster_vcov(X, stats::residuals(fit), clusters)[j, j])
  }
  s
}

curvature_wald_pvalue <- function(b, V, test, clusters = NULL) {
  if(is.null(clusters))
    return(stats::pchisq(drop(crossprod(b[test], solve(V[test, test], b[test]))), length(test), lower.tail = FALSE))
  V = V[test, test, drop = FALSE]
  d = diag(V)
  message = "Insufficient independent cluster variation for the curvature Wald test; set diff.curvatures explicitly."
  if(length(test) >= length(unique(clusters)) || any(!is.finite(d) | d <= 0))
    stop(message, call. = FALSE)
  d = sqrt(d)
  z = b[test]/d
  solved = tryCatch(solve(V/outer(d, d), z), error = function(e) stop(message, call. = FALSE))
  stats::pchisq(drop(crossprod(z, solved)), length(test), lower.tail = FALSE)
}

#' Bias-adjusted Gaussian confidence intervals.
#'
#' @param max.bias Worst-case bias of estimate.
#' @param sampling.se Sampling error of estimate.
#' @param alpha Coverage probability of confidence interval.
#' @return Half-width of confidence interval.
#' @keywords internal
#' @noRd
get.plusminus = function(max.bias, sampling.se, alpha = 0.95) {
  if(sampling.se == 0) return(max.bias)
  rel.bias = max.bias/sampling.se
  zz = stats::uniroot(function(z) stats::pnorm(rel.bias - z) +
                        stats::pnorm(-rel.bias - z) + alpha - 1,
                      c(0, rel.bias - stats::qnorm((1 - alpha)/3)))$root
  zz * sampling.se
}
#'
#' Function estimating the Lipschitz constant for the conditional response functions
#'
#' @param y The outcomes.
#' @param x The running variable.
#' @param threshold The threshold for treatment.
#' @param diff.curvatures Whether we consider different curvatures before and after the threshold.
#' @param alpha.B Significance threshold we use in estimation of the Lipschitz constant.
#' @return Lipschitz constant for the conditional response functions.
#' @keywords internal
#' @noRd
get.Lipschitz.constant <- function(y, x, threshold,
                                   diff.curvatures = FALSE, alpha.B = 0.05, clusters = NULL){
  xc = x - threshold; w = xc >= 0
  if(!diff.curvatures){
    cubic_reg <- adaptive_cubic_fit(y, xc, clusters, include.discontinuity.at.cutoff = TRUE)
    s <- cubic_coefficient(cubic_reg$fit, clusters[cubic_reg$indices])
    B <- 6 * max(abs(s[1] + stats::qnorm(alpha.B/2) * s[2]),
                 abs(s[1] - stats::qnorm(alpha.B/2) * s[2]))
  } else {
    cubic_left <- adaptive_cubic_fit(y[!w], xc[!w], clusters[!w])
    cubic_right <- adaptive_cubic_fit(y[w], xc[w], clusters[w])
    s1 <- cubic_coefficient(cubic_left$fit, clusters[!w][cubic_left$indices])
    s2 <- cubic_coefficient(cubic_right$fit, clusters[w][cubic_right$indices])
    B1 <- 6 * max(abs(s1[1] + stats::qnorm(alpha.B/2) * s1[2]),
                  abs(s1[1] - stats::qnorm(alpha.B/2) * s1[2]))
    B2 <- 6 * max(abs(s2[1] + stats::qnorm(alpha.B/2) * s2[2]),
                  abs(s2[1] - stats::qnorm(alpha.B/2) * s2[2]))
    B <- max(B1, B2)
  }
  eps = stats::sd(y)/(100*(stats::sd(x)^3))
  max(B, eps)
}

# Validated GOF strata, formed separately on each side of the cutoff.
curvature_strata <- function(xc, clusters = NULL, min.bins = 8L){
  W = as.numeric(xc >= 0)

  # bins on each side: the distinct values of xc, or up to 50 quantile bins
  bins = integer(length(xc))
  for(side in if(min.bins == 1L) sort(unique(W)) else 0:1){
    i = which(W == side)
    v = abs(xc[i])
    if(length(unique(v)) <= 50){
      b = match(v, sort(unique(v)))
    } else {
      probs = seq(0, 1, length.out = min(50, floor(length(v)/5)) + 1)
      b = as.integer(cut(v, unique(stats::quantile(v, probs, names = FALSE)), include.lowest = TRUE))
    }
    b = match(b, sort(unique(b)))
    count.support = function(b){
      counts = tabulate(b)
      if(!is.null(clusters)){
        # Three distinct clusters also imply at least three observations.
        # Recount the union after merging; a cluster can span several bins.
        distinct = !duplicated(data.frame(bin = b, cluster = clusters[i]))
        counts = tabulate(b[distinct], nbins = length(counts))
      }
      counts
    }
    counts = count.support(b)
    while(length(counts) > 1L && length(counts) >= min.bins && any(counts < 3)){
      # Merge the first undersized bin with the next, or the previous bin at the end.
      small.bin = which(counts < 3)[1]
      neighbor = if(small.bin < length(counts)) small.bin + 1L else small.bin - 1L
      labels = sort(unique(b))
      b[b == labels[small.bin]] = labels[neighbor]

      # Renumber the remaining bins and update their sizes after each merge.
      b = match(b, sort(unique(b)))
      counts = count.support(b)
    }
    if(length(counts) < min.bins || any(counts < 3)){
      stop("Automatic validation of the linear CATE assumptions requires being able to create ",
           "at least ", min.bins, " distinct strata of the running variable on each side of the cutoff, ",
           "with at least 3 datapoints each",
           if(!is.null(clusters)) " and at least 3 distinct clusters each",
           ". To proceed, please set the diff.curvatures argument in ",
           "the plrd call to either TRUE or FALSE rather than NULL.", call. = FALSE)
    }
    bins[i] = 2 * b + side
  }
  bins
}

# Compare a cubic with additional bin indicators. An unestimable comparison
# returns NA, so it cannot be mistaken for a GOF nonrejection.
cubic_gof_pvalue <- function(y, Z, bins, clusters = NULL){
  levels = sort(unique(bins))
  # Bin IDs are even on the left and odd on the right: omit one per side.
  first = tapply(levels, levels %% 2, min)
  X = cbind(Z, 1 * outer(bins, setdiff(levels, first), `==`))
  fit = qr(X)
  columns = sort(fit$pivot[seq_len(fit$rank)])
  test = which(columns > ncol(Z))
  if(!length(test) || nrow(X) <= length(columns)) return(NA_real_)
  X = X[, columns, drop = FALSE]
  fit = qr(X)
  b = qr.coef(fit, y)
  r = qr.resid(fit, y)
  bread = chol2inv(qr.R(fit))
  if(is.null(clusters)){
    h = rowSums(qr.Q(fit)^2)
    if(any(1 - h <= 1e-8)) return(NA_real_)
    V = bread %*% crossprod(X * (r/(1 - h))) %*% bread
  } else {
    V = cluster_vcov(X, r, clusters, bread)
  }
  if(any(!is.finite(V)) || any(diag(V)[test] <= 0)) return(NA_real_)
  p = tryCatch(curvature_wald_pvalue(b, V, test, clusters),
               error = function(e) NA_real_)
  if(is.finite(p)) p else NA_real_
}

# Shrink only after GOF rejection, keeping the original sample-size floor and
# whole distance ties. Returned indices also align clusters for the final SE.
adaptive_cubic_fit <- function(y, xc, clusters = NULL,
                               include.discontinuity.at.cutoff = FALSE,
                               signif.gof = 0.01, shrink.fraction = 0.8,
                               sample.size.exponent = 0.9,
                               min.distinct.x = 6L, min.clusters = 2L){
  if(!is.numeric(signif.gof) || length(signif.gof) != 1L || !is.finite(signif.gof) ||
     signif.gof < 0 || signif.gof > 1)
    stop("'signif.gof' must be between 0 and 1.", call. = FALSE)
  if(!is.numeric(shrink.fraction) || length(shrink.fraction) != 1L || !is.finite(shrink.fraction) ||
     shrink.fraction <= 0 || shrink.fraction >= 1)
    stop("'shrink.fraction' must be strictly between 0 and 1.", call. = FALSE)
  if(!is.numeric(sample.size.exponent) || length(sample.size.exponent) != 1L ||
     !is.finite(sample.size.exponent) || sample.size.exponent < 0)
    stop("'sample.size.exponent' must be nonnegative and finite.", call. = FALSE)
  if(!is.numeric(min.distinct.x) || length(min.distinct.x) != 1L || !is.finite(min.distinct.x) ||
     min.distinct.x < 1 || min.distinct.x != floor(min.distinct.x))
    stop("'min.distinct.x' must be a positive integer.", call. = FALSE)
  if(!is.numeric(min.clusters) || length(min.clusters) != 1L || !is.finite(min.clusters) ||
     min.clusters < 2 || min.clusters != floor(min.clusters))
    stop("'min.clusters' must be an integer of at least 2.", call. = FALSE)
  fit_at = function(i){
    data = data.frame(y = y[i], xc = xc[i], w = as.numeric(xc[i] >= 0))
    if(include.discontinuity.at.cutoff) stats::lm(y ~ w * xc + I(xc^2) + I(xc^3), data = data) else
      stats::lm(y ~ xc + I(xc^2) + I(xc^3), data = data)
  }
  check_gof = function(fit, i){
    bins = tryCatch(curvature_strata(xc[i], clusters[i], min.bins = 1L),
                    error = function(e) NULL)
    p = if(is.null(bins)) NA_real_ else
      cubic_gof_pvalue(y[i], stats::model.matrix(fit), bins, clusters[i])
    data.frame(n = length(i), unique = length(unique(xc[i])),
               window = max(abs(xc[i])), gof.pvalue = p)
  }
  n0 = length(y)
  indices = seq_len(n0)
  fit = fit_at(indices)
  if(fit$rank < length(stats::coef(fit)) || stats::df.residual(fit) < 1L)
    stop("Insufficient running-variable support for a cubic pilot; ",
         "change seed/max.window or supply Lipschitz.constant.", call. = FALSE)
  if(!is.null(clusters) && length(unique(clusters)) < min.clusters)
    stop("A cubic pilot requires at least ", min.clusters, " clusters; supply Lipschitz.constant.", call. = FALSE)
  history = check_gof(fit, indices)
  pvalue = history$gof.pvalue
  stop.reason = NULL
  candidate.n = candidate.unique = candidate.window = NA_real_

  while(!is.na(pvalue) && pvalue <= signif.gof){
    target = floor(shrink.fraction * length(indices))
    radii = sort(unique(abs(xc[indices])))
    counts = tabulate(match(abs(xc[indices]), radii))
    eligible = which(cumsum(counts) <= target)
    if(!length(eligible)) {stop.reason = "no_smaller_window"; break}
    candidate.window = radii[max(eligible)]
    candidate = indices[abs(xc[indices]) <= candidate.window]
    candidate.n = length(candidate)
    candidate.unique = length(unique(xc[candidate]))
    if(candidate.n < n0^sample.size.exponent || candidate.unique < min.distinct.x){
      stop.reason = "sample_or_support_floor"; break
    }
    if(!is.null(clusters) && length(unique(clusters[candidate])) < min.clusters){
      stop.reason = "insufficient_candidate_clusters"; break
    }
    candidate.fit = fit_at(candidate)
    if(candidate.fit$rank < length(stats::coef(candidate.fit))){
      stop.reason = "rank_deficient_candidate"; break
    }
    if(stats::df.residual(candidate.fit) < 1L){
      stop.reason = "no_candidate_residual_df"; break
    }
    indices = candidate
    fit = candidate.fit
    history = rbind(history, check_gof(fit, indices))
    pvalue = utils::tail(history$gof.pvalue, 1)
  }
  if(is.null(stop.reason)) stop.reason = if(is.na(pvalue)) "gof_unavailable" else "gof_passed"
  list(fit = fit, indices = indices, n0 = n0, n = length(indices),
       unique = length(unique(xc[indices])), window = max(abs(xc[indices])),
       gof.pvalue = pvalue, stop.reason = stop.reason, history = history,
       candidate.n = candidate.n, candidate.unique = candidate.unique,
       candidate.window = candidate.window)
}

# Select the full model by five-fold prediction error, then test removing its
# quadratic interaction. The same selected spline is used under both models.
pretest_for_diff_curv <- function(y, xc, signif.curvature, num.bucket, clusters = NULL){
  fit_curvature_spline <- function(y, xc, spline.df) {
    boundary = range(xc)
    knots = stats::quantile(xc, seq_len(spline.df - 1L)/spline.df, names = FALSE)
    if(anyDuplicated(knots) || any(knots <= boundary[1] | knots >= boundary[2]))
      return(NULL)
    data = data.frame(y = y, xc = xc, w = as.numeric(xc >= 0))
    fit = stats::lm(y ~ splines::ns(xc, knots = knots, Boundary.knots = boundary) +
                     w + I(w * xc) + I(w * xc^2), data = data)
    if(fit$rank < length(stats::coef(fit)) || stats::df.residual(fit) < 1L)
      return(NULL)
    fit
  }

  unavailable = paste("Automatic curvature selection needs enough support for five-fold spline fits;",
                      "set diff.curvatures explicitly.")
  scale = max(abs(xc))
  if(!is.finite(scale) || scale == 0) stop(unavailable, call. = FALSE)
  xc = xc/scale
  groups = if(is.null(clusters)) seq_along(y) else match(clusters, unique(clusters))
  n.groups = max(groups)
  if(n.groups < 5L)
    stop("Five-fold curvature selection needs at least five independent observations or clusters; ",
         "set diff.curvatures explicitly.", call. = FALSE)
  folds = withr::with_seed(42, sample(rep(1:5, length.out = n.groups)))[groups]

  spline.df = 4:7
  cv.error = rep(Inf, length(spline.df))
  full.fits = vector("list", length(spline.df))
  for(j in seq_along(spline.df)) {
    full.fits[j] = list(fit_curvature_spline(y, xc, spline.df[j]))
    if(is.null(full.fits[[j]])) next
    error = numeric(5)
    for(fold in 1:5) {
      test = folds == fold
      fit = fit_curvature_spline(y[!test], xc[!test], spline.df[j])
      if(is.null(fit)) {
        error[] = Inf
        break
      }
      newdata = data.frame(xc = xc[test], w = as.numeric(xc[test] >= 0))
      prediction = stats::predict(fit, newdata)
      if(any(!is.finite(prediction))) {
        error[] = Inf
        break
      }
      error[fold] = sum((y[test] - prediction)^2)
    }
    cv.error[j] = sum(error)/length(y)
  }
  if(all(!is.finite(cv.error))) stop(unavailable, call. = FALSE)
  best = which.min(cv.error) # Ties favor the smaller spline.
  fit = full.fits[[best]]

  X = stats::model.matrix(fit)
  residual = stats::residuals(fit)
  bread = chol2inv(qr.R(fit$qr))
  pivot = order(fit$qr$pivot)
  bread = bread[pivot, pivot, drop = FALSE]
  if(is.null(clusters)) {
    leverage = stats::hatvalues(fit)
    if(any(1 - leverage < 1e-8)) stop(unavailable, call. = FALSE)
    V = bread %*% crossprod(X * (residual/(1 - leverage))) %*% bread
    df2 = stats::df.residual(fit)
  } else {
    V = cluster_vcov(X, residual, clusters, bread)
    df2 = n.groups - 1L
  }
  quadratic = match("I(w * xc^2)", names(stats::coef(fit)))
  variance = V[quadratic, quadratic]
  if(!is.finite(variance) || variance <= 0) stop(unavailable, call. = FALSE)
  statistic = unname(stats::coef(fit)[quadratic]^2/variance)
  p.value = stats::pf(statistic, 1, df2, lower.tail = FALSE)
  diff.curvatures = p.value <= signif.curvature
  list(diff.curvatures = diff.curvatures, separate.cubics = diff.curvatures, p.value = p.value,
       spline.df = spline.df[best], cv.error = stats::setNames(cv.error, spline.df),
       statistic = statistic, df1 = 1L, df2 = df2)
}

# Bias-aware test that the second derivatives on the two sides of the threshold are equal. The weights
# estimate their difference with the smallest worst-case MSE when the third derivative on each side is
# bounded as in get.Lipschitz.constant; returns TRUE when the test rejects at the given level.
bias_aware_pretest <- function(y, xc, level = 0.1, num.bucket, clusters = NULL){
  # third-derivative bound on each side and residual variance, from separate cubic fits
  w = xc >= 0
  left = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = !w)
  right = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = w)
  s = cbind(cubic_coefficient(left, clusters[!w]), cubic_coefficient(right, clusters[w]))
  B.side = pmax(6 * pmax(abs(s[1, ] + stats::qnorm(0.05/2) * s[2, ]), abs(s[1, ] - stats::qnorm(0.05/2) * s[2, ])),
                stats::sd(y)/(100*(stats::sd(xc)^3)))
  B = max(B.side)
  sigma.sq = (sum(stats::residuals(left)^2) + sum(stats::residuals(right)^2))/(length(y) - 8)

  # x scaled to [-1, 1]; buckets of x: its distinct values, or equal-width bins split at the threshold
  scale = max(abs(xc))
  x = xc/scale
  B.scaled = B * scale^3
  if(length(unique(x)) <= num.bucket){
    bucket = match(x, sort(unique(x)))
  } else {
    key = 2 * floor((x - min(x))/diff(range(x)) * (num.bucket - 1)) + (x >= 0)
    bucket = match(key, sort(unique(key)))
  }

  # weights are share * coefficient[bucket]; the variance of the estimate is sum(u^2) with
  # coefficient = root^-1 u, and the moment constraints on u are E u = e
  precision = rep(1/sigma.sq, length(x))
  bucket.precision = as.vector(rowsum(precision, bucket))
  share = precision/bucket.precision[bucket]
  K = length(bucket.precision)
  root = diag(sqrt(1/bucket.precision), K)
  constraint = t(rowsum(share * cbind(w, 1 - w, w * x, (1 - w) * x, w * x^2/2, (1 - w) * x^2/2), bucket))
  target = c(0, 0, 0, 0, 1, -1)
  scaled = t(backsolve(root, t(constraint), transpose = TRUE))
  row.norm = sqrt(rowSums(scaled^2))
  if(any(row.norm == 0) || qr(t(scaled))$rank != nrow(scaled)){
    stop("Insufficient running-variable support for the PLRD moment constraints. ",
         "Use more buckets or a less restrictive curvature model.")
  }
  E = scaled/row.norm
  e = target/row.norm

  # worst-case bias of the weights gamma, in units of B.scaled, and its gradient in gamma
  sides = lapply(list(which(x < 0), which(x >= 0)), function(idx){
    d = abs(x[idx])
    pos = which(d > 0)
    knots = sort(unique(d[pos]))
    list(idx = idx, d = d[pos], pos = pos, knots = knots, k = match(d[pos], knots))
  })
  worst.bias = function(gamma){
    value = 0
    gradient = numeric(length(x))
    for(j in 1:2){
      S = sides[[j]]
      knots = S$knots
      # between consecutive knots, the bias kernel is a quadratic q2 t^2 + q1 t + q0 in t from 0 to 1
      mass = as.vector(rowsum(gamma[S$idx][S$pos], S$k))
      tail.sum = function(v) rev(cumsum(rev(v)))
      start = c(0, utils::head(knots, -1))
      width = knots - start
      m0 = tail.sum(mass)
      m1 = tail.sum(mass * knots)
      m2 = tail.sum(mass * knots^2)
      q2 = width^2 * m0/2
      q1 = width * (start * m0 - m1)
      q0 = (m2 - 2 * start * m1 + start^2 * m0)/2
      # roots of each quadratic in [0, 1]
      size = pmax(abs(q2), abs(q1), abs(q0))
      size[size == 0] = 1
      s2 = q2/size
      s1 = q1/size
      s0 = q0/size
      tol = 32 * .Machine$double.eps
      r1 = r2 = numeric(length(knots))
      disc = s1^2 - 4 * s2 * s0
      quad = which(abs(s2) > tol & disc >= 0)
      sq = sqrt(pmax(disc[quad], 0))
      st = -0.5 * (s1[quad] + ifelse(s1[quad] >= 0, sq, -sq))
      r1[quad] = st/s2[quad]
      r2[quad] = ifelse(st != 0, s0[quad]/st, -s1[quad]/(2 * s2[quad]))
      lin = abs(s2) <= tol & abs(s1) > tol
      r1[lin] = -s0[lin]/s1[lin]
      r1[!is.finite(r1)] = 0
      r2[!is.finite(r2)] = 0
      r1 = pmin(1, pmax(0, r1))
      r2 = pmin(1, pmax(0, r2))
      # integral of the absolute kernel, piece by piece between the roots
      brk = cbind(0, pmin(r1, r2), pmax(r1, r2), 1)
      v = 0
      i0 = i1 = i2 = numeric(length(knots))
      for(l in 1:3){
        lo = brk[, l]
        up = brk[, l + 1]
        mid = (lo + up)/2
        sgn = sign((q2 * mid + q1) * mid + q0)
        p0 = up - lo
        p1 = (up^2 - lo^2)/2
        p2 = (up^3 - lo^3)/3
        v = v + sum(sgn * width * (q0 * p0 + q1 * p1 + q2 * p2))
        i0 = i0 + sgn * width * p0
        i1 = i1 + sgn * width * (start * p0 + width * p1)
        i2 = i2 + sgn * width * (start^2 * p0 + 2 * start * width * p1 + width^2 * p2)
      }
      c0 = cumsum(i0)
      c1 = cumsum(i1)
      c2 = cumsum(i2)
      g = numeric(length(S$idx))
      g[S$pos] = (S$d^2 * c0[S$k] - 2 * S$d * c1[S$k] + c2[S$k])/2
      value = value + B.side[j]/B * max(0, v)
      gradient[S$idx] = B.side[j]/B * g
    }
    list(value = value, gradient = gradient)
  }

  # cutting-plane minimization of the variance plus the squared worst-case bias: each iteration solves
  # a dual quadratic program over the current cuts (lower bound), evaluates the objective at its
  # projection onto the moment constraints (upper bound), and adds a cut from the bias gradient
  m = nrow(E)
  ineq = -seq_len(m)
  R = chol(tcrossprod(E))
  A = cbind(rbind(t(E), 0), c(rep(0, K), 1))
  bvec = c(e, 0)
  best = list(objective = Inf)
  lower = -Inf
  gap = Inf
  for(iteration in 1:1000){
    gram = crossprod(A)
    mult = tryCatch(quadprog::solve.QP(gram/2 + diag(1e-12 * max(diag(gram)), ncol(A)), bvec,
                                       diag(ncol(A))[, ineq, drop = FALSE], numeric(ncol(A) - m))$solution,
                    error = identity)
    if(inherits(mult, "error")){
      if(iteration == 1) stop("The primal optimizer failed: ", conditionMessage(mult))
      warning("The primal optimizer stopped at iteration ", iteration, " (", conditionMessage(mult),
              "); keeping its best weights, with relative gap ", signif(gap/max(best$objective, 1e-30), 3), ".",
              call. = FALSE)
      break
    }
    mult[ineq] = pmax(0, mult[ineq])
    z = drop(A %*% mult)/2
    lower = max(lower, sum(bvec * mult) - sum(z^2))
    u = z[seq_len(K)]
    u = u - drop(crossprod(E, backsolve(R, forwardsolve(t(R), drop(E %*% u) - e))))
    coefficient = backsolve(root, u)
    gamma = share * coefficient[bucket]
    bias = worst.bias(gamma)
    upper = sum(u^2) + (B.scaled * bias$value)^2
    if(upper < best$objective){
      best = list(gamma = gamma, bias.norm = bias$value, coefficient = coefficient, objective = upper)
    }
    gap = max(0, best$objective - lower)
    if(gap <= 1e-7 * max(best$objective, 1e-30)) break
    active = c(seq_len(m), m + which(mult[ineq] > 0))
    A = A[, active, drop = FALSE]
    bvec = bvec[active]
    cut = c(-B.scaled * backsolve(root, as.vector(rowsum(share * bias$gradient, bucket)), transpose = TRUE), 1)
    A = cbind(A, cut/sqrt(sum(cut^2)))
    bvec = c(bvec, 0)
  }
  if(max(abs(drop(constraint %*% best$coefficient) - target)) > 1e-7){
    stop("The optimizer did not satisfy the moment constraints.")
  }

  # estimate on the original scale, its HC3 (or clustered) standard error, and the bias-aware test
  a = best$gamma/scale^2
  nz = a != 0
  quad.fit = stats::lm(y ~ w * (xc + I(xc^2)), weights = a^2, subset = nz)
  se = if(is.null(clusters)) sqrt(sum(a[nz]^2 * stats::residuals(quad.fit)^2/(1 - stats::hatvalues(quad.fit))^2)) else
    sqrt(sum(rowsum(a[nz] * stats::residuals(quad.fit), clusters[nz])^2))
  abs(sum(a * y)) > get.plusminus(B * scale * best$bias.norm, se, 1 - level)
}

#' Extract plrd coefficient
#' @param object plrd object
#' @param ... Additional arguments (currently ignored).
#' @return A named vector with the plrd estimate.
#' @export
coef.plrd = function(object, ...) {
  c(estimate = object$tau.hat)
}

#' Print a plrd object
#' @param x plrd object
#' @param digits number of digits to print
#' @param percentage.cumulative.weights The percentage of the cumulative absolute weights to determine effective sample size
#' @param ... Additional arguments passed to print methods.
#' @return The plrd object, invisibly.
#' @export
print.plrd = function(x, digits = max(3, getOption("digits") - 3), percentage.cumulative.weights = 0.99, ...) {
  cat(paste0("Partially linear regression discontinuity inference: \n"))
  cat(paste0("Threshold: ", signif(x$threshold, digits), "\n"))
  cat(paste0("Lipschitz constant: ", signif(x$Lipschitz.constant, digits), "\n"))
  cat(paste0("Max bias: ", signif(x$max.bias, digits), "\n"))
  cat(paste0("Sampling SE: ", signif(x$sampling.se, digits), "\n"))
  cat(paste0("Effective sample size: ", signif(length(x$gamma[abs(x$gamma)<=stats::quantile(abs(x$gamma),percentage.cumulative.weights)]), digits), "\n"))
  cat(paste0("Confidence level: ", x$alpha * 100, "%", "\n"))
  cat("\n")
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' plrd summary
#' @param object plrd object
#' @param ... Additional arguments (currently ignored).
#' @return A data frame with the estimate, the confidence interval and the p-value.
#' @export
summary.plrd = function(object, ...) {
  out = data.frame(
    Estimate = object$tau.hat,
    `CI Lower` = object$ci.lower,
    `CI Upper` = object$ci.upper,
    `p-value` = object$pval,
    check.names = FALSE
  )
  rownames(out) = "RD Estimate"

  out
}

#' Fit a natural spline under a Lipschitz constraint
#'
#' @param y The outcomes.
#' @param x The centered running variable.
#' @param w Indicator for observations above the threshold.
#' @param spline.df Degrees of freedom of the natural spline.
#' @param B Lipschitz constant for the second derivative.
#' @param diff.curvatures Whether we consider different curvatures before and after the threshold.
#' @return A constrained spline fit and its prediction function.
#' @keywords internal
#' @noRd
fit_constrained_spline = function(y, x, w, spline.df, B, diff.curvatures) {
  if (spline.df < 2) stop("'spline.df' must be at least 2.")

  get_G = function(S) {
    knots = attr(S, "knots")
    bk = attr(S, "Boundary.knots")
    ak = sort(c(rep(bk, 4), knots))

    const = splines::splineDesign(
      ak, bk, ord = 4, derivs = c(2, 2)
    )[, -1, drop = FALSE]
    qrc = qr(t(const))

    breaks = c(bk[1], knots, bk[2])
    mid = (breaks[-length(breaks)] + breaks[-1]) / 2
    D3 = splines::splineDesign(
      ak, mid, ord = 4, derivs = rep(3, length(mid))
    )[, -1, drop = FALSE]

    list(
      G = t(qr.qty(qrc, t(D3)))[, -(1:2), drop = FALSE],
      breaks = breaks
    )
  }

  if (isTRUE(diff.curvatures)) {
    i0 = w == 0
    i1 = w == 1
    bk = range(x)

    # Separate spline bases
    S0 = splines::ns(x[i0], df = spline.df, Boundary.knots = bk)
    S1 = splines::ns(x[i1], df = spline.df, Boundary.knots = bk)
    p = spline.df

    s00 = drop(stats::predict(S0, 0))
    s10 = drop(stats::predict(S1, 0))

    Z0 = matrix(0, length(x), p)
    Z1 = matrix(0, length(x), p)
    Z0[i0, ] = sweep(S0, 2, s00)
    Z1[i1, ] = sweep(S1, 2, s10)
    Z = cbind(1, Z0, Z1)

    g0 = get_G(S0)
    g1 = get_G(S1)

    G0 = g0$G[g0$breaks[-length(g0$breaks)] < 0, , drop = FALSE]
    G1 = g1$G[g1$breaks[-1] > 0, , drop = FALSE]

    A = matrix(0, nrow(G0) + nrow(G1), ncol(Z))
    A[seq_len(nrow(G0)), 1 + seq_len(p)] = G0
    A[nrow(G0) + seq_len(nrow(G1)), 1 + p + seq_len(p)] = G1

  } else {
    S = splines::ns(x, df = spline.df)
    p = ncol(S)
    Z = cbind(1, S, w*x)

    g = get_G(S)
    A = matrix(0, nrow(g$G), ncol(Z))
    A[, 1 + seq_len(p)] = g$G
  }

  if (qr(Z)$rank < ncol(Z))
    stop("'spline.df' is too large for the available running-variable support.")

  beta = quadprog::solve.QP(
    Dmat = crossprod(Z),
    dvec = drop(crossprod(Z, y)),
    Amat = t(rbind(A, -A)),
    bvec = rep(-B, 2*nrow(A))
  )$solution

  predict.fun = function(x.new, w.new) {
    if (isTRUE(diff.curvatures)) {
      Z.new = cbind(
        1,
        (1-w.new) * sweep(stats::predict(S0, x.new), 2, s00),
        w.new * sweep(stats::predict(S1, x.new), 2, s10)
      )
    } else {
      Z.new = cbind(1, stats::predict(S, x.new), w.new*x.new)
    }
    drop(Z.new %*% beta)
  }

  list(coefficients = beta, predict = predict.fun)
}

#' Find the effective weight window
#'
#' Computes per-side distances from the threshold spanning the cumulative
#' absolute plrd weight mass up to (but not exceeding) the target share.
#' Treats the two sides independently which results in an asymmetric window.
#' Equal distances are kept together. If the nearest distance already exceeds
#' the target share, that distance is used; a share of one includes all nonzero weights.
#'
#' @param x plrd object
#' @param percentage.cumulative.weights Share of cumulative absolute weights to retain on each side.
#' @return A list with per-side distances (\code{l_below}, \code{l_above}) from the threshold.
#' @keywords internal
#' @noRd
find_weight_window <- function(x, percentage.cumulative.weights = 0.99) {
  if (length(percentage.cumulative.weights) != 1 ||
      !is.finite(percentage.cumulative.weights) ||
      percentage.cumulative.weights <= 0 || percentage.cumulative.weights > 1) {
    stop("`percentage.cumulative.weights` must be in (0, 1].")
  }

  # Use final observation weights, keeping all observations at a distance together.
  weight_quantile_distance <- function(side) {
    keep <- side & x$gamma != 0
    distance <- abs(x$X[keep] - x$threshold)
    mass <- abs(x$gamma[keep])
    if (!length(distance)) stop("No nonzero weights on one side of the threshold.")
    ord <- order(distance)
    distance <- distance[ord]
    last <- !duplicated(distance, fromLast = TRUE)
    cumulative <- cumsum(mass[ord])[last]
    distance <- distance[last]
    cum <- cumulative / utils::tail(cumulative, 1)
    idx <- which(cum <= percentage.cumulative.weights)
    i   <- if (length(idx)) idx[length(idx)] else 1
    distance[i]
  }

  l_below <- weight_quantile_distance(x$X < x$threshold)
  l_above <- weight_quantile_distance(x$X >= x$threshold)

  list(
    l_below = l_below,
    l_above = l_above
  )
}

#' Annotate the PLRD estimate in the plot
#'
#' Adds a curly brace marking the PLRD estimate.
#'
#' @param threshold The treatment threshold.
#' @param fit Constrained spline fit returned by \code{fit_constrained_spline()}.
#' @param tau.hat The PLRD point estimate.
#' @param width.mult Multiplicative factor controlling the horizontal width of
#' the curly brace.
#' @param col Color of the curly brace and PLRD annotation.
#' @return Returns \code{NULL}; draws directly on the current graphics device.
#' @keywords internal
#' @noRd
draw_tau_brace <- function(threshold, fit, tau.hat,
                           width.mult = 1, col = "#332288") {
  y0 = fit$predict(0, 0)
  y1 = fit$predict(0, 1) + tau.hat
  usr = graphics::par("usr"); pin = graphics::par("pin")
  xr = diff(usr[1:2]); yr = diff(usr[3:4])
  h = abs(y1 - y0)

  if (!is.finite(h) || h <= sqrt(.Machine$double.eps) *
      max(1, abs(y0), abs(y1))) return(invisible(NULL))

  yb = min(y0, y1); ym = (y0 + y1)/2
  dy = y1 - y0; d = .03*xr

  # Put the brace where the fitted curve locally moves away from the jump
  side = if (-sign(dy)*(fit$predict(-d, 0) - y0) >=
             sign(dy)*(fit$predict(d, 1) + tau.hat - y1)) -1 else 1

  bw = min(width.mult*.12*h*(xr/pin[1])/(yr/pin[2]),
           width.mult*.035*xr)

  bezier = function(p0, p1, p2, p3) {
    t = seq(0, 1, length.out = 40); s = 1-t
    cbind(s^3*p0[1] + 3*s^2*t*p1[1] + 3*s*t^2*p2[1] + t^3*p3[1],
          s^3*p0[2] + 3*s^2*t*p1[2] + 3*s*t^2*p2[2] + t^3*p3[2])
  }

  brace = rbind(
    bezier(c(0, 1),     c(.80, 1),   c(.72, .85), c(.72, .72)),
    bezier(c(.72, .72), c(.72, .58), c(.65, .54), c(1, .50))[-1, ],
    bezier(c(1, .50),   c(.65, .46), c(.72, .42), c(.72, .28))[-1, ],
    bezier(c(.72, .28), c(.72, .15), c(.80, 0),   c(0, 0))[-1, ]
  )

  graphics::lines(
    threshold + side*bw*brace[, 1],
    yb + h*brace[, 2],
    col = col, lwd = 1.8, xpd = NA
  )

  label = bquote(
    widehat(tau)[plain(plrd)] ~ "=" ~ .(formatC(tau.hat, format = "f", digits = 2))
  )

  label.x = threshold + side*(bw + .004*xr)
  label.width = graphics::strwidth(label, cex = 1.15, family = "mono")
  label.height = graphics::strheight(label, cex = 1.15, family = "mono")
  pad.x = .003*xr; pad.y = .12*label.height

  graphics::rect(
    label.x - (side < 0)*label.width - pad.x,
    ym - label.height/2 - pad.y,
    label.x + (side > 0)*label.width + pad.x,
    ym + label.height/2 + pad.y,
    col = grDevices::adjustcolor("white", alpha.f = .7),
    border = NA, xpd = NA
  )

  graphics::text(
    label.x, ym, label,
    adj = c(side < 0, .5),
    cex = 1.05, family = "mono",
    col = col, xpd = NA
  )

  invisible(NULL)
}

#' Plot a plrd object
#'
#' @description
#' We offer three plot types: "default", "weights", and "combined". These plots
#' are constructed post hoc to visualize different features of the fitted PLRD
#' procedure.
#'
#' The "default" option overlays the scatterplot of the original data with a
#' pair of black curves showing representative regression functions in our
#' data-driven function class. These curves are fitted for visualization and
#' are not used to compute the PLRD estimate.
#'
#' The "weights" option displays the fitted PLRD weights. It shows two sets of
#' weights since we use two-fold cross-fitting.
#'
#' The "combined" option displays both the default plot and the PLRD weights.
#'
#' The dashed line marks the threshold, and the dotted lines indicate the window
#' containing a specified percentage of the cumulative absolute PLRD weight mass
#' on each side of the threshold.
#'
#' @param x A fitted \code{plrd} object returned by \code{plrd()}.
#' @param type The type of plot to display: \code{"default"}, \code{"weights"},
#' or \code{"combined"}.
#' @param percentage.cumulative.weights Percentage of cumulative absolute PLRD
#' weight mass used to determine the displayed window on each side of the
#' threshold. The default is 0.99, providing a visual approximation to the
#' estimator's effective support. The window uses final observation weights and
#' includes the farthest whole distance group whose cumulative share does not
#' exceed this value, or the nearest group if none qualifies. A value of one
#' includes all nonzero-weight observations.
#' @param spline.df Degrees of freedom of the natural spline used to plot a
#' representative member of the data-driven function class, constrained to
#' satisfy the smoothness condition of PLRD.
#' @param annotate.tau If \code{TRUE}, marks the PLRD estimate with a curly
#' brace in the plot.
#' @param ... Additional graphical arguments to customize the plot, such as
#' \code{xlim}, \code{ylim}, \code{xlab}, \code{ylab} and \code{main}.
#' \code{col} may contain up to three colors for the two sides of the threshold
#' and the optional PLRD annotation. \code{pch} and \code{cex} may be scalars or
#' vectors of length two to customize the two sides of the threshold separately.
#' @return A list of plot coordinates for the main plot and the weight plot,
#' including the upper and lower bounds of the window containing the specified
#' percentage of cumulative absolute weights. The main plot coordinates are empty
#' for \code{type = "weights"}, which does not fit the outcome spline.
#' @export
plot.plrd = function(x,
                     type = "default",
                     percentage.cumulative.weights = .99,
                     spline.df = 3,
                     annotate.tau = FALSE, ...) {
  if (length(type) != 1 || is.na(type) ||
      !type %in% c("default", "weights", "combined")) {
    stop("Please select plot type among 'default', 'weights', or 'combined'.")
  }
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE) # restore par
  on.exit(graphics::layout(1), add = TRUE) # reset layout to 1 panel
  threshold <- x$threshold
  ge.threshold <- as.numeric(x$X >= threshold)

  # Window [x_lo, x_hi] holding the specified share of cumulative absolute weights on each side
  windows.effective.support  = find_weight_window(x, percentage.cumulative.weights)
  x_lo = threshold - windows.effective.support$l_below
  x_hi = threshold + windows.effective.support$l_above

  xx_left = xx_right = yy_left = yy_right = numeric(0)
  if (type != "weights") {
    # Only fit the outcome spline when its curves will be drawn.
    fit = fit_constrained_spline(
      y = x$Y - x$tau.hat * ge.threshold,
      x = x$X - threshold,
      w = ge.threshold,
      spline.df = spline.df,
      B = x$Lipschitz.constant,
      diff.curvatures = x$diff.curvatures
    )

    # Separate grids also support a zero-width window at the cutoff.
    xx_left  = seq(x_lo, threshold, length.out = 201)
    xx_right = seq(threshold, x_hi, length.out = 201)
    yy_left  = fit$predict(xx_left - threshold, 0)
    yy_right = fit$predict(xx_right - threshold, 1) + x$tau.hat
  }

  # Weight coordinates
  xs0 <- x$gamma.fun.0[[1]]
  ys0 <- x$gamma.fun.0[[2]]
  xs1 <- x$gamma.fun.1[[1]]
  ys1 <- x$gamma.fun.1[[2]]

  args = list(...)
  cols = c("#CC3311", "#009E73", "#332288")
  if ("col" %in% names(args)) {
    n.col = min(length(args$col), 3)
    cols[seq_len(n.col)] = args$col[seq_len(n.col)]
  }
  pch = if ("pch" %in% names(args)) rep(args$pch, length.out = 2) else NULL
  cex = if ("cex" %in% names(args)) rep(args$cex, length.out = 2) else c(.5, .5)
  args[c("col", "pch", "cex")] = NULL

  # Data, fitted curves, threshold, window and optional brace
  draw_data = function(width.mult) {
    graphics::points(
      x$X, x$Y,
      col = cols[ge.threshold + 1],
      pch = if (is.null(pch)) 1 else pch[ge.threshold + 1],
      cex = cex[ge.threshold + 1]
    )
    graphics::lines(xx_left,  yy_left,  col = 'black', lwd = 3)
    graphics::lines(xx_right, yy_right, col = 'black', lwd = 3)
    graphics::abline(v = threshold, lwd = 1.5, lty = 2)
    graphics::abline(v = c(x_lo, x_hi), lwd = 1.5, lty = 3)
    if(annotate.tau){
      draw_tau_brace(
        threshold,
        fit,
        x$tau.hat,
        width.mult = width.mult,
        col = cols[3]
      )
    }
  }

  # Weights as points, or as interpolating splines when there are at most 40 distinct values
  draw_weights = function() {
    if (length (unique(c(xs0, xs1))) > 40) {
      graphics::points(
        xs0, ys0,
        col = cols[1],
        pch = if (is.null(pch)) 20 else pch[1],
        cex = cex[1]
      )
      graphics::points(
        xs1, ys1,
        col = cols[2],
        pch = if (is.null(pch)) 20 else pch[2],
        cex = cex[2]
      )
    } else {
      for (j in split(seq_along(xs0), cumsum(c(TRUE, diff(xs0) <= 0))))
        graphics::lines(stats::spline(xs0[j], ys0[j], n = 20 * length(j)), col = cols[1], lwd = 1)
      for (j in split(seq_along(xs1), cumsum(c(TRUE, diff(xs1) <= 0))))
        graphics::lines(stats::spline(xs1[j], ys1[j], n = 20 * length(j)), col = cols[2], lwd = 1)
    }
    graphics::abline(v = c(x_lo, x_hi), lwd = 1.5, lty = 3)
    graphics::abline(v = threshold, lwd = 1.5, lty = 2)
    graphics::abline(h = 0, lwd = 1.5, lty = 2)
  }

  if (is.null(dim(x$gamma))) {
    if (!"xlim" %in% names(args)) args$xlim = if (type == "weights") range(xs0, xs1) else range(x$X)
    if (!"ylim" %in% names(args)) args$ylim = if (type == "weights") range(ys0, ys1) else range(x$Y)
    if (!"xlab" %in% names(args)) args$xlab = "X (running variable)"
    if (!"ylab" %in% names(args)) args$ylab = if (type == "weights") expression("plrd weights " ~ hat(gamma)(X)) else "Y (response)"
    args$x = NA; args$y = NA
    if(type == "default"){
      graphics::layout(matrix(1))
      graphics::par(mar = c(4.5, 4.5, 2, 2))
      do.call(graphics::plot, args)
      draw_data(width.mult = 1)
    } else if (type == "weights"){
      graphics::layout(matrix(1))
      graphics::par(mar = c(4.5, 4.5, 2, 2))
      do.call(graphics::plot, utils::modifyList(args, list(type = "n")))
      draw_weights()
    } else if (type == "combined"){
      graphics::layout(matrix(1:2, ncol = 1), heights = c(4, 3.5))
      graphics::par(mar = c(0, 4.5, 2, 2))
      do.call(graphics::plot, utils::modifyList(args, list(xaxt = "n", yaxt = "n")))
      graphics::axis(2, las = 1)
      draw_data(width.mult = 1.25)
      graphics::par(mar = c(4.5, 4.5, 0, 2))
      plot(
        NA, type = "n",
        xlim = args$xlim,
        ylim = range(ys0, ys1),
        xlab = args$xlab,
        ylab = expression(hat(gamma)(X)),
        yaxt="n"
      )
      graphics::axis(2, at = pretty(range(ys0, ys1), n = 4),
                     las = 1, cex.axis = 0.9)
      draw_weights()
    } else {
      stop("Please select plot type among 'default', 'weights', or 'combined'.")
    }
  } else {
    stop("Corrupted object.")
  }
  invisible(list(
    main = list(
      x_coordinates = c(xx_left, xx_right),
      y_coordinates = c(yy_left, yy_right)),
    gamma = list(
      x_coordinates = c(xs0, xs1),
      y_coordinates = c(ys0, ys1),
      weight_window = c(x_lo, x_hi))
  ))
}

#' Compute MSE-optimal Imbens-Kalyanaraman bandwidth for a sharp RD.
#'
#' This convenience function computes weights using the Imbens-Kalyanaraman bandwidth procedure.
#'
#' @param Y The outcomes.
#' @param X The running variable.
#' @param threshold The threshold.
#' @param kernel The kernel type used to construct weights within the bandwidth.
#'
#' @return A list containing the sample weights along with optimal bandwidth.
#'
#' @references Imbens, G., and Kalyanaraman, K. (2012).
#'  Optimal Bandwidth Choice for the Regression Discontinuity Estimator.
#'  The Review of Economic Studies, 79(3).
#'
#' @examples
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = IK_bandwidth(Y, X, threshold)
#'
#' @export
IK_bandwidth <- function(Y, X, threshold,
                         kernel = c("triangular", "uniform", "epanechnikov")) {
  if (length(Y) != length(X)) stop("'Y' and 'X' must have the same length.")
  if (threshold >= max(X) || threshold <= min(X))
    stop("RD threshold is outside the running variable range.")

  kernel <- match.arg(kernel)
  x <- X - threshold; n <- length(x)
  left <- x < 0; right <- !left

  # Density and conditional variances at the threshold
  h1 <- 1.84 * stats::sd(x) * n^(-1/5)
  i.min <- left & x >= -h1
  i.plus <- right & x <= h1
  n1 <- c(sum(i.min), sum(i.plus))
  if (any(n1 <= 1)) stop("Insufficient observations near discontinuity.")

  sigma2 <- c(stats::var(Y[i.min]), stats::var(Y[i.plus]))
  fc <- sum(n1) / (2 * n * h1)

  # Pilot third derivative and bandwidths for second derivatives
  m3 <- 6 * unname(stats::lm.fit(cbind(1, right, x, x^2, x^3), Y)$coefficients[5])
  if (is.na(m3))
    stop("The IK cubic pilot regression is rank-deficient.")

  h2 <- 7200^(1/7) *
    (sigma2 / (fc * m3^2))^(1/7) *
    c(sum(left), sum(right))^(-1/7)

  i.min <- left & x >= -h2[1]
  i.plus <- right & x <= h2[2]
  n2 <- c(sum(i.min), sum(i.plus))
  if (any(n2 <= 2)) stop("Insufficient observations near discontinuity.")

  m2 <- c(
    2 * unname(stats::lm.fit(cbind(1, x[i.min], x[i.min]^2), Y[i.min])$coefficients[3]),
    2 * unname(stats::lm.fit(cbind(1, x[i.plus], x[i.plus]^2), Y[i.plus])$coefficients[3])
  )

  if (is.na(m2[1]))
    stop("The IK quadratic pilot regression is rank-deficient below the threshold.")
  if (is.na(m2[2]))
    stop("The IK quadratic pilot regression is rank-deficient above the threshold.")

  # Regularization and optimal bandwidth
  r <- 2160 * sigma2 / (n2 * h2^4)
  CK <- switch(kernel,
               triangular   = 480^(1/5),
               uniform      = 144^(1/5),
               epanechnikov = (284160 / 847)^(1/5)
  )

  h.opt <- CK *
    (sum(sigma2) / (fc * ((m2[2] - m2[1])^2 + sum(r))))^(1/5) *
    n^(-1/5)

  if (h.opt <= 0)
    stop("The calculated IK bandwidth is not positive.")

  if (!is.finite(h.opt))
    stop("The calculated IK bandwidth is not finite.")

  # Kernel weights, normalized to sum to one
  u <- abs(x / h.opt)
  weights <- switch(kernel,
                    triangular   = pmax(1 - u, 0),
                    uniform      = as.numeric(u <= 1),
                    epanechnikov = pmax(1 - u^2, 0)
  )

  list(
    bandwidth = unname(h.opt),
    weights = weights / sum(weights)
  )
}
