#' plrd: Partially Linear Regression Discontinuity Inference
#'
#' Optimized estimation and bias-aware inference for treatment effects identified by regression discontinuities
#' under a partially linear model as proposed by Ghosh, Imbens and Wager (2025).
#'
#' @param Y The outcomes.
#' @param X The running variable.
#' @param threshold Sharp Regression Discontinuity threshold "c" at which CATE is to be estimated.
#' @param max.window Maximum distance from the cutoff used for calibration and estimation.
#' Default (NULL) is rdrobust's default (mserd) first-stage bandwidth for p = 1. If the cubic fit for
#' the curvature bound fails on this default window, the whole range of X is used, with a warning.
#' @param W The treatment indicator. Only sharp RD is supported for now, so supplied
#' indicators must match `X >= threshold` or execution halts. Default is NULL.
#' @param Lipschitz.constant A Lipschitz bound for the second derivative of mu_w(x) = E(Y(w) | X = x).
#' If NULL, it is estimated for each fold of a two-fold split of the window from a cubic fit on the other
#' fold, as the absolute fitted third derivative (6 times the x^3 coefficient) plus 1.96 times its HC3
#' standard error (cluster-robust with clusters), and at least sd(Y)/(100 sd(X)^3). With different
#' curvatures, separate cubics are fit on the two sides and the larger of the two bounds is used; otherwise
#' the fit is y ~ w * (1 + xc) + I(xc^2) + I(xc^3).
#' @param sigma.sq An estimate of the homoskedastic variance of Y conditional on X.
#' @param alpha Coverage probability of confidence intervals.
#' @param diff.curvatures Set true if user believes the curvatures are different before and after the threshold c.
#' If NULL, an HC3 F-test of the treatment-by-x^2 interaction in y ~ w * (1 + xc + I(xc^2)) + I(xc^3) on the
#' window decides; if it does not reject, the same interaction is tested in a natural-spline model on the full
#' sample, or on the window when max.window is supplied (spline degrees of freedom 4 to 7, chosen by five-fold
#' cross-validation), and diff.curvatures is TRUE
#' if either test rejects. With clusters, the tests use the cluster sandwich and cluster degrees of freedom.
#' @param signif.curvature Significance level of the curvature F-tests. Default is 0.01.
#' @param bin.width Bin width for discrete approximation.
#' @param num.bucket Number of bins for discrete approximation. Can only be used if bin.width = NULL.
#' @param use.spline Whether non-parametric components should be modeled as cubic splines
#'                   in order to reduce the number of optimization parameters, and potentially
#'                   improving computational performance.
#' @param spline.df Number of degrees of freedom (per running variable) used for spline computation. Default (NULL) is 40.
#' @param seed Random seed for the sample splits. Applied through `withr::with_seed()` so that the user's random number state is left unchanged.
#' @param use.homoskedastic.variance Whether confidence intervals should be built assuming homoskedasticity. As default we use FALSE (i.e., use heteroskedastic standard errors).
#' @param verbose Whether the optimizer should print progress information.
#' @param clusters Optional vector of cluster labels, aligned with Y and X. With
#' clusters, leave use.homoskedastic.variance = FALSE. Default is NULL
#' (independent observations).
#' @param rho Working within-cluster correlation for choosing weights, a number
#' in [0, 1). Default is 0.5; ignored when clusters is NULL.
#' @details
#' With clusters, cross-fitting keeps whole clusters together. Weights use the
#' working covariance sigma.sq * ((1 - rho) * I + rho * Z * t(Z)), where Z is the
#' cluster membership matrix. The reported sampling standard error instead uses
#' the cluster sandwich based on signed out-of-fold residual scores
#' (CR0), so rho is a tuning parameter rather than an inference assumption.
#' This is inference for many independent clusters; no few-cluster adjustment
#' is made. At least two clusters must remain after max.window filtering, and
#' each sampled fold must have at least three distinct X values on each side.
#' Automatic curvature tests and the standard error in the curvature bound use cluster-robust
#' covariance estimates when clusters are supplied. If a test lacks
#' independent cluster variation, supply diff.curvatures explicitly.
#' sigma.sq is a working
#' marginal noise scale. Weight plots display bin-average weights;
#' individual observation weights are available in gamma.
#' @return A trained plrd object containing the PLRD estimator, half width of confidence interval and other auxiliary objects such as MSE-optimal weights, worst-case bias, Lipschitz constant, etc.
#'
#' @references Ghosh, A., Imbens, G., & Wager, S. (2025).
#' PLRD: Partially Linear Regression Discontinuity Inference.
#' arXiv preprint arXiv:2503.09907.
#'
#' Noack, C., Olma, T., & Rothe, C. (2026). Inference in Regression
#' Discontinuity Designs with Clustered Data. arXiv preprint arXiv:2603.18870.
#'
#' @examples
#' \donttest{
#' # Simple example of regression discontinuity design
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = plrd(Y, X, threshold)
#' print(out)
#' plot(out)
#' }
#'
#' @export
plrd <- function (Y, X, threshold, W = NULL,
                  max.window = NULL,
                  Lipschitz.constant = NULL,
                  sigma.sq = NULL,
                  alpha = 0.95,
                  diff.curvatures = NULL,
                  signif.curvature = 0.01,
                  bin.width = NULL,
                  num.bucket = 400,
                  use.spline = TRUE,
                  spline.df = NULL,
                  seed = 42,
                  use.homoskedastic.variance = FALSE,
                  verbose = FALSE,
                  clusters = NULL,
                  rho = 0.5)
  {
  if (!is.null(clusters)) {
    if (!is.atomic(clusters) || !is.null(dim(clusters)) ||
        length(clusters) != length(Y) || anyNA(clusters))
      stop("'clusters' must be a vector without missing values, aligned with Y.")
    if (length(rho) != 1L || !is.numeric(rho) || !is.finite(rho) || rho < 0 || rho >= 1)
      stop("'rho' must be a finite number in [0, 1).")
    if (use.homoskedastic.variance)
      stop("'use.homoskedastic.variance' must be FALSE with clusters.")
  }
  # Input checks:
  X = as.vector(X); Y = as.vector(Y)
  if(length(X)!=length(Y)){
    stop("Running variable (X) and response (Y) cannot have different lengths!")
  }
  if(anyNA(Y) || anyNA(X)){
    stop("Please remove any NA values present in X or Y.")
  }
  if((threshold < range(X)[1])||(threshold > range(X)[2])){
    stop("Threshold must be within the range of the running variable.")
  }

  if(!is.null(W)){
    W = as.vector(W)
    if(length(W) != length(X) || !(is.numeric(W) || is.logical(W)) ||
       anyNA(W) || any(W != as.integer(X >= threshold))){
      stop("Only sharp RD is supported for now: W must match X >= threshold.")
    }
  }
  W = as.integer(X >= threshold)

  if(sum(X == threshold) > 0){
    message("Detected observations with running variable equal to the threshold; assigning them to the treated group.")
  }

  # Window: rdrobust's default (mserd) first-stage bandwidth for p = 1, unless max.window is given
  user.window = !is.null(max.window)
  window = rep(if(user.window) max.window else rdrobust_d_bw(Y, X, threshold, clusters), 2)
  max.window = max(window)
  X.orig = X; Y.orig = Y; clusters.orig = clusters
  eff.indices = which(X - threshold >= -window[1] & X - threshold <= window[2])
  X = X[eff.indices]; Y = Y[eff.indices]; W = W[eff.indices]
  clusters = clusters[eff.indices]

  df = data.frame(Y = Y, Xc = X - threshold, W = W)
  scale.Y = diff(range(df$Y)); Y.scaled = df$Y/scale.Y
  X.scaled = threshold + (df$Xc)/max.window
  if(!is.null(bin.width)) bin.width = bin.width/max.window
  if(is.null(dim(X.scaled))) X.scaled = matrix(X.scaled, ncol = 1)
  n = length(Y)
  cluster.id = if (is.null(clusters)) seq_len(n) else match(clusters, unique(clusters))
  num.clusters = max(cluster.id)
  if (!is.null(clusters) && num.clusters < 2L) stop("At least two clusters must remain in max.window.")

  # five folds for the spline pre-test: one split of the units (observations or clusters) in the window and, when
  # the test runs on the full sample, a separate split of the units entirely outside it
  folds5 = withr::with_seed(seed = seed, sample(rep(1:5, length.out = num.clusters)))[cluster.id]
  full.ids = if (is.null(clusters.orig)) seq_along(Y.orig) else match(clusters.orig, unique(clusters.orig))
  folds.full = folds5[match(full.ids, full.ids[eff.indices])]
  outside = which(is.na(folds.full))
  if (length(outside)) {
    new.ids = unique(full.ids[outside])
    folds.full[outside] = withr::with_seed(seed = seed, sample(rep(1:5, length.out = length(new.ids))))[match(full.ids[outside], new.ids)]
  }
  # one random split of the window into two folds for cross-fitting
  K = 2
  folds = withr::with_seed(seed = seed, sample(rep(1:K, length.out = num.clusters)))[cluster.id]
  fold.idx = lapply(1:K, function(k) which(folds == k))
  if (!is.null(clusters)) {
    for (idx in fold.idx) {
      support = vapply(0:1, function(w) length(unique(X[idx][W[idx] == w])), integer(1))
      if (any(support < 3L)) stop("Each fold needs three distinct X values on each side; try another seed or max.window.")
    }
  }

  # pre-test: cubic test on the whole window, then, unless it rejects, the spline test on the full sample (on the
  # window when max.window is supplied)
  pretest.pvalue = spline.pvalue = NA_real_
  if(is.null(diff.curvatures)){
    cubic = tryCatch(cubic_pretest(Y, df$Xc, signif.curvature, clusters), error = function(e) NULL)
    if(!is.null(cubic)) pretest.pvalue = cubic$p.value
    if(isTRUE(cubic$diff.curvatures)) {
      diff.curvatures = TRUE
    } else {
      spline = tryCatch(if(user.window) pretest_for_diff_curv_spline(Y, df$Xc, signif.curvature, seed, clusters, folds5) else
                          pretest_for_diff_curv_spline(Y.orig, X.orig - threshold, signif.curvature, seed, clusters.orig, folds.full),
                        error = function(e) NULL)
      if(!is.null(spline)) spline.pvalue = spline$p.value
      diff.curvatures = (if(is.null(spline)) NA else spline$diff.curvatures) | (if(is.null(cubic)) NA else cubic$diff.curvatures)
    }
    if(is.na(diff.curvatures))
      stop("Curvature selection unavailable; set diff.curvatures explicitly.", call. = FALSE)
  }

  # cubic model for the bound: separate cubics with different curvatures, shared x^2 and x^3 terms otherwise;
  # for each fold, the fit on the other fold gives the bound, the variance and, by prediction, this fold's residuals
  xs = as.vector(X.scaled) - threshold
  # floor on the bound, from the full sample, in the units of the cubic fits
  eps = (stats::sd(Y.orig)/scale.Y)/(100*(stats::sd(X.orig)/max.window)^3)
  resid = numeric(n)
  B.fold = sigma.sq.fold = vector("list", K)
  for (k in 1:K) {
    idx = fold.idx[[k]]; out = setdiff(seq_len(n), idx)
    oof = tryCatch(half_fit(Y.scaled[out], xs[out], diff.curvatures, eps, clusters[out]), error = function(e) e)
    # if the cubic fit fails on the default window, warn and rerun plrd with the whole range of X as the window
    if (inherits(oof, "error")) {
      if (user.window) stop(oof)
      warning("Cubic fit failed on the default window; using the whole range of X.", call. = FALSE)
      cl = match.call(); cl$max.window = max(abs(X.orig - threshold))
      return(eval(cl, parent.frame()))
    }
    resid[idx] = Y.scaled[idx] - stats::predict(oof$fit, newdata = data.frame(xc = xs[idx], w = as.numeric(xs[idx] >= 0)))
    B.side = if(is.null(Lipschitz.constant)) oof$B.side else rep(Lipschitz.constant * (max.window^3) / scale.Y, 2)
    # the larger of the two sides' bounds
    B.fold[[k]] = rep(max(B.side), 2)
    sigma.sq.fold[[k]] = if(is.null(sigma.sq)) oof$sigma.sq else sigma.sq/scale.Y^2
  }

  if(verbose) message("Estimated Lipschitz constant for curvature for cross-fitting folds:",
                          paste(round(sapply(B.fold, `[`, 1)*scale.Y/(max.window^3),3), collapse = " ")) # Adjusted for scaling

  if(is.null(spline.df)) spline.df = 40

  outs = lapply(1:K, function(k) plrd.optim(Y = Y.scaled[fold.idx[[k]]],
                         X = X.scaled[fold.idx[[k]]],
                         threshold = threshold,
                         Lipschitz.constant = B.fold[[k]],
                         sigma.sq = sigma.sq.fold[[k]],
                         diff.curvatures = diff.curvatures,
                         alpha = alpha,
                         bin.width = bin.width,
                         num.bucket = num.bucket,
                         use.spline = use.spline,
                         spline.df = spline.df,
                         use.homoskedastic.variance = use.homoskedastic.variance,
                         verbose = verbose, clusters = clusters[fold.idx[[k]]], rho = rho))

  tau.hat = mean(sapply(outs, `[[`, "tau.hat")) * scale.Y
  max.bias = mean(sapply(outs, `[[`, "max.bias")) * scale.Y
  Lipschitz.constant = Reduce(`+`, B.fold)/K * scale.Y / (max.window^3)
  if(length(unique(Lipschitz.constant)) == 1) Lipschitz.constant = Lipschitz.constant[1]
  gamma = rep(0, n)
  for (k in 1:K) gamma[fold.idx[[k]]] = outs[[k]]$gamma/K
  sigma.sq = mean(unlist(sigma.sq.fold)) * (scale.Y^2)
  if (use.homoskedastic.variance) {
    se.hat.tau = sqrt(sum(gamma^2 * sigma.sq))
  } else if (is.null(clusters)) {
    # standard error with each fold's residuals predicted from the cubic fit on the other fold
    se.hat.tau = sqrt(sum(gamma^2 * (scale.Y * resid)^2))
  } else {
    se.hat.tau = sqrt(sum(rowsum(gamma * scale.Y * resid, clusters)^2))
  }

  tau.plusminus = get.plusminus(max.bias, se.hat.tau, alpha)
  gamma.fun.0 = do.call(rbind, lapply(outs, `[[`, "gamma.fun.0"))
  gamma.fun.1 = do.call(rbind, lapply(outs, `[[`, "gamma.fun.1"))
  gamma.fun.0[[1]] = (gamma.fun.0[[1]] - threshold)*max.window+threshold
  gamma.fun.1[[1]] = (gamma.fun.1[[1]] - threshold)*max.window+threshold

  rel.bias <- max.bias / se.hat.tau
  z.obs    <- abs(tau.hat) / se.hat.tau
  pval = if(se.hat.tau == 0) as.numeric(abs(tau.hat) <= max.bias) else stats::pnorm(rel.bias - z.obs) + stats::pnorm(-rel.bias - z.obs)

  ci.lower = tau.hat - tau.plusminus
  ci.upper = tau.hat + tau.plusminus

  gamma.out = rep(0, length(Y.orig))
  gamma.out[eff.indices] = gamma

  # Creating the list to return
  ret = list(tau.hat = tau.hat,
             max.bias = max.bias,
             sampling.se = se.hat.tau,
             ci.lower = ci.lower,
             ci.upper = ci.upper,
             pval = pval,
             alpha = alpha,
             tau.plusminus = tau.plusminus,
             gamma = gamma.out,
             gamma.fun.0 = gamma.fun.0,
             gamma.fun.1 = gamma.fun.1,
             Lipschitz.constant = Lipschitz.constant,
             max.window = max.window,
             window = window,
             n.window = n,
             threshold = threshold,
             Y = Y.orig,
             X = X.orig,
             W = as.integer(X.orig>=threshold),
             diff.curvatures = diff.curvatures,
             pretest.pvalue = pretest.pvalue,
             spline.pvalue = spline.pvalue,
             sigma.sq = sigma.sq
  )
  if (!is.null(clusters.orig)) {
    ret$clusters = clusters.orig
    ret$rho = rho
  }
  class(ret) = "plrd"
  return(ret)
}

#' plrd.optim: The optimizer we use to implement plrd with cross-fitting
#'
#' @param Y The outcomes.
#' @param X The running variable.
#' @param threshold Sharp Regression Discontinuity threshold "c" at which CATE is to be estimated.
#' @param W The treatment indicators, default is set as NULL for sharp RDD.
#' @param Lipschitz.constant A Lipschitz bound for the second derivative of mu_w(x) = E(Y(w) | X = x).
#' @param sigma.sq An estimate of the homoskedastic variance of Y conditional on X
#' @param diff.curvatures Set true if user believes the curvatures are different before and after the threshold c.
#' @param alpha Coverage probability of confidence intervals.
#' @param bin.width Bin width for discrete approximation.
#' @param num.bucket Number of bins for discrete approximation. Can only be used if bin.width = NULL.
#' @param use.spline Whether non-parametric components should be modeled as cubic splines
#'                   in order to reduce the number of optimization parameters, and potentially
#'                   improving computational performance.
#' @param spline.df Number of degrees of freedom (per running variable) used for spline computation.
#' @param use.homoskedastic.variance Whether confidence intervals should be built assuming homoskedasticity.
#' @param verbose whether the optimizer should print progress information
#' @param clusters Optional cluster labels for this fold.
#' @param rho Working within-cluster correlation.
#'
#' @return Parts of the desired plrd object for the specific sample split
#'
#' @keywords internal
#' @noRd
plrd.optim <- function (Y = NULL, X = NULL, threshold = NULL, W = NULL,
                        Lipschitz.constant = NULL,
                        sigma.sq = NULL,
                        diff.curvatures = FALSE,
                        alpha = NULL,
                        bin.width = NULL,
                        num.bucket = NULL,
                        use.spline = TRUE,
                        spline.df = NULL,
                        use.homoskedastic.variance = FALSE,
                        verbose = FALSE, clusters = NULL, rho = 0.5) {
  if(is.null(W)){
    W = as.numeric(X >= threshold)
  }

  # Homoscedastic estimation of sigma.sq
  if(is.null(dim(X))) X = matrix(X, ncol = 1)
  if(is.null(sigma.sq)){
    sigma.sq = summary(stats::lm(Y ~ X * W))$sigma^2
  }

  if(is.null(Lipschitz.constant)){
    Lipschitz.constant = get.Lipschitz.constant(Y, X, threshold, clusters = clusters)
  }

  # Binning X to num.bucket many bins
  if(is.null(bin.width)) bin.width = (max(X[, 1]) - min(X[, 1]))/num.bucket
  # Anchoring at the cutoff preserves existing cells when the range expands.
  grid.range = (range(X[, 1]) - threshold)/bin.width
  # Roundoff at an integer endpoint must not add a bin and move spline knots.
  nearest = round(grid.range)
  close = abs(grid.range - nearest) <= 1e-8
  grid.range[close] = nearest[close]
  grid.index = seq(floor(grid.range[1]), ceiling(grid.range[2]))
  xx.grid = threshold + grid.index * bin.width
  breaks = c(xx.grid - bin.width/2, utils::tail(xx.grid, 1) + bin.width/2)
  num.bucket = length(xx.grid)
  xx.grid = matrix(xx.grid, ncol = 1) # grid points x.0, ..., x.n are the bin centers
  xx.centered = matrix(xx.grid - threshold, ncol = 1)
  zeroed.idx = max(which(xx.centered < 0)) + c(0, 1, 2) # where the grid crosses the threshold

  idx.to.bucket = as.numeric(cut(X[, 1], breaks = breaks)) # bin of each observation
  fact = factor(idx.to.bucket, levels = as.character(1:num.bucket)) # labeling as factors
  bucket.map = Matrix::sparse.model.matrix(~fact + 0, transpose = TRUE)

  X.counts = as.numeric(bucket.map %*% rep(1, length(W))) # number of X's in each bin
  W.counts = as.numeric(bucket.map %*% W) # number of X's in each bin past the threshold
  realized.idx.0 = which(X.counts > W.counts) # bins with observations below the threshold
  realized.idx.1 = which(W.counts > 0) # bins with observations at or above the threshold
  num.realized.0 = length(realized.idx.0)
  num.realized.1 = length(realized.idx.1)
  selector.0 = Matrix::Diagonal(num.bucket, 1)[realized.idx.0, ] # rows realized.idx.0 of the N x N identity
  selector.1 = Matrix::Diagonal(num.bucket, 1)[realized.idx.1, ] # rows realized.idx.1 of the N x N identity
  centering.matrix = Matrix::sparseMatrix(dims = c(length(zeroed.idx), num.bucket),
                                          i = 1:length(zeroed.idx), j = zeroed.idx,
                                          x = rep(1, length(zeroed.idx))) # sparse 3xN with Id.3 in the zeroed place
  if(use.spline){
    # Cubic B-spline basis
    basis.mat.raw = splines::bs(xx.grid, degree = 3, df = spline.df, intercept = TRUE)
    class(basis.mat.raw) = "matrix"
    basis.mat = Matrix::Matrix(basis.mat.raw)
  }
  else{
    basis.mat = diag(num.bucket)
  }

  # Third differences of a cubic spline are constant when their four grid
  # points share a knot interval. Keep one such row per interval and every
  # knot-crossing row, so empty stretches do not duplicate QP constraints.
  starts = seq_len(num.bucket - 3L)
  if(use.spline) {
    interval = findInterval(xx.grid[, 1], attr(basis.mat.raw, "knots"))
    crossing = interval[starts] != interval[starts + 3L]
    pure = starts[!crossing]
    starts = sort(c(starts[crossing], pure[!duplicated(interval[pure])]))
  }
  D3 = Matrix::sparseMatrix(i = rep(seq_along(starts), each = 4L),
                            j = as.vector(t(outer(starts, 0:3, `+`))),
                            x = rep(c(1, -3, 3, -1), length(starts)),
                            dims = c(length(starts), num.bucket))

  D3 = D3 %*% basis.mat # If f = basis.mat %*% coef, then D3 %*% coef gives the third differences of f

  # Third-derivative bound for each kept difference: left side, right side, or the larger across the threshold
  B.side = rep_len(Lipschitz.constant, 2)
  B.row = ifelse(xx.centered[starts + 3L] < 0, B.side[1], ifelse(xx.centered[starts] >= 0, B.side[2], max(B.side)))
  selector.0 = selector.0 %*% basis.mat # Required for the G.i's before the threshold
  selector.1 = selector.1 %*% basis.mat # Required for the G.i's after the threshold
  centering.matrix = centering.matrix %*% basis.mat # Required for f(c) = f'(c) = f''(c) = 0
  # Equivalent value, first-difference and second-difference constraints avoid
  # presenting three nearly identical spline rows to the solver on fine grids.
  centering.matrix = rbind(
    centering.matrix[2, , drop = FALSE],
    centering.matrix[3, , drop = FALSE] - centering.matrix[1, , drop = FALSE],
    centering.matrix[1, , drop = FALSE] - 2 * centering.matrix[2, , drop = FALSE] +
      centering.matrix[3, , drop = FALSE])
  centering.matrix = Matrix::Diagonal(x = 1/sqrt(Matrix::rowSums(centering.matrix^2))) %*%
    centering.matrix
  num.df = ncol(basis.mat)

  # Setting up the quadratic programming problem
  num.lambda = 4 + 2 + as.numeric(diff.curvatures)
  num.params = num.realized.0 + num.realized.1 + num.lambda + num.df

  Dmat.diagonal = c((X.counts[realized.idx.0] - W.counts[realized.idx.0])/2/sigma.sq,
                    (W.counts[realized.idx.1])/2/sigma.sq,
                    1/2,
                    rep(0, num.lambda - 1 + num.df))

  Dmat = Matrix::Diagonal(num.params, Dmat.diagonal + 1e-5)
  if (!is.null(clusters)) {
    K = num.realized.0 + num.realized.1
    M = cbind(Matrix::Diagonal(x = 1 - W) %*% Matrix::t(bucket.map[realized.idx.0, , drop = FALSE]),
              Matrix::Diagonal(x = W) %*% Matrix::t(bucket.map[realized.idx.1, , drop = FALSE]))
    Z = Matrix::sparseMatrix(i = seq_along(clusters), j = match(clusters, unique(clusters)), x = 1)
    shrink = rho / (1 - rho + rho * Matrix::colSums(Z))
    PM = (M - Z %*% (Matrix::Diagonal(x = shrink) %*% Matrix::crossprod(Z, M))) /
         (sigma.sq * (1 - rho))
    Dmat = Matrix::bdiag(Matrix::crossprod(M, PM)/2,
                        Matrix::Diagonal(x = Dmat.diagonal[-seq_len(K)])) + Matrix::Diagonal(num.params, 1e-5)
  }

  dvec = c(rep(0, num.realized.0 + num.realized.1 + 1), 1, -1, rep(0, num.lambda - 3 + num.df))

  # Constraint matrix
  Amat = rbind(cbind(Matrix::Diagonal(num.realized.0, -1),
                     Matrix::Matrix(0, num.realized.0, num.realized.1),
                     0, 0, 1,
                     xx.centered[realized.idx.0, ],
                     -xx.centered[realized.idx.0, ],
                     (xx.centered[realized.idx.0, ])^2,
                     if(diff.curvatures){
                       -(xx.centered[realized.idx.0, ])^2
                     },
                     selector.0
  ), # equality constraints for G.i's before the threshold
  cbind(Matrix::Matrix(0, num.realized.1, num.realized.0),
        Matrix::Diagonal(num.realized.1, -1),
        0, 1, 0,
        xx.centered[realized.idx.1, ],
        xx.centered[realized.idx.1, ],
        (xx.centered[realized.idx.1, ])^2,
        if(diff.curvatures){
          (xx.centered[realized.idx.1, ])^2
        },
        selector.1
  ), # equality constraints for G.i's after the threshold
  cbind(Matrix::Matrix(0, length(zeroed.idx), num.realized.0 + num.realized.1 + num.lambda),
        centering.matrix
  ), # 3 equality constraints to ensure f''(c) = f'(c) = f(c) = 0
  cbind(Matrix::Matrix(0, 2 * nrow(D3), num.realized.0 + num.realized.1),
        matrix(bin.width^3*c(B.row, B.row), ncol = 1),
        matrix(0, 2 * nrow(D3), num.lambda - 1),
        rbind(D3, -D3)
  ) # constraints for third derivative: h^3 B (lambda.1/B) + D3 * f >= 0 and h^3 B (lambda.1/B) - D3 * f >= 0
  )

  meq = num.realized.0 + num.realized.1 + length(zeroed.idx)
  bvec = rep(0, nrow(Amat))
  gamma.0 = rep(0, num.bucket)
  gamma.1 = rep(0, num.bucket)

  if(verbose){
    message("Running quadprog with problem of size: ", dim(Amat)[1], " x ", dim(Amat)[2], "...")
  }
  # Solve quadratic programming problem
  constraint.norm = sqrt(Matrix::rowSums(Amat^2))
  Amat = Matrix::Diagonal(x = 1/constraint.norm) %*% Amat
  bvec = bvec/constraint.norm
  s = 1/max(Matrix::diag(Dmat))
  soln = solve_qp_guarded(Dmat * s,
                          -dvec, Matrix::t(Amat), bvec, meq = meq, timeout = 60 * max(1, (num.params/500)^3))
  soln$solution = soln$solution * s

  gamma.0[realized.idx.0] = -soln$solution[1:num.realized.0]/sigma.sq/2
  gamma.1[realized.idx.1] = -soln$solution[num.realized.0 + 1:num.realized.1]/sigma.sq/2
  t.hat = soln$solution[num.realized.0 + num.realized.1 + 1]/(2 * max(B.side)) # the solution is lambda.1/B, hence solution/2B gives t.hat

  # Final gamma from gamma.0 and gamma.1
  gamma = rep(0, length(W))
  gamma[W == 0] = as.numeric(Matrix::t(bucket.map[, which(W == 0)]) %*% gamma.0)
  gamma[W == 1] = as.numeric(Matrix::t(bucket.map[, which(W == 1)]) %*% gamma.1)
  if (!is.null(clusters)) gamma = -as.numeric(PM %*% soln$solution[seq_len(K)])/2
  gamma[W == 0] = -gamma[W == 0]/sum(gamma[W == 0])
  gamma[W == 1] = gamma[W == 1]/sum(gamma[W == 1])

  if (!is.null(clusters)) {
    cell.means = as.numeric(Matrix::crossprod(M, gamma))/Matrix::colSums(M)
    gamma.0[realized.idx.0] = cell.means[seq_len(num.realized.0)]
    gamma.1[realized.idx.1] = cell.means[num.realized.0 + seq_len(num.realized.1)]
  }

  # Calculating max.bias and other statistics
  max.bias = max(B.side) * t.hat
  tau.hat = sum(gamma * Y)

  # Creating the list to return
  ret = list(tau.hat = tau.hat,
             max.bias = max.bias,
             gamma = gamma,
             Lipschitz.constant = Lipschitz.constant,
             gamma.fun.0 = data.frame(xx=xx.grid[realized.idx.0,],
                                      gamma=gamma.0[realized.idx.0]),
             gamma.fun.1 = data.frame(xx=xx.grid[realized.idx.1,],
                                      gamma=gamma.1[realized.idx.1])
  )
  return(ret)
}
