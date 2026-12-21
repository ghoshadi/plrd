# OLS cluster sandwich (CR0), used by the curvature pre-tests and the cubic fits for the curvature bound.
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
  df = data.frame(y=y, xc=xc, w=w)
  if(!diff.curvatures){
    cubic_reg <- stats::lm(y ~ w * xc + I(xc^2) + I(xc^3), data = df)
    s <- cbind(cubic_coefficient(cubic_reg, clusters))
  } else {
    cubic_left <- stats::lm(y ~ xc + I(xc^2) + I(xc^3), data = df, subset = !w)
    cubic_right <- stats::lm(y ~ xc + I(xc^2) + I(xc^3), data = df, subset = w)
    s <- cbind(cubic_coefficient(cubic_left, clusters[!w]),
               cubic_coefficient(cubic_right, clusters[w]))
  }
  B <- 6 * max(abs(s[1, ] + stats::qnorm(alpha.B/2) * s[2, ]),
               abs(s[1, ] - stats::qnorm(alpha.B/2) * s[2, ]))
  eps = stats::sd(y)/(100*(stats::sd(x)^3))
  max(B, eps)
}

# Fits a separate cubic on each side if diff.curvatures, otherwise a cubic with one x^2 and one x^3 term and a
# separate intercept and slope per side. Returns the third-derivative bound per side (|fitted third derivative| + z
# times its HC3 standard error, cluster-robust with clusters, at least eps), residuals, leverages, residual variance
# and the fit.
half_fit <- function(y, xc, diff.curvatures, eps, clusters = NULL, alpha.B = 0.05){
  w = as.numeric(xc >= 0)
  z = stats::qnorm(1 - alpha.B/2)
  formula = if(diff.curvatures) y ~ w * (1 + xc + I(xc^2) + I(xc^3)) else y ~ w * (1 + xc) + I(xc^2) + I(xc^3)
  fit = stats::lm(formula, data = data.frame(y = y, xc = xc, w = w))
  if(anyNA(stats::coef(fit)) || fit$rank < length(stats::coef(fit)))
    stop("Too few distinct running-variable values on one side of a cross-fitting fold for the cubic fit; ",
         "try another seed or a wider max.window.", call. = FALSE)
  b = stats::coef(fit)
  resid = stats::residuals(fit)
  hat = stats::hatvalues(fit)
  if(is.null(clusters) && any(1 - hat < 1e-10))
    stop("Unit leverage in a cubic fit; supply max.window.", call. = FALSE)
  X = stats::model.matrix(fit)
  # HC3 (or clustered) covariance of the coefficients
  V = if(is.null(clusters)) crossprod((X * (resid/(1 - hat))) %*% chol2inv(qr.R(qr(X)))) else cluster_vcov(X, resid, clusters)
  # third derivative on each side as a contrast of the coefficients
  contrast = function(terms){
    a = stats::setNames(numeric(length(b)), names(b)); a[terms] = 6
    abs(sum(a * b)) + z * sqrt(drop(crossprod(a, V %*% a)))
  }
  B.side = if(diff.curvatures) c(contrast("I(xc^3)"), contrast(c("I(xc^3)", "w:I(xc^3)"))) else rep(contrast("I(xc^3)"), 2)
  list(B.side = pmax(B.side, eps), resid = unname(resid), hat = unname(hat),
       sigma.sq = sum(resid^2)/(length(y) - length(b)), fit = fit)
}

#' Extract plrd coefficient
#' @param object plrd object
#' @param ... Additional arguments (currently ignored).
#' @return A named vector with the plrd estimate.
#' @examples
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = plrd(Y, X, threshold)
#' coef(out)
#' @export
coef.plrd = function(object, ...) {
  c(estimate = object$tau.hat)
}

#' Print a plrd object
#' @param x plrd object
#' @param digits number of digits to print
#' @param ... Additional arguments passed to print methods.
#' @return The plrd object, invisibly.
#' @examples
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = plrd(Y, X, threshold)
#' print(out)
#' @export
print.plrd = function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat(paste0("Partially linear regression discontinuity inference: \n"))
  cat(paste0("Threshold: ", signif(x$threshold, digits), "\n"))
  cat(paste0("Lipschitz constant: ", signif(x$Lipschitz.constant, digits), "\n"))
  cat(paste0("Max bias: ", signif(x$max.bias, digits), "\n"))
  cat(paste0("Sampling SE: ", signif(x$sampling.se, digits), "\n"))
  left = x$X < x$threshold
  in.window = x$X - x$threshold >= -x$window[1] & x$X - x$threshold <= x$window[2]
  cat(paste0("Sample size: ", length(x$X), " (left: ", sum(left), ", right: ", sum(!left), ")\n"))
  cat(paste0("Effective sample size: ", sum(in.window), " (left: ", sum(in.window & left), ", right: ",
             sum(in.window & !left), ")\n"))
  cat(paste0("Confidence level: ", x$alpha * 100, "%", "\n"))
  cat("\n")
  print(summary(x), digits = digits, ...)
  invisible(x)
}

#' plrd summary
#' @param object plrd object
#' @param ... Additional arguments (currently ignored).
#' @return A data frame with the estimate, the confidence interval and the p-value.
#' @examples
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = plrd(Y, X, threshold)
#' summary(out)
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
#' @examples
#' set.seed(42)
#' n = 1000; threshold = 0
#' X = runif(n, -1, 1)
#' W = as.numeric(X >= threshold)
#' Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
#' out = plrd(Y, X, threshold)
#' plot(out)
#' plot(out, type = "weights")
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
    in.window = abs(x$X - threshold) <= x$max.window
    fit = fit_constrained_spline(
      y = (x$Y - x$tau.hat * ge.threshold)[in.window],
      x = (x$X - threshold)[in.window],
      w = ge.threshold[in.window],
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

# HC3 F-test (cluster-robust with clusters) of the treated-side x^2 term in y ~ w * (1 + xc + xc^2) + xc^3.
cubic_pretest <- function(y, xc, signif.curvature, clusters = NULL){
  W = as.numeric(xc >= 0)
  xc = xc/max(abs(xc))
  X = cbind(1, W, xc, W * xc, xc^2, W * xc^2, xc^3)
  fit = qr(X)
  if(fit$rank < ncol(X) || length(y) <= ncol(X))
    stop("Insufficient running-variable support for the curvature F-test; set diff.curvatures explicitly.", call. = FALSE)
  b = qr.coef(fit, y)
  r = qr.resid(fit, y)
  h = rowSums(qr.Q(fit)^2)
  if(is.null(clusters) && any(1 - h < 1e-10))
    stop("Unit leverage in the curvature F-test; set diff.curvatures explicitly.", call. = FALSE)
  bread = chol2inv(qr.R(fit))
  V = if(is.null(clusters)) bread %*% crossprod(X * (r/(1 - h))) %*% bread else
    cluster_vcov(X, r, clusters, bread)
  if(!is.finite(V[6, 6]) || V[6, 6] <= 0)
    stop("Insufficient variation for the curvature F-test; set diff.curvatures explicitly.", call. = FALSE)
  df = if(is.null(clusters)) length(y) - ncol(X) else length(unique(clusters)) - 1
  pvalue = stats::pf(b[6]^2/V[6, 6], 1, df, lower.tail = FALSE)
  list(diff.curvatures = isTRUE(pvalue <= signif.curvature), p.value = pvalue)
}

# HC3 F-test (cluster-robust with clusters) of the treated-side x^2 term in y ~ ns(xc) + w + w * xc + w * xc^2,
# with the spline degrees of freedom (4 to 7) chosen by five-fold cross-validation.
pretest_for_diff_curv_spline <- function(y, xc, signif.curvature, seed, clusters = NULL, folds = NULL){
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
  if(is.null(folds)) folds = withr::with_seed(seed, sample(rep(1:5, length.out = n.groups)))[groups]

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
  list(diff.curvatures = diff.curvatures, p.value = p.value,
       spline.df = spline.df[best], cv.error = stats::setNames(cv.error, spline.df),
       statistic = statistic, df1 = 1L, df2 = df2)
}

# Evaluates f() in a forked process and returns its value, or NULL if it has not returned within timeout seconds
# (the process is then killed). Without fork (Windows), evaluates f() directly.
with_time_limit <- function(f, timeout) {
  if (.Platform$OS.type != "unix") return(f())
  job = parallel::mcparallel(f(), silent = TRUE)
  res = parallel::mccollect(job, wait = FALSE, timeout = timeout)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(job, wait = TRUE))
    return(NULL)
  }
  res = res[[1]]
  if (inherits(res, "try-error")) stop(attr(res, "condition"))
  res
}

# quadprog::solve.QP has no iteration limit and can cycle on ill-conditioned problems. The problem is solved as is,
# with a time limit; if it fails or no solution is returned, the same problem is solved in rescaled variables
# x = S y with S = diag(Dmat)^(-1/2) and unit-norm constraints.
solve_qp_guarded <- function(Dmat, dvec, Amat, bvec, meq, timeout = 60) {
  soln = tryCatch(with_time_limit(function() quadprog::solve.QP(Dmat, dvec, Amat, bvec, meq = meq), timeout),
                  error = function(e) NULL)
  if (!is.null(soln)) return(soln)
  S = 1/sqrt(Matrix::diag(Dmat))
  A = Matrix::Diagonal(x = S) %*% Amat
  norm = sqrt(Matrix::colSums(A^2))
  A = A %*% Matrix::Diagonal(x = 1/norm)
  D = Matrix::Diagonal(x = S) %*% Dmat %*% Matrix::Diagonal(x = S)
  soln = with_time_limit(function() quadprog::solve.QP(D, S * dvec, A, bvec/norm, meq = meq), timeout)
  if (is.null(soln))
    stop("The quadratic program did not converge within ", timeout, " seconds; try another seed.", call. = FALSE)
  warning("quadprog::solve.QP failed or did not return within ", timeout, " seconds; solved the problem in rescaled variables.",
          call. = FALSE)
  soln$solution = S * soln$solution
  soln
}
