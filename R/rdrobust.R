# rdrobust-facing code is confined to this file. Only its exported rdrobust()
# function and documented return values are used; no upstream code is vendored.
# API reference: help("rdrobust", package = "rdrobust"), Usage and Value:
# https://cran.r-project.org/web/packages/rdrobust/refman/rdrobust.html
# Reference implementation/version characterized by the tests: rdrobust 4.1.3.
rdrobust_d_bw <- function(Y, X, threshold, clusters = NULL) {
  unavailable <- function() stop("Could not select a cubic-pilot window; supply cubic.regr.window explicitly.",
                                 call. = FALSE)
  if (length(X) != length(Y) || length(X) < 2L ||
      any(!is.finite(X)) || any(!is.finite(Y)) ||
      length(threshold) != 1L || !is.finite(threshold)) unavailable()

  # Center and standardize explicitly: rdrobust's stdvars option does not scale
  # data when h is supplied. Restore the score units on return. Sorting also
  # keeps cluster labels aligned and makes the NN pilot independent of row order.
  ord <- order(X)
  x_scale <- stats::sd(X[ord]); y_scale <- stats::sd(Y[ord])
  if (!is.finite(x_scale) || x_scale <= 0 ||
      !is.finite(y_scale) || y_scale <= 0) unavailable()
  x <- (X[ord] - threshold) / x_scale
  y <- Y[ord] / y_scale
  clusters <- clusters[ord]
  distance <- list(sort(unique(-x[x < 0])), sort(unique(x[x >= 0])))
  locations <- lengths(distance)
  if (any(locations < 5L))
    stop("The cubic-pilot window needs five distinct running-variable values on each side; ",
         "supply cubic.regr.window explicitly.", call. = FALSE)
  span <- vapply(distance, max, numeric(1))
  pad <- 1 + sqrt(.Machine$double.eps)

  # The initial normal-reference pilot is rdrobust's triangular-kernel rule:
  # 2.576 * min(sd(X), IQR_type2(X)/1.349) * M^(-1/5), where M counts distinct
  # scores (masspoints = "adjust"). As in that default, >=20% repeated scores on
  # either side imposes a lower bound just beyond the tenth distinct score on
  # each side (or all scores on that side if fewer than ten are available).
  # These initialization/bounding choices are kept here: rdbwselect() documents
  # masspoints/bwcheck/bwrestrict, but returns only final h/b, not this pilot.
  spread <- min(1, diff(stats::quantile(x, c(.25, .75), type = 2)) / 1.349)
  c_bw <- min(2.576 * spread * sum(locations)^(-1/5), max(span))
  mass <- 1 - locations / c(sum(x < 0), sum(x >= 0))
  lower <- 0
  if (any(mass >= .2)) {
    warning("Mass points detected in the running variable.", call. = FALSE)
    lower <- max(vapply(distance, function(z) z[min(10L, length(z))], numeric(1))) * pad
    c_bw <- max(c_bw, lower)
  }

  # Sparse-support fallback: the internal cubic variance pilot needs four
  # distinct scores per side. The public p=3,q=4 fit also fits a quartic and
  # therefore needs five in its b window. For the variance call b=h=c_bw, so
  # enlarge c_bw only when necessary, to just beyond the fifth-nearest distinct
  # score on BOTH sides. Padding gives that boundary score positive triangular
  # weight. Do not jitter scores, discard observations, or lower polynomial
  # orders. Only the preliminary pilot is enlarged; the final d still uses the
  # formula and usual bounds below. If an entire side has fewer than five
  # distinct scores, the full-range quartic is unidentified too: the error above
  # asks the caller to choose cubic.regr.window, which bypasses this selector entirely.
  c_bw <- max(c_bw, max(vapply(distance, function(z) z[5L], numeric(1))) * pad)
  args <- list(y = y, x = x, c = 0, p = 3, q = 4, deriv = 3,
               h = c_bw, kernel = "tri", nnmatch = 3,
               vce = if (is.null(clusters)) "nn" else "cr1", cluster = clusters,
               masspoints = "off", stdvars = FALSE)
  # masspoints="off" only disables a second adjustment: ties and the bounds
  # above are retained. The supplied h/b widths determine the actual fits.
  # Two calls are essential: using full-range b for the variance call changes
  # NN residuals and sample/cluster degrees of freedom outside the local pilot.
  variance_fit <- do.call(rdrobust::rdrobust, c(args, list(b = c_bw)))
  bias_fit <- do.call(rdrobust::rdrobust, c(args, list(b = span * pad)))

  # Connection to the published selector, rather than an accessor for d_bw_d:
  # Calonico, Cattaneo & Titiunik (2015), The R Journal 7(1), p.41, equation (1)
  # and "Direct plug-in rules": https://doi.org/10.32614/RJ-2015-004
  # https://rdpackages.github.io/references/Calonico-Cattaneo-Titiunik_2015_R.pdf
  # bias(h) = h^(p+1-nu)*B, var(h) = V/(n*h^(1+2*nu)), and
  # h_MSE = [(1+2*nu)*V / {2*(p+1-nu)*n*B^2}]^(1/(2*p+3)).
  # The cubic pilot has p=nu=3; q=4 estimates its leading quartic bias. The
  # documented se[1] is the conventional SE, and bias contains left/right bias
  # estimates. Thus s2=se[1]^2 estimates V/(n*c_bw^7), while a=diff(bias)
  # estimates c_bw*B for the right-minus-left third-derivative contrast.
  # Substituting Bhat=a/c_bw and Vhat/n=s2*c_bw^7 gives
  # d = c_bw * [(7/2)*s2/a^2]^(1/9). The 3! derivative multiplier in the public
  # SE and bias cancels in this squared ratio. Use conventional, NOT robust
  # bias-corrected, SE: the latter includes uncertainty of the bias estimate.
  s2 <- as.numeric(variance_fit$se[1L])^2
  a <- diff(bias_fit$bias)
  d <- c_bw * ((7/2) * s2 / a^2)^(1/9)
  # The usual range cap and mass-point lower bound apply in the original order.
  # A zero estimated bias gives d=Inf and selects the range cap; 0/0 is invalid.
  if (is.na(d) || d <= 0) unavailable()
  as.numeric(max(lower, min(d, max(span))) * x_scale)
}
