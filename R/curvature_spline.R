# Spline curvature selector from PR41, commit 148420a0dfa509075df0a7b9461f0226bb409eef.
# https://github.com/ghoshadi/plrd/pull/41 ; only the curvature selector is used.
pretest_for_diff_curv_spline <- function(y, xc, signif.curvature, seed, clusters = NULL){
  fit_curvature_spline <- function(y, xc, spline.df) {
    boundary = range(xc)
    knots = stats::quantile(xc, seq_len(spline.df - 1L)/spline.df, names = FALSE)
    if(anyDuplicated(knots) || any(knots <= boundary[1] | knots >= boundary[2]) ||
       !any(knots < 0) || !any(knots > 0))
      return(NULL)
    data = data.frame(y = y, xc = xc, w = as.numeric(xc >= 0))
    fit = stats::lm(y ~ splines::ns(xc, knots = knots, Boundary.knots = boundary) +
                     w + I(w * xc) + I(w * xc^2), data = data)
    if(fit$rank < length(stats::coef(fit)) || stats::df.residual(fit) < 1L)
      return(NULL)
    fit
  }

  unavailable = paste("Automatic curvature selection needs enough support for five-fold spline fits",
                      "with an interior knot on each side of the cutoff;",
                      "set diff.curvatures explicitly.")
  scale = max(abs(xc))
  if(!is.finite(scale) || scale == 0) stop(unavailable, call. = FALSE)
  xc = xc/scale
  groups = if(is.null(clusters)) seq_along(y) else match(clusters, unique(clusters))
  n.groups = max(groups)
  if(n.groups < 5L)
    stop("Five-fold curvature selection needs at least five independent observations or clusters; ",
         "set diff.curvatures explicitly.", call. = FALSE)
  folds = withr::with_seed(seed, sample(rep(1:5, length.out = n.groups)))[groups]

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
