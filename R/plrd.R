#' plrd: Partially Linear Regression Discontinuity Inference
#'
#' Optimized estimation and bias-aware inference for treatment effects identified by regression discontinuities
#' under a partially linear model as proposed by Ghosh, Imbens and Wager (2025).
#'
#' @param Y The outcomes.
#' @param X The running variable.
#' @param threshold Sharp Regression Discontinuity threshold "c" at which CATE is to be estimated.
#' @param cubic.regr.window Maximum distance from the cutoff used for cubic calibration.
#' Weight optimization uses the full sample with bin width 2 * cubic.regr.window / num.bucket
#' unless bin.width is supplied. The grid is anchored at the cutoff.
#' Default reconstructs the MSERD cubic-pilot bandwidth d_bw_d using rdrobust's
#' public API. Its preliminary pilot is enlarged, if needed, to include five
#' distinct running-variable values per side for the public quartic fit.
#' If fewer than five are available on either side, supply cubic.regr.window explicitly.
#' When curvature and the Lipschitz constant are supplied, the cubic pilot is
#' skipped and cubic.regr.window defaults to the maximum distance from the cutoff.
#' @param W The treatment indicator. Only sharp RD is supported for now, so supplied
#' indicators must match `X >= threshold` or execution halts. Default is NULL.
#' @param Lipschitz.constant A Lipschitz bound for the second derivative of mu_w(x) = E(Y(w) | X = x).
#' @param sigma.sq An estimate of the homoskedastic variance of Y conditional on X.
#' @param alpha Coverage probability of confidence intervals.
#' @param diff.curvatures Set true if user believes the curvatures are different before and after the threshold c.
#' If NULL, different curvatures are selected when either the full-sample spline
#' test or the cubic test within cubic.regr.window rejects. Both test the quadratic
#' treatment interaction, allowing unrestricted treatment intercept and slope.
#' The natural spline uses five-fold cross-validation over degrees of freedom 4:7.
#' Each full-sample and cross-validation training fit requires an interior spline
#' knot strictly on each side of the cutoff.
#' Tests use HC3, or the existing cluster sandwich and cluster
#' degrees of freedom when clusters are supplied.
#' Even with this support, reflecting the running variable can materially change
#' the selected curvature model, estimate, and confidence interval.
#' When TRUE, the Lipschitz bound is the larger of separate left/right cubic bounds.
#' @param signif.curvature Significance level of each curvature F-test, without
#' an additional multiplicity adjustment. Default is 0.01.
#' @param bin.width Bin width for discrete approximation. Defaults to 2 * cubic.regr.window / num.bucket.
#' @param num.bucket Target number of bins across the cubic calibration window.
#' The full sample may require additional bins. Ignored when bin.width is supplied.
#' @param use.spline Whether non-parametric components should be modeled as cubic splines
#'                   in order to reduce the number of optimization parameters, and potentially
#'                   improving computational performance.
#' @param spline.df Number of degrees of freedom (per running variable) used for spline computation. Default (NULL) is 40.
#' @param seed Random seed for cross-validation and sample splitting. Applied through `withr::with_seed()` so that the user's random number state is left unchanged.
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
#' the cluster sandwich based on signed, unadjusted regression residual scores
#' (CR0), so rho is a tuning parameter rather than an inference assumption.
#' This is inference for many independent clusters; no few-cluster adjustment
#' is made. At least two clusters must remain after cubic.regr.window filtering, and
#' each sampled fold must have at least three distinct X values on each side.
#' Automatic curvature tests and cubic-pilot uncertainty use cluster-robust
#' covariance estimates when clusters are supplied. If a joint test lacks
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
                  cubic.regr.window = NULL,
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

  # A pilot is needed only for automatic calibration. Fully supplied nuisance
  # parameters also support discrete designs that cannot identify a quartic.
  needs.cubic.calibration = is.null(diff.curvatures) || is.null(Lipschitz.constant)
  if(is.null(cubic.regr.window)){
    cubic.regr.window = if(needs.cubic.calibration)
      rdrobust_d_bw(Y, X, threshold, clusters) else max(abs(X - threshold))
  }
  # Fix resolution before adding observations outside the calibration window.
  if(is.null(bin.width)) bin.width = 2 * cubic.regr.window / num.bucket
  X.orig = X; Y.orig = Y; clusters.orig = clusters
  eff.indices = which(abs(X - threshold) <= cubic.regr.window)
  X = X[eff.indices]; Y = Y[eff.indices]; W = W[eff.indices]
  clusters = clusters[eff.indices]

  # Determining whether different curvatures should be used before and after the threshold
  Xc = X - threshold
  df = data.frame(Y = Y, Xc = Xc, W = W)
  if(is.null(diff.curvatures)){
      cubic = tryCatch(pretest_for_diff_curv(Y, Xc, signif.curvature,
                         clusters)$diff.curvatures, error = function(e) NA)
      if(isTRUE(cubic)) {
        diff.curvatures = TRUE
      } else {
        spline = tryCatch(pretest_for_diff_curv_spline(Y.orig, X.orig - threshold,
                            signif.curvature, seed, clusters.orig)$diff.curvatures,
                          error = function(e) NA)
        diff.curvatures = spline | cubic
      }
      if(is.na(diff.curvatures))
        stop("Curvature selection unavailable; set diff.curvatures explicitly.", call. = FALSE)
  }

  scale.Y = diff(range(df$Y)); Y.scaled = df$Y/scale.Y
  X.scaled = threshold + (df$Xc)/cubic.regr.window
  if(is.null(dim(X.scaled))) X.scaled = matrix(X.scaled, ncol = 1)
  n = length(Y)
  cluster.id = if (is.null(clusters)) seq_len(n) else match(clusters, unique(clusters))
  num.clusters = max(cluster.id)
  if (!is.null(clusters) && num.clusters < 2L) stop("At least two clusters must remain in cubic.regr.window.")

  # cross-fitting setup
  withr::with_seed(seed = seed,
                   if(is.null(Lipschitz.constant)){
                     # The following loop guards against unfortunate sample splits where B.fold1 and B.fold2 are vastly different
                     B.ratio = Inf; trial = 0; max.trial = 300
                     while((B.ratio > 1.05)&(trial < max.trial)){
                       folds.new <- sample(rep(1:2, length.out = num.clusters))[cluster.id]
                       fold2.idx <- which(folds.new == 1)
                       fold1.idx <- which(folds.new != 1)
                       # Estimating Lipschitz.constant (the Lipschitz constant for second derivative)
                       # B.fold1 and B.fold2 are to be used for fold1.idx and fold2.idx, respectively
                       B.fold2 = get.Lipschitz.constant(Y.scaled[fold1.idx], X.scaled[fold1.idx], threshold, diff.curvatures, clusters = clusters[fold1.idx])
                       B.fold1 = get.Lipschitz.constant(Y.scaled[fold2.idx], X.scaled[fold2.idx], threshold, diff.curvatures, clusters = clusters[fold2.idx])
                       if(B.ratio > max(B.fold1 / B.fold2, B.fold2 / B.fold1)){
                         folds = folds.new
                         B.ratio = max(B.fold1 / B.fold2, B.fold2 / B.fold1)
                       }
                       trial = trial + 1
                     }
                     fold2.idx <- which(folds == 1)
                     fold1.idx <- which(folds != 1)
                     B.fold2 = get.Lipschitz.constant(Y.scaled[fold1.idx], X.scaled[fold1.idx], threshold, diff.curvatures, clusters = clusters[fold1.idx])
                     B.fold1 = get.Lipschitz.constant(Y.scaled[fold2.idx], X.scaled[fold2.idx], threshold, diff.curvatures, clusters = clusters[fold2.idx])
                     if(trial==max.trial){
                       message("The estimated Lipschitz constants for curvatures differ vastly across the sample splits, even after trying 300 different sample splits. We are proceeding with a more conservative estimate: taking the maximum across sample splits.")
                       B.conservative = max(B.fold1, B.fold2)
                       B.fold1 = B.fold2 = B.conservative
                     }
                   } else {
                     B.fold1 = B.fold2 = Lipschitz.constant * (cubic.regr.window^3) / scale.Y
                     folds <- sample(rep(1:2, length.out = num.clusters))[cluster.id]
                     fold2.idx <- which(folds == 1)
                     fold1.idx <- which(folds != 1)
                   }
  )
  if (!is.null(clusters)) {
    for (idx in list(fold1.idx, fold2.idx)) {
      support = vapply(0:1, function(w) length(unique(X[idx][W[idx] == w])), integer(1))
      if (any(support < 3L)) stop("Each fold needs three distinct X values on each side; try another seed or cubic.regr.window.")
    }
  }
  if(verbose) message("Estimated Lipschitz constant for curvature for cross-fitting folds:",
                          round(B.fold1*scale.Y/(cubic.regr.window^3),3),
                          round(B.fold2*scale.Y/(cubic.regr.window^3),3)) # Adjusted for scaling

  # Estimation of sigma.sq to be used for fold1.idx
  sigma.sq.fold1 = if(is.null(sigma.sq)) summary(stats::lm(Y.scaled[fold2.idx] ~ X.scaled[fold2.idx] * W[fold2.idx]))$sigma^2 else sigma.sq/scale.Y^2

  # Estimation of sigma.sq to be used for fold2.idx
  sigma.sq.fold2 = if(is.null(sigma.sq)) summary(stats::lm(Y.scaled[fold1.idx] ~ X.scaled[fold1.idx] * W[fold1.idx]))$sigma^2 else sigma.sq/scale.Y^2

  if(max(sigma.sq.fold1/sigma.sq.fold2, sigma.sq.fold2/sigma.sq.fold1) > 1.05){
    sigma.sq = max(sigma.sq.fold1, sigma.sq.fold2)
    sigma.sq.fold1 = sigma.sq.fold2 <- sigma.sq
  }

  if(verbose) message("Estimated variance proxy for cross-fitting folds:",
                          round(sigma.sq.fold1*(scale.Y^2),3),
                          round(sigma.sq.fold2*(scale.Y^2),3))

  if(is.null(spline.df)) spline.df = 40

  # Keep pilot calibration and its accepted split; add outside observations only
  # for optimization. Existing clusters retain their pilot-fold assignment.
  optimization.scale = max(cubic.regr.window, max(abs(X.orig - threshold)))
  if(length(eff.indices) < length(Y.orig)){
    full.ids = if(is.null(clusters.orig)) seq_along(Y.orig) else match(clusters.orig, unique(clusters.orig))
    full.folds = folds[match(full.ids, full.ids[eff.indices])]
    outside = which(is.na(full.folds))
    new.ids = unique(full.ids[outside])
    new.folds = withr::with_seed(seed, sample(rep(1:2, length.out = length(new.ids))))
    full.folds[outside] = new.folds[match(full.ids[outside], new.ids)]
    X = X.orig; Y = Y.orig; W = as.integer(X >= threshold); clusters = clusters.orig
    n = length(Y); eff.indices = seq_len(n)
    folds = full.folds; fold1.idx = which(folds != 1); fold2.idx = which(folds == 1)
  }
  Y.scaled = Y / scale.Y
  X.scaled = matrix(threshold + (X - threshold) / optimization.scale, ncol = 1)
  bin.width = bin.width / optimization.scale

  fit_fold = function(idx, bound, variance) {
    plrd.optim(Y = Y.scaled[idx],
               X = X.scaled[idx], W = W[idx],
               threshold = threshold,
               Lipschitz.constant = bound * (optimization.scale / cubic.regr.window)^3,
               sigma.sq = variance,
               diff.curvatures = diff.curvatures,
               alpha = alpha,
               bin.width = bin.width,
               num.bucket = num.bucket,
               use.spline = use.spline,
               spline.df = spline.df,
               use.homoskedastic.variance = use.homoskedastic.variance,
               verbose = verbose, clusters = clusters[idx], rho = rho)
  }
  out_train = fit_fold(fold1.idx, B.fold1, sigma.sq.fold1)
  out_test = fit_fold(fold2.idx, B.fold2, sigma.sq.fold2)

  tau.hat = (out_train$tau.hat + out_test$tau.hat)/2 * scale.Y
  max.bias = (out_train$max.bias + out_test$max.bias)/2 * scale.Y
  Lipschitz.constant = ((B.fold1+B.fold2)/2) * scale.Y / (cubic.regr.window^3)
  gamma = rep(0, n)
  gamma[fold2.idx] = out_test$gamma/2; gamma[fold1.idx] = out_train$gamma/2
  sigma.sq = (sigma.sq.fold2 + sigma.sq.fold1)/2 * (scale.Y^2)
  if (use.homoskedastic.variance) {
    se.hat.tau = sqrt(sum(gamma^2 * sigma.sq))
  } else {
    regr.df = data.frame(X = X.scaled - threshold, W = W, Y = Y.scaled, gamma.sq = gamma^2)
    regr.df = regr.df[regr.df$gamma.sq != 0, ]
    Y.fit = stats::lm(Y ~ X * W, data = regr.df, weights = regr.df$gamma.sq)
    self.influence = stats::lm.influence(Y.fit)$hat
    Y.resid.sq = (regr.df$Y - stats::predict(Y.fit))^2
    se.hat.tau = sqrt(sum(Y.resid.sq * regr.df$gamma.sq/(1 - self.influence)^2)) * scale.Y
    if (!is.null(clusters)) {
      score = gamma[gamma^2 != 0] * stats::residuals(Y.fit)
      se.hat.tau = sqrt(sum(rowsum(score, clusters[gamma^2 != 0])^2)) * scale.Y
    }
  }

  tau.plusminus = get.plusminus(max.bias, se.hat.tau, alpha)
  gamma.fun.0 = rbind(out_train$gamma.fun.0, out_test$gamma.fun.0)
  gamma.fun.1 = rbind(out_train$gamma.fun.1, out_test$gamma.fun.1)
  gamma.fun.0[[1]] = (gamma.fun.0[[1]] - threshold)*optimization.scale+threshold
  gamma.fun.1[[1]] = (gamma.fun.1[[1]] - threshold)*optimization.scale+threshold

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
             cubic.regr.window = cubic.regr.window,
             threshold = threshold,
             Y = Y.orig,
             X = X.orig,
             W = as.integer(X.orig>=threshold),
             diff.curvatures = diff.curvatures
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
  selector.0 = Matrix::Diagonal(num.bucket, 1)[realized.idx.0, ] # sparse NxN diag with 1 at realized.idx.0
  selector.1 = Matrix::Diagonal(num.bucket, 1)[realized.idx.1, ] # sparse NxN diag with 1 at realized.idx.1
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

  D3 = D3 %*% basis.mat # If f = basis.mat %*% coef, then D3 %*% coef gives the third derivatives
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

  Dmat = Matrix::Diagonal(num.params, Dmat.diagonal + 1e-6)
  if (!is.null(clusters)) {
    K = num.realized.0 + num.realized.1
    M = cbind(Matrix::Diagonal(x = 1 - W) %*% Matrix::t(bucket.map[realized.idx.0, , drop = FALSE]),
              Matrix::Diagonal(x = W) %*% Matrix::t(bucket.map[realized.idx.1, , drop = FALSE]))
    Z = Matrix::sparseMatrix(i = seq_along(clusters), j = match(clusters, unique(clusters)), x = 1)
    shrink = rho / (1 - rho + rho * Matrix::colSums(Z))
    PM = (M - Z %*% (Matrix::Diagonal(x = shrink) %*% Matrix::crossprod(Z, M))) /
         (sigma.sq * (1 - rho))
    Dmat = Matrix::bdiag(Matrix::crossprod(M, PM)/2,
                        Matrix::Diagonal(x = Dmat.diagonal[-seq_len(K)])) + Matrix::Diagonal(num.params, 1e-6)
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
        bin.width^3*Lipschitz.constant,
        matrix(0, 2 * nrow(D3), num.lambda - 1),
        rbind(D3, -D3)
  ) # constraints for third derivative: h^3 B (lambda.1/B) + D3 * f ≥ 0 and h^3 B (lambda.1/B) - D3 * f ≥ 0
  )

  meq = num.realized.0 + num.realized.1 + length(zeroed.idx)
  bvec = rep(0, nrow(Amat))
  gamma.0 = rep(0, num.bucket)
  gamma.1 = rep(0, num.bucket)

  if(verbose){
    print(paste0("Running quadprog with problem of size: ", dim(Amat)[1], " x ", dim(Amat)[2], "..."))
  }
  # Solve quadratic programming problem
  constraint.norm = sqrt(Matrix::rowSums(Amat^2))
  Amat = Matrix::Diagonal(x = 1/constraint.norm) %*% Amat
  bvec = bvec/constraint.norm
  soln = quadprog::solve.QP(Dmat,
                            -dvec, Matrix::t(Amat), bvec, meq = meq)

  gamma.0[realized.idx.0] = -soln$solution[1:num.realized.0]/sigma.sq/2
  gamma.1[realized.idx.1] = -soln$solution[num.realized.0 + 1:num.realized.1]/sigma.sq/2
  t.hat = soln$solution[num.realized.0 + num.realized.1 + 1]/(2 * Lipschitz.constant) # the solution is lambda.1/B, hence solution/2B gives t.hat

  # Final gamma using on gamma.0 and gamma.1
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
  max.bias = Lipschitz.constant * t.hat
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
