# Estimator adapters, not DGPs. alpha in plrd means confidence LEVEL.
# Ghosh, Imbens and Wager, PLRD (2025/2026), https://arxiv.org/abs/2503.09907.
stress_method_plrd <- function(d, level, seed) {
  fit_args <- list(Y = d$Y, X = d$X, threshold = d$threshold, alpha = level,
                   seed = seed, diff.curvatures = d$plrd_diff_curvatures)
  # PR #38 uses 'clusters' (plural). Omit the argument for IID samples so those
  # runs also work with earlier PLRD builds. Cluster errors are retained by the
  # executor; do not retry without clusters or supply oracle calibration.
  if (!is.null(d$cluster)) fit_args$clusters <- d$cluster
  f <- do.call(plrd::plrd, fit_args)
  list(estimate = f$tau.hat, lower = f$ci.lower, upper = f$ci.upper,
       diagnostics = list(sampling_se = f$sampling.se, max_bias = f$max.bias,
                          lipschitz = f$Lipschitz.constant,
                          diff_curvatures = f$diff.curvatures,
                          diff_curvatures_requested = if (is.null(d$plrd_diff_curvatures))
                            NA else d$plrd_diff_curvatures,
                          cluster_robust = !is.null(f$clusters), rho = f$rho,
                          weights = f$gamma))
}
attr(stress_method_plrd, "package") <- "plrd"
attr(stress_method_plrd, "configuration") <- list(
  diff.curvatures = "SPEC plrd_diff_curvatures; NA or absent means automatic (NULL)",
  clusters = "DGP cluster IDs when provided; omitted for IID samples")

# Calonico, Cattaneo and Titiunik (2014), https://doi.org/10.3982/ECTA11757;
# rdrobust bandwidth documentation: https://rdpackages.github.io/rdrobust/.
# Conventional local linear estimate/CI (row 1), explicitly selecting mserd.
# mserd is rdrobust's common MSE-optimal selector, not its legacy IK selector.
# Supplied clusters enter both bandwidth selection and covariance estimation.
# Use residual-based cluster-robust HC0 for clustered data: in rdrobust 2.2,
# cluster + NN degenerates when all members of a cluster share the same score.
# Newer releases map this combination to their supported cluster-robust option.
# Unclustered samples retain the ordinary nearest-neighbor variance estimator.
stress_method_llr <- function(d, level, seed) {
  vce <- if (is.null(d$cluster)) "nn" else "hc0"
  fit <- rdrobust::rdrobust(d$Y, d$X, c = d$threshold, p = 1,
                           bwselect = "mserd", level = 100 * level,
                           cluster = d$cluster, vce = vce)
  list(estimate = as.numeric(fit$coef[1L]),
       lower = as.numeric(fit$ci[1L, 1L]),
       upper = as.numeric(fit$ci[1L, 2L]),
       diagnostics = list(bandwidth_left = fit$bws[1L, 1L],
                          bandwidth_right = fit$bws[1L, 2L],
                          cluster_robust = !is.null(d$cluster),
                          vce_requested = vce, vce_used = fit$vce))
}
attr(stress_method_llr, "package") <- "rdrobust"
attr(stress_method_llr, "configuration") <- list(p = 1L, bwselect = "mserd", row = 1L,
  cluster = "DGP cluster IDs when provided", vce = "hc0 when clustered; nn otherwise")

METHODS <- list(plrd = stress_method_plrd, llr = stress_method_llr)
