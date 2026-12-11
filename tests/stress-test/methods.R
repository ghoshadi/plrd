# Estimator adapters, not DGPs. alpha in plrd means confidence LEVEL.
# Ghosh, Imbens and Wager, PLRD (2025/2026), https://arxiv.org/abs/2503.09907.
stress_method_plrd <- function(d, level, seed) {
  f <- plrd::plrd(d$Y, d$X, threshold = d$threshold, alpha = level, seed = seed)
  list(estimate = f$tau.hat, lower = f$ci.lower, upper = f$ci.upper,
       diagnostics = list(sampling_se = f$sampling.se, max_bias = f$max.bias,
                          lipschitz = f$Lipschitz.constant,
                          diff_curvatures = f$diff.curvatures,
                          weights = f$gamma))
}
attr(stress_method_plrd, "package") <- "plrd"

# Calonico, Cattaneo and Titiunik (2014), https://doi.org/10.3982/ECTA11757;
# rdrobust bandwidth documentation: https://rdpackages.github.io/rdrobust/.
# Conventional local linear estimate/CI (row 1), explicitly selecting mserd.
# mserd is rdrobust's common MSE-optimal selector, not its legacy IK selector.
stress_method_llr <- function(d, level, seed) {
  fit <- rdrobust::rdrobust(d$Y, d$X, c = d$threshold, p = 1,
                           bwselect = "mserd", level = 100 * level)
  list(estimate = as.numeric(fit$coef[1L]),
       lower = as.numeric(fit$ci[1L, 1L]),
       upper = as.numeric(fit$ci[1L, 2L]),
       diagnostics = list(bandwidth_left = fit$bws[1L, 1L],
                          bandwidth_right = fit$bws[1L, 2L]))
}
attr(stress_method_llr, "package") <- "rdrobust"
attr(stress_method_llr, "configuration") <- list(p = 1L, bwselect = "mserd", row = 1L)

METHODS <- list(plrd = stress_method_plrd, llr = stress_method_llr)
