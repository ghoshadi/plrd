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

# Calonico, Cattaneo and Titiunik (2014), https://doi.org/10.3982/ECTA11757.
# Rows 1/2/3 are conventional, bias-corrected, and robust bias-corrected inference.
stress_rdrobust_adapter <- function(row = 3L, covariates = FALSE) {
  force(row); force(covariates)
  f <- function(d, level, seed) {
    fit <- rdrobust::rdrobust(d$Y, d$X, c = d$threshold,
                             covs = if (covariates) d$Z else NULL,
                             level = 100 * level)
    list(estimate = as.numeric(fit$coef[row]),
         lower = as.numeric(fit$ci[row, 1L]),
         upper = as.numeric(fit$ci[row, 2L]),
         diagnostics = list(bandwidth_left = fit$bws[1L, 1L],
                            bandwidth_right = fit$bws[1L, 2L]))
  }
  attr(f, "package") <- "rdrobust"
  attr(f, "configuration") <- list(row = row, covariates = covariates)
  f
}

# Armstrong and Kolesar (2018/2020), https://doi.org/10.3982/ECTA14434
# and https://doi.org/10.3982/QE1199. Uses the package's feasible defaults.
stress_method_rdhonest <- function(d, level, seed) {
  dat <- data.frame(y = d$Y, x = d$X - d$threshold)
  f <- RDHonest::RDHonest(y ~ x, data = dat, alpha = 1 - level)
  h <- f$coefficients
  list(estimate = as.numeric(h$estimate[1L]),
       lower = as.numeric(h$conf.low[1L]), upper = as.numeric(h$conf.high[1L]),
       diagnostics = list())
}
attr(stress_method_rdhonest, "package") <- "RDHonest"

METHODS <- list(plrd = stress_method_plrd,
                rdrobust = stress_rdrobust_adapter(3L),
                RDHonest = stress_method_rdhonest,
                conventional = stress_rdrobust_adapter(1L),
                bias_corrected = stress_rdrobust_adapter(2L),
                rdrobust_covariates = stress_rdrobust_adapter(3L, TRUE))
