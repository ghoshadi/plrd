# Calonico, Cattaneo, Farrell and Titiunik (2019), "Regression Discontinuity
# Designs Using Covariates", Review of Economics and Statistics 101, 442-451;
# supplement Part V, pp. 72-73 (Models 1-4):
# https://maxhfarrell.com/research/Calonico-Cattaneo-Farrell-Titiunik2019_RESTAT--Supplement.pdf
# Arai, Otsu and Seo (2025), "Regression Discontinuity Design with Potentially
# Many Covariates", Econometric Theory 41, 1416-1451, Section 5 (DGPs 1-4):
# https://arxiv.org/abs/2109.08351
# Ma and Yu (2024 version), "Empirical Likelihood Covariate Adjustment for
# Regression Discontinuity Designs", Section 7 (unit error SDs; 1, 3, 5 covariates):
# https://arxiv.org/abs/2008.09263
# Ma, Sasaki and Yu (2026), "Generic Covariate Adjustment for Regression
# Discontinuity Designs", Section 6.1, uses the same polynomial/covariate family
# for quantile/kink targets. Mean-RD use of that study is an adaptation:
# https://arxiv.org/abs/2609.29249
# Kreiß and Rothe (2023), "Inference in Regression Discontinuity Designs with
# High-Dimensional Covariates", uses these outcome polynomials, but a DIFFERENT
# joint covariate/error system, implemented by dgp_kreiss_rothe() below:
# https://arxiv.org/abs/2110.13725
#
# extra_effect = "fast" or "slow" implements AOS coefficients .2^ell or .5^ell,
# ell=0,...,p_extra-1. "dense" implements .2/ell, ell=1,...,p_extra.
# Ma-Yu uses extra_start=1, noise_sd=covariate_sd=1, rho=.269, and ma2024 curve.
# ccft2019 retains the source's POSITIVE .23*x^2 above the cutoff. The AOS
# printed curve has 19.75*x^5 + 7.47*x^5 below the cutoff; aos2025_printed
# preserves that typo literally rather than silently correcting it to x^4.
# ma2024 instead has NEGATIVE .23*x^2 above the cutoff. Source variants are
# deliberately named separately. Changing source defaults creates an extension.
dgp_ccft <- function(n, model = 2L, p_extra = 0L,
                     extra_effect = c("none", "fast", "slow", "dense"),
                     noise_sd = .1295, covariate_sd = .1353, rho = NULL,
                     extra_correlation = .5,
                     curve_version = c("ccft2019", "aos2025_printed", "ma2024"),
                     extra_start = 0L) {
  stress_check_n(n)
  extra_effect <- match.arg(extra_effect)
  curve_version <- match.arg(curve_version)
  if (length(model) != 1L || !model %in% 1:4) stop("model must be 1, 2, 3, or 4")
  if (length(p_extra) != 1L || !is.finite(p_extra) || p_extra < 0 || p_extra != floor(p_extra))
    stop("p_extra must be a nonnegative integer")
  if (length(extra_start) != 1L || !is.finite(extra_start) || extra_start < 0)
    stop("extra_start must be nonnegative")
  if (is.null(rho)) rho <- switch(as.character(model), `1` = .2692,
                                  `2` = .2692, `3` = 0, `4` = .5384)
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) > 1)
    stop("rho must lie in [-1, 1]")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0 ||
      length(covariate_sd) != 1L || !is.finite(covariate_sd) || covariate_sd < 0)
    stop("noise_sd and covariate_sd must be nonnegative")
  if (length(extra_correlation) != 1L || !is.finite(extra_correlation) || abs(extra_correlation) >= 1)
    stop("extra_correlation must lie strictly between -1 and 1")

  X <- 2 * stats::rbeta(n, 2, 4) - 1
  treated <- X >= 0
  cov_left <- c(.49, 1.06, 5.74, 17.14, 19.75, 7.47)
  cov_right <- c(.49, .61, .23, -3.46, 6.43, -3.48)
  if (curve_version == "aos2025_printed") {
    cov_left[5] <- 0
    cov_left[6] <- 19.75 + 7.47
  }
  if (curve_version == "ma2024") cov_right[3] <- -.23
  zmean <- ifelse(treated, stress_polynomial(X, cov_right),
                  stress_polynomial(X, cov_left))
  e_z <- stats::rnorm(n)
  eps <- noise_sd * (rho * e_z + sqrt(1 - rho^2) * stats::rnorm(n))
  Z1 <- zmean + covariate_sd * e_z
  if (model == 1L) {
    yleft <- c(.48, 1.27, 7.18, 20.21, 21.54, 7.33)
    yright <- c(.52, .84, -3, 7.99, -9.01, 3.56)
    gamma <- rep(0, n)
  } else {
    yleft <- c(.36, .96, 5.47, 15.28, 15.87, 5.14)
    yright <- c(.38, .62, -2.84, 8.42, -10.24, 4.31)
    gamma <- ifelse(treated, .28, .22)
  }
  base_mean <- ifelse(treated, stress_polynomial(X, yright),
                       stress_polynomial(X, yleft))
  Z <- matrix(Z1, ncol = 1L, dimnames = list(NULL, "Z1"))
  extra <- rep(0, n)
  extra_variance <- 0
  if (p_extra > 0L) {
    # AR(1) construction has the exact Toeplitz Gaussian covariance in AOS,
    # without a p-by-p Cholesky factor on every simulation replication.
    W <- matrix(stats::rnorm(n * p_extra), nrow = n, ncol = p_extra)
    if (p_extra > 1L) for (j in 2:p_extra)
      W[, j] <- extra_correlation * W[, j - 1L] +
        sqrt(1 - extra_correlation^2) * W[, j]
    weights <- switch(extra_effect,
      none = rep(0, p_extra),
      fast = .2^(seq_len(p_extra) - 1 + extra_start),
      slow = .5^(seq_len(p_extra) - 1 + extra_start),
      dense = .2 / seq_len(p_extra))
    if (model == 1L) weights[] <- 0
    extra <- drop(W %*% weights)
    extra_variance <- sum(outer(weights, weights) *
      extra_correlation^abs(outer(seq_len(p_extra), seq_len(p_extra), "-")))
    colnames(W) <- paste0("W", seq_len(p_extra))
    Z <- cbind(Z, W)
  }
  Y <- base_mean + gamma * Z1 + extra + eps
  tau <- if (model == 1L) .04 else (.38 + .28 * .49) - (.36 + .22 * .49)
  stress_sample(X, Y, tau = tau, Z = Z,
    oracle = list(mean_given_X = base_mean + gamma * zmean,
      variance_given_X = noise_sd^2 + gamma^2 * covariate_sd^2 +
        2 * gamma * rho * noise_sd * covariate_sd + extra_variance),
    metadata = list(model = model, curve_version = curve_version,
      covariate_relationship = if (model == 1L) "zero_structural_coefficient" else "linear_side_specific",
      covariate_count = ncol(Z), rho = rho))
}

# Kreiß and Rothe (2023), "Inference in Regression Discontinuity Designs with
# High-Dimensional Covariates", Econometrics Journal 26, 105-123, Section 4.2
# and Appendix C.2: https://arxiv.org/abs/2110.13725
# The fifth-order outcome polynomials originate in Model 2 of Calonico,
# Cattaneo, Farrell and Titiunik (2019), "Regression Discontinuity Designs Using
# Covariates", but the zero-mean, independent-coordinate covariates jointly
# correlated with the outcome error are specific to Kreiß-Rothe.
# Sparse: alpha_k=2/k^2. Dense: alpha=.3883765 for first 50, then zero.
# Published p=200, n=1000, 10000 replications; other p values are extensions.
# Changing either SD preserves the published covariate/error correlations;
# defaults give the source covariance .8*sqrt(6)*.1295^2/(pi*k).
dgp_kreiss_rothe <- function(n, p = 200L, signal = c("sparse", "dense"),
                             noise_sd = .1295, covariate_sd = .1353) {
  stress_check_n(n)
  signal <- match.arg(signal)
  if (length(p) != 1L || !is.finite(p) || p < 1 || p != floor(p))
    stop("p must be a positive integer")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0 ||
      length(covariate_sd) != 1L || !is.finite(covariate_sd) || covariate_sd <= 0)
    stop("noise_sd must be nonnegative and covariate_sd positive")
  X <- 2 * stats::rbeta(n, 2, 4) - 1
  treated <- X >= 0
  Z <- matrix(stats::rnorm(n * p, sd = covariate_sd), nrow = n, ncol = p,
              dimnames = list(NULL, paste0("Z", seq_len(p))))
  correlation <- .8 * sqrt(6) * .1295 / (.1353 * pi * seq_len(p))
  v <- correlation * noise_sd * covariate_sd
  residual_variance <- noise_sd^2 - sum(v^2) / covariate_sd^2
  if (residual_variance < -1e-12)
    stop("noise_sd and covariate_sd imply an invalid joint covariance matrix")
  eps <- drop(Z %*% (v / covariate_sd^2)) +
    stats::rnorm(n, sd = sqrt(max(0, residual_variance)))
  alpha <- if (signal == "sparse") 2 / seq_len(p)^2 else
    c(rep(.3883765, min(50L, p)), rep(0, max(0L, p - 50L)))
  gamma <- ifelse(treated, .28, .22)
  base_mean <- ifelse(treated,
    stress_polynomial(X, c(.38, .62, -2.84, 8.42, -10.24, 4.31)),
    stress_polynomial(X, c(.36, .96, 5.47, 15.28, 15.87, 5.14)))
  Y <- base_mean + gamma * drop(Z %*% alpha) + eps
  stress_sample(X, Y, tau = .02, Z = Z,
    oracle = list(mean_given_X = base_mean,
      variance_given_X = noise_sd^2 + gamma^2 * covariate_sd^2 * sum(alpha^2) +
        2 * gamma * sum(alpha * v)),
    metadata = list(covariate_relationship = "linear_side_specific",
      covariate_count = p, signal = signal))
}
