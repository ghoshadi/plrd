# Chib, Greenberg and Simoni (2023), "Nonparametric Bayes Analysis of the Sharp
# and Fuzzy Regression Discontinuity Designs", Econometric Theory 39, 481-533,
# Section 6.1 and Table 9: https://doi.org/10.1017/S0266466622000019
# Author PDF: https://siddharthachib.org/papers/cgsrdd2021.pdf
# The score polynomials also appear in Imbens and Kalyanaraman (2012), "Optimal
# Bandwidth Choice for the Regression Discontinuity Estimator", and Calonico,
# Cattaneo and Titiunik (2014), "Robust Nonparametric Confidence Intervals for
# Regression-Discontinuity Designs". The nonlinear covariate and three-component
# mixture-error extension is CGS's design, not those earlier papers' experiment.
# Table 9 uses n=500 and 2000, 1000 repetitions (illustrative Table 8 uses 4000).
# noise_sd scales the mixture; it is NOT the mixture's final standard deviation.
dgp_cgs <- function(n, noise_sd = c(.1295, .20), covariate_strength = 1) {
  stress_check_n(n)
  if (!length(noise_sd) %in% c(1L, 2L) || any(!is.finite(noise_sd)) || any(noise_sd < 0))
    stop("noise_sd must have one or two nonnegative entries")
  if (length(covariate_strength) != 1L || !is.finite(covariate_strength))
    stop("covariate_strength must be finite")
  noise_sd <- rep(noise_sd, length.out = 2L)
  X <- 2 * stats::rbeta(n, 2, 4) - 1
  treated <- X >= 0
  Z <- stats::runif(n, -pi, pi)
  h <- sin(pi * Z / 2) / (1 + Z^2 * (sign(Z) + 1))
  g <- ifelse(treated,
    stress_polynomial(X, c(.52, .84, -3, 7.99, -9.01, 3.56)),
    stress_polynomial(X, c(.48, 1.27, 7.18, 20.21, 21.54, 7.33)))
  scale <- ifelse(treated, noise_sd[2], noise_sd[1])
  eps <- sample(c(-2.5, 0, 2.5), n, replace = TRUE) + stats::rnorm(n)
  mu <- g + covariate_strength * h
  stress_sample(X, mu + scale * eps, tau = .04,
    Z = matrix(Z, ncol = 1L, dimnames = list(NULL, "W")),
    oracle = list(mean_given_XZ = mu,
      variance_given_XZ = scale^2 * (1 + 2 * 2.5^2 / 3)),
    metadata = list(covariate_relationship = "nonlinear",
      error_distribution = "equal_weight_normal_mixture"))
}
