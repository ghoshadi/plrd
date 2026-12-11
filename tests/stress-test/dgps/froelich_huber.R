# Frölich and Huber (2019), "Including Covariates in the Regression
# Discontinuity Design", Journal of Business & Economic Statistics 37, 736-748,
# Section 4, sharp experiment: https://doi.org/10.1080/07350015.2017.1421544
# Full text: https://folia.unifr.ch/rerodoc/330179/files/includingcovariatesintheregressiondiscontinuitydesign.pdf
# Published n=1000/4000, beta=.4, alpha=0/.2. This is ONLY the sharp branch.
# alpha=0 is the balanced-covariate RD. alpha>0 deliberately makes covariates
# discontinuous; tau=1 remains the paper's direct treatment-effect target, while
# the observed unconditional outcome jump is 1+2*beta*alpha+beta*alpha^2.
# Both covariates have quadratic effects, so raw linear adjustment is misspecified.
dgp_froelich_huber <- function(n, alpha = 0, beta = .4, noise_sd = 1) {
  stress_check_n(n)
  if (length(alpha) != 1L || !is.finite(alpha) ||
      length(beta) != 1L || !is.finite(beta)) stop("alpha and beta must be finite scalars")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be nonnegative")
  X <- stats::rnorm(n)
  W <- as.integer(X >= 0)
  Z <- cbind(Z1 = alpha * W + .5 * stats::rnorm(n),
             Z2 = alpha * W + .5 * stats::rnorm(n))
  mu <- W + .5 * X - .25 * W * X + .25 * X^2 +
    beta * rowSums(Z) + beta / 2 * rowSums(Z^2)
  Y <- mu + stats::rnorm(n, sd = noise_sd)
  stress_sample(X, Y, tau = 1, Z = Z,
    oracle = list(mean_given_XZ = mu, variance_given_XZ = rep(noise_sd^2, n)),
    metadata = list(covariate_relationship = "quadratic",
      validity = if (alpha == 0) "standard" else "identification_violation",
      observed_jump = 1 + 2 * beta * alpha + beta * alpha^2,
      target = "direct_treatment_effect_at_cutoff"))
}
