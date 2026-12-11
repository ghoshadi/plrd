# Babii and Kumar (2023), Isotonic Regression Discontinuity Designs, Journal of
# Econometrics 234:371-393, Section 4 and Supplement SM.3,
# https://doi.org/10.1016/j.jeconom.2021.01.008;
# author manuscript/supplement: https://ababii.github.io/papers/irdd.pdf.
# DGPs 1-8, n in {200,500,1000}; Gaussian errors with sigma(x)=1 or sqrt(x+1).
# Odd designs use 2*Beta(2,2)-1; even designs use 2*Beta(.5,.5)-1.
# Designs 5-8 intentionally violate global monotonicity, as in Supplement SM.3.
# All curves have matching left/right limits at zero, so the exact jump is tau.
dgp_isotonic <- function(n, design = 1L, heteroskedastic = FALSE,
                         noise_sd = 1, tau = 1) {
  stress_check_n(n)
  if (length(design) != 1L || !design %in% 1:8) stop("design must be an integer from 1 to 8.")
  if (length(heteroskedastic) != 1L || is.na(heteroskedastic) || !is.logical(heteroskedastic))
    stop("heteroskedastic must be TRUE or FALSE.")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  if (length(tau) != 1L || !is.finite(tau)) stop("tau must be finite.")
  X <- stress_score(n, if (design %% 2L) "beta22" else "beta_half")
  curve <- as.integer(ceiling(design / 2))
  mu <- switch(curve,
               exp(.25 * X),
               X^3 + .25 * X,
               ifelse(X >= 0, 1 - exp(4 * X), .2 * X),
               ifelse(X >= .5, -exp(-1.25) + exp(-(X - .5)^2),
                      ifelse(X >= 0, -exp(-1.25) + exp(-5 * (X - .5)^2), .2 * X)))
  mu <- mu + tau * (X >= 0)
  sigma <- rep(noise_sd, n) * if (heteroskedastic) sqrt(X + 1) else 1
  stress_sample(X, mu + rnorm(n, sd = sigma), tau = tau,
                oracle = list(mean = mu, variance = sigma^2),
                metadata = list(design = design, heteroskedastic = heteroskedastic))
}
