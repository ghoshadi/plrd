# Kolesar and Rothe (2018), Inference in Regression Discontinuity Designs with a
# Discrete Running Variable, AER 108:2277-2304, Supplemental Section S2,
# https://arxiv.org/html/1606.04086#Sx2.
# Published G_left,G_right in {5,25,50}, lambda in {(0,0),(.05,0),(0,.05)},
# n in {100,1000,10000}, errors N(0,.1) (second parameter is variance).
# Each side has mass 1/2, uniform within side. The printed per-point masses
# omit a factor 1/2; the probabilities below implement the stated distribution.
# Fixed finite support has a known DGP target at zero, not nonparametric point
# identification from observed support. Additional grids/side masses are extensions.
dgp_kr2018 <- function(n, support_left = 5L, support_right = 5L,
                       lambda = c(0, 0), noise_variance = .1,
                       side_probability = .5, tau = 0) {
  stress_check_n(n)
  for (k in list(support_left, support_right))
    if (length(k) != 1L || !is.finite(k) || k < 1 || k != floor(k) ||
        k > .Machine$integer.max)
      stop("support counts must be positive integers.")
  if (length(lambda) != 2L || any(!is.finite(lambda))) stop("lambda must have length 2.")
  if (length(side_probability) != 1L || !is.finite(side_probability) ||
      side_probability <= 0 || side_probability >= 1) stop("side_probability must lie in (0,1).")
  if (length(noise_variance) != 1L || !is.finite(noise_variance) || noise_variance < 0)
    stop("noise_variance must be finite and nonnegative.")
  if (length(tau) != 1L || !is.finite(tau)) stop("tau must be finite.")
  support <- c(-seq_len(support_left) / support_left,
                seq_len(support_right) / support_right)
  probability <- c(rep((1 - side_probability) / support_left, support_left),
                    rep(side_probability / support_right, support_right))
  X <- sample(support, n, replace = TRUE, prob = probability)
  mu <- X + lambda[1L] * sin(pi * X) + lambda[2L] * cos(pi * X) + tau * (X >= 0)
  stress_sample(X, mu + rnorm(n, sd = sqrt(noise_variance)), tau = tau,
                oracle = list(mean = mu, variance = rep(noise_variance, n)),
                metadata = list(support = support, probability = probability,
                                nominal_support = length(support)))
}
