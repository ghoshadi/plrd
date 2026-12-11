# Armstrong and Kolesar (2018), Optimal Inference in a Class of Regression
# Models, Econometrica 86:655-683, Supplemental Appendix C.2 (pp. S3-S4),
# https://www.princeton.edu/~mkolesar/papers/optimal_supplement.pdf.
# Three odd quadratic splines and f=0, n=500, curvature C in {1,3}.
# IMPORTANT: the supplement writes VARIANCE sigma^2 in {.1295,.518}; these
# numbers are not the standard deviation .1295 used in the CCT simulations.
# The knot labels in prose and tables differ: design here follows the prose;
# explicit knots can be supplied to remove that numbering ambiguity.
dgp_ak2018 <- function(n, design = 1L, curvature = 1,
                       noise_variance = .1295, knots = NULL, tau = 0) {
  stress_check_n(n)
  if (length(design) != 1L || !design %in% 1:4) stop("design must be 1,2,3,4.")
  if (length(curvature) != 1L || !is.finite(curvature) || curvature < 0)
    stop("curvature must be finite and nonnegative.")
  if (length(noise_variance) != 1L || !is.finite(noise_variance) || noise_variance < 0)
    stop("noise_variance must be finite and nonnegative.")
  if (length(tau) != 1L || !is.finite(tau)) stop("tau must be finite.")
  if (is.null(knots)) knots <- list(c(.45, .75), c(.25, .65), c(.4, .9), c(0, 0))[[design]]
  if (length(knots) != 2L || any(!is.finite(knots)) || any(knots < 0) ||
      knots[2L] < knots[1L]) stop("knots must be two ordered nonnegative values.")
  X <- runif(n, -1, 1)
  a <- abs(X)
  mu <- if (design == 4L) rep(0, n) else
    sign(X) * curvature * (a^2 - 2 * pmax(a - knots[1L], 0)^2 +
                            2 * pmax(a - knots[2L], 0)^2)
  mu <- mu + tau * (X >= 0)
  stress_sample(X, mu + rnorm(n, sd = sqrt(noise_variance)), tau = tau,
                oracle = list(mean = mu, variance = rep(noise_variance, n)),
                metadata = list(design = design, knots = knots, curvature = curvature))
}
