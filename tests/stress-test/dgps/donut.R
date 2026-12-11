# Noack and Rothe (2023 WP; August 2026 revision), "Donut Regression
# Discontinuity Designs", Appendix D, Small Monte Carlo Simulations:
# https://arxiv.org/abs/2308.14464
# Original: X~U(-1,1), n=1000, error variance .5, d=.1,
# contamination L=0,10,20,30,40; 10000 replications.
# This preserves the printed contamination formula, including its sign(x)
# inside the final d^2 term. tau=0 is the hypothetical uncontaminated jump
# tau* from the paper, NOT the observed outcome jump when contamination>0.
# trim=TRUE keeps only |X|>=d; n then denotes PRE-TRIMMING observations.
# The untrimmed sample is the default, leaving any trimming to method adapters.
dgp_donut <- function(n, contamination = 0, donut_width = .1,
                       noise_sd = sqrt(.5), trim = FALSE) {
  stress_check_n(n)
  if (length(contamination) != 1L || !is.finite(contamination) || contamination < 0)
    stop("contamination must be nonnegative")
  if (length(donut_width) != 1L || !is.finite(donut_width) ||
      donut_width <= 0 || donut_width >= 1) stop("donut_width must lie in (0, 1)")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be nonnegative")
  if (length(trim) != 1L || is.na(trim) || !is.logical(trim)) stop("trim must be logical")
  X <- stats::runif(n, -1, 1)
  s <- sign(X)
  hypothetical <- s * X^2
  mu <- hypothetical - contamination * s *
    ((X - donut_width * s)^2 - donut_width^2 * s) * (abs(X) < donut_width)
  Y <- mu + stats::rnorm(n, sd = noise_sd)
  keep <- if (trim) abs(X) >= donut_width else rep(TRUE, n)
  stress_sample(X[keep], Y[keep], tau = 0,
    oracle = list(mean_given_X = mu[keep],
      hypothetical_mean_given_X = hypothetical[keep],
      variance_given_X = rep(noise_sd^2, sum(keep))),
    metadata = list(validity = if (contamination == 0) "standard" else "identification_violation",
      contamination = contamination, donut_width = donut_width, trimmed = trim,
      n_draw = n, observed_jump = -2 * contamination * donut_width^2,
      target = "hypothetical_uncontaminated_jump"))
}
