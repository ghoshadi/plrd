# Bartalotti and Brummet (2015), "Estimation and Inference in Regression
# Discontinuity Designs with Clustered Sampling", Census CARRA WP 2015-06,
# Section 4 and Appendix B (five mean-function profiles):
# https://www.census.gov/content/dam/Census/library/working-papers/2015/adrm/carra-wp-2015-06.pdf
# Published as Bartalotti and Brummet (2017), "Regression Discontinuity Designs
# with Clustered Data", Advances in Econometrics 38, 383-420.
# The underlying Lee/quadratic/constant-effect regressions were also used by
# Imbens and Kalyanaraman (2012), "Optimal Bandwidth Choice for the Regression
# Discontinuity Estimator", and Calonico, Cattaneo and Titiunik (2014), "Robust
# Nonparametric Confidence Intervals for Regression-Discontinuity Designs";
# the group shocks are the Bartalotti-Brummet extension.
# n is total individual count, with one shared score per cluster. Original
# tables cross G=250/500/1000 clusters, size=5/25/200, and ICC=0/.2/.4/.6/.8.
# A non-divisible n produces a smaller final cluster and is an extension.
# As in the paper, noise_sd fixes idiosyncratic SD, not marginal total SD.
# The returned top-level cluster vector identifies the shared shocks and scores,
# including when icc=0; consumers must keep it aligned with X and Y.
dgp_clustered <- function(n, cluster_size = 5L, icc = .2,
                          profile = c("lee", "curvature", "quad", "cate1", "linear"),
                          noise_sd = .1295) {
  stress_check_n(n)
  profile <- match.arg(profile)
  if (length(cluster_size) != 1L || !is.finite(cluster_size) ||
      cluster_size < 1 || cluster_size != floor(cluster_size))
    stop("cluster_size must be a positive integer")
  if (length(icc) != 1L || !is.finite(icc) || icc < 0 || icc >= 1)
    stop("icc must lie in [0, 1)")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be nonnegative")
  group <- rep(seq_len(ceiling(n / cluster_size)), each = cluster_size)[seq_len(n)]
  G <- max(group)
  X <- (2 * stats::rbeta(G, 2, 4) - 1)[group]
  left <- c(.48, 1.27, 7.18, 20.21, 21.54, 7.33)
  right <- c(.52, .84, -3, 7.99, -9.01, 3.56)
  if (profile == "curvature") {
    left <- c(.48, 1.27, -.5 * 7.18, .7 * 20.21, 1.1 * 21.54, 1.5 * 7.33)
    right <- c(.52, .84, -.1 * 3, -.3 * 7.99, -.1 * 9.01, 3.56)
  } else if (profile == "quad") {
    left <- c(0, 0, 3)
    right <- c(0, 0, 4)
  } else if (profile == "cate1") {
    left <- c(.42, .84, -3, 7.99, -9.01, 3.56)
  } else if (profile == "linear") {
    left <- c(.48, 1.27)
    right <- c(.52, .84)
  }
  mu <- ifelse(X >= 0, stress_polynomial(X, right), stress_polynomial(X, left))
  group_sd <- noise_sd * sqrt(icc / (1 - icc))
  shock <- stats::rnorm(G, sd = group_sd)
  Y <- mu + shock[group] + stats::rnorm(n, sd = noise_sd)
  stress_sample(X, Y, tau = right[1] - left[1], cluster = group,
    oracle = list(mean_given_X = mu,
      variance_given_X = rep(noise_sd^2 / (1 - icc), n)),
    metadata = list(n_clusters = G, cluster_size = cluster_size,
      icc = icc, validity = if (icc == 0) "standard" else "dependence",
      complete_clusters = n %% cluster_size == 0, profile = profile))
}
