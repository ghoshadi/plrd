# Eckles, Ignatiadis, Wager and Wu (2025), "Noise-Induced Randomization in
# Regression Discontinuity Designs", Biometrika 112(2), asaf003, Section 9.1.
# https://doi.org/10.1093/biomet/asaf003
# https://arxiv.org/html/2004.09458
# This is the published binomial-score DGP when the defaults are used. The
# original grid is trials = c(5, 10, 25, 50, 100, 200), n = c(1000, 2000, 10000).
# There are trials + 1 population score locations, not trials locations.
# An added effect or a change to the population parameters is an extension.
dgp_eckles_binomial <- function(n, trials = 5L, latent_min = 0.5,
                               latent_max = 0.9, cutoff_fraction = 0.6,
                               outcome_cutoff = 0.6, p_low = 0.25,
                               p_high = 0.75, effect = 0) {
  stress_check_n(n)
  if (length(trials) != 1L || !is.finite(trials) || trials < 1 ||
      trials > .Machine$integer.max ||
      trials != as.integer(trials)) stop("'trials' must be a positive integer.")
  if (length(latent_min) != 1L || length(latent_max) != 1L ||
      !is.finite(latent_min) || !is.finite(latent_max) ||
      latent_min < 0 || latent_max > 1 || latent_min >= latent_max)
    stop("Require 0 <= latent_min < latent_max <= 1.")
  if (length(cutoff_fraction) != 1L || !is.finite(cutoff_fraction) ||
      cutoff_fraction <= 0 || cutoff_fraction > 1)
    stop("'cutoff_fraction' must be in (0, 1].")
  if (length(outcome_cutoff) != 1L || !is.finite(outcome_cutoff) ||
      length(effect) != 1L || !is.finite(effect))
    stop("'outcome_cutoff' and 'effect' must be finite scalars.")
  if (length(p_low) != 1L || length(p_high) != 1L ||
      any(!is.finite(c(p_low, p_high))) ||
      any(c(p_low, p_high) < 0 | c(p_low, p_high) > 1))
    stop("Outcome probabilities must be in [0, 1].")

  U <- stats::runif(n, latent_min, latent_max)
  X <- stats::rbinom(n, size = trials, prob = U)
  threshold <- cutoff_fraction * trials
  treated <- as.integer(X >= threshold)
  latent_probability <- ifelse(U > outcome_cutoff, p_high, p_low)
  Y <- stats::rbinom(n, size = 1L, prob = latent_probability) + effect * treated

  # Uniform prior on a truncated interval gives a truncated beta posterior.
  # Compute both tails to avoid subtracting two CDFs numerically equal to one.
  interval_probability <- function(lower, upper, a, b) {
    pmax(stats::pbeta(upper, a, b) - stats::pbeta(lower, a, b),
         stats::pbeta(lower, a, b, lower.tail = FALSE) -
           stats::pbeta(upper, a, b, lower.tail = FALSE))
  }
  posterior_high <- if (outcome_cutoff <= latent_min) {
    rep(1, length(X))
  } else if (outcome_cutoff >= latent_max) {
    rep(0, length(X))
  } else {
    a <- X + 1
    b <- trials - X + 1
    interval_probability(outcome_cutoff, latent_max, a, b) /
      interval_probability(latent_min, latent_max, a, b)
  }
  observed_probability <- p_low + (p_high - p_low) * posterior_high
  stress_sample(
    X = X, Y = Y, threshold = threshold, tau = effect,
    oracle = list(mean = observed_probability + effect * treated,
                  variance = observed_probability * (1 - observed_probability)),
    metadata = list(n_draw = n, population_support = 0:trials,
                    nominal_support = trials + 1L,
                    source = "Eckles et al. (2025), Section 9.1",
                    target = "constant sharp treatment effect"))
}

# Eckles, Ignatiadis, Wager and Wu (2025), "Noise-Induced Randomization in
# Regression Discontinuity Designs", Biometrika 112(2), asaf003, Section 9.2.
# https://doi.org/10.1093/biomet/asaf003
# https://arxiv.org/html/2004.09458
# Published settings: n = 10000; noise = normal, t6, laplace; noise variance .25;
# zero treatment effect and otherwise the defaults below. NIR's working noise
# levels (.3, .5, .7, .9) are estimator settings, not additional DGP settings.
dgp_eckles_continuous <- function(n, noise = c("normal", "t6", "laplace"),
                                 noise_sd = 0.5, outcome_cutoff = 0,
                                 p_low = 0.25, p_high = 0.75, effect = 0) {
  stress_check_n(n)
  noise <- match.arg(noise)
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd <= 0)
    stop("'noise_sd' must be strictly positive.")
  if (length(outcome_cutoff) != 1L || !is.finite(outcome_cutoff) ||
      length(effect) != 1L || !is.finite(effect))
    stop("'outcome_cutoff' and 'effect' must be finite scalars.")
  if (length(p_low) != 1L || length(p_high) != 1L ||
      any(!is.finite(c(p_low, p_high))) ||
      any(c(p_low, p_high) < 0 | c(p_low, p_high) > 1))
    stop("Outcome probabilities must be in [0, 1].")

  U <- stats::rnorm(n)
  measurement_error <- switch(
    noise,
    normal = noise_sd * stats::rnorm(n),
    t6 = noise_sd * stats::rt(n, df = 6) / sqrt(6 / 4),
    laplace = {
      q <- stats::runif(n, -0.5, 0.5)
      -noise_sd / sqrt(2) * sign(q) * log1p(-2 * abs(q))
    })
  X <- U + measurement_error
  treated <- as.integer(X >= 0)
  probability <- ifelse(U > outcome_cutoff, p_high, p_low)
  Y <- stats::rbinom(n, size = 1L, prob = probability) + effect * treated
  oracle <- list()
  if (noise == "normal") {
    posterior_high <- stats::pnorm(
      (X / (1 + noise_sd^2) - outcome_cutoff) /
        (noise_sd / sqrt(1 + noise_sd^2)))
    observed_probability <- p_low + (p_high - p_low) * posterior_high
    oracle <- list(mean = observed_probability + effect * treated,
                   variance = observed_probability * (1 - observed_probability))
  }
  stress_sample(
    X = X, Y = Y, threshold = 0, tau = effect, oracle = oracle,
    metadata = list(n_draw = n, nominal_support = Inf,
                    measurement_noise = noise,
                    measurement_variance = noise_sd^2,
                    source = "Eckles et al. (2025), Section 9.2",
                    target = "constant sharp treatment effect"))
}
