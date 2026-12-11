# NEW HARNESS EXTENSIONS, not configurations claimed to be published.
# Finite-grid motivation: Kolesar and Rothe (2018), "Inference in Regression
# Discontinuity Designs with a Discrete Running Variable", AER 108(8), 2277-2304.
# https://doi.org/10.1257/aer.20160945
# https://arxiv.org/html/1606.04086 (Supplement S.2)
# Bounded-curvature score designs: Imbens and Wager (2019), "Optimized Regression
# Discontinuity Designs", REStat 101(2), 264-278.
# https://doi.org/10.1162/rest_a_00793
# The optional quadratic spline is adapted from Armstrong and Kolesar (2018),
# "Optimal Inference in a Class of Regression Models", Supplement C.2.
# https://www.princeton.edu/~mkolesar/papers/optimal_supplement.pdf
# These cross sparse/imbalanced support with conditional heteroskedasticity.
# SPEC uses variance ratios of 1 and 10; the generator accepts any finite ratio
# >= 1. Population mean conditional error variance is noise_sd^2 when
# normalize_variance=TRUE; normalization never uses the realized data.
# support_size counts TOTAL population locations, including a cutoff atom when
# cutoff_mass>0. Inf requests continuous uniform support on the two intervals.
# p_right is the right-side probability conditional on not being at the atom.
# Balanced sampling rounds n times the population cell probabilities, with
# random allocation of the remainder; a cell can still be empty if n*p is small.
dgp_support_variance <- function(n, support_size = 10L, gap = 0.2,
                                 p_right = 0.5, cutoff_mass = 0,
                                 sampling = c("random", "balanced"),
                                 curve = c("linear", "quadratic", "cubic", "ak_spline"),
                                 effect = 0, noise_sd = 1,
                                 error = c("normal", "t3", "t6", "laplace"),
                                 variance = c("constant", "side_jump", "side_jump_left", "cutoff_spike", "cutoff_dip"),
                                 variance_ratio = 1, hotspot_width = 0.25,
                                 normalize_variance = TRUE,
                                 slope = 1, curvature = 1) {
  stress_check_n(n)
  sampling <- match.arg(sampling)
  curve <- match.arg(curve)
  error <- match.arg(error)
  variance <- match.arg(variance)
  continuous <- length(support_size) == 1L && is.infinite(support_size) && support_size > 0
  if (!continuous && (length(support_size) != 1L || !is.finite(support_size) ||
      support_size < 4 || support_size > .Machine$integer.max ||
      support_size != as.integer(support_size)))
    stop("'support_size' must be an integer >= 4 or Inf.")
  if (length(gap) != 1L || !is.finite(gap) || gap < 0 || gap >= 1 ||
      (!continuous && gap == 0))
    stop("Require 0 <= gap < 1, with a strictly positive gap for a finite grid.")
  if (length(p_right) != 1L || !is.finite(p_right) || p_right <= 0 || p_right >= 1 ||
      length(cutoff_mass) != 1L || !is.finite(cutoff_mass) ||
      cutoff_mass < 0 || cutoff_mass >= 1)
    stop("Require 0 < p_right < 1 and 0 <= cutoff_mass < 1.")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0 ||
      length(effect) != 1L || !is.finite(effect) ||
      length(slope) != 1L || !is.finite(slope) ||
      length(curvature) != 1L || !is.finite(curvature))
    stop("Noise, effect, slope and curvature must be finite scalars; noise SD >= 0.")
  if (length(variance_ratio) != 1L || !is.finite(variance_ratio) || variance_ratio < 1 ||
      length(hotspot_width) != 1L || !is.finite(hotspot_width) || hotspot_width < 0)
    stop("Require variance_ratio >= 1 and hotspot_width >= 0.")
  if (length(normalize_variance) != 1L || is.na(normalize_variance) ||
      !is.logical(normalize_variance)) stop("'normalize_variance' must be TRUE or FALSE.")

  if (continuous) {
    population_support <- NULL
    probability <- c((1 - cutoff_mass) * (1 - p_right),
                     (1 - cutoff_mass) * p_right, cutoff_mass)
    if (sampling == "random") {
      component <- sample.int(3L, n, replace = TRUE, prob = probability)
    } else {
      count <- floor(n * probability)
      remainder <- n - sum(count)
      if (remainder > 0L) {
        chosen <- sample.int(3L, remainder, replace = FALSE,
                             prob = n * probability - count)
        count[chosen] <- count[chosen] + 1L
      }
      component <- rep(seq_len(3L), count)
      component <- component[sample.int(length(component))]
    }
    X <- numeric(n)
    X[component == 1L] <- -stats::runif(sum(component == 1L), gap, 1)
    X[component == 2L] <- stats::runif(sum(component == 2L), gap, 1)
    hotspot_mass <- cutoff_mass + (1 - cutoff_mass) *
      max(0, min(1, (hotspot_width - gap) / (1 - gap)))
  } else {
    n_other <- support_size - as.integer(cutoff_mass > 0)
    n_left <- floor(n_other / 2)
    n_right <- n_other - n_left
    population_support <- c(-seq(gap, 1, length.out = n_left),
                            seq(gap, 1, length.out = n_right))
    probability <- c(rep((1 - cutoff_mass) * (1 - p_right) / n_left, n_left),
                     rep((1 - cutoff_mass) * p_right / n_right, n_right))
    if (cutoff_mass > 0) {
      population_support <- c(population_support, 0)
      probability <- c(probability, cutoff_mass)
    }
    if (sampling == "random") {
      X <- population_support[sample.int(length(probability), n, replace = TRUE,
                                          prob = probability)]
    } else {
      if (n < length(probability))
        stop("Balanced finite-support sampling requires n >= support_size.")
      count <- floor(n * probability)
      remainder <- n - sum(count)
      if (remainder > 0L) {
        chosen <- sample.int(length(probability), remainder, replace = FALSE,
                             prob = n * probability - count)
        count[chosen] <- count[chosen] + 1L
      }
      X <- sample(rep(population_support, count))
    }
    hotspot_mass <- sum(probability[abs(population_support) <= hotspot_width])
  }
  treated <- as.integer(X >= 0)
  raw_variance <- switch(
    variance,
    constant = rep(1, n),
    side_jump = ifelse(treated == 1L, variance_ratio, 1),
    side_jump_left = ifelse(treated == 0L, variance_ratio, 1),
    cutoff_spike = ifelse(abs(X) <= hotspot_width, variance_ratio, 1),
    cutoff_dip = ifelse(abs(X) <= hotspot_width, 1, variance_ratio))
  population_variance <- switch(
    variance,
    constant = 1,
    side_jump = 1 + (variance_ratio - 1) *
      (cutoff_mass + (1 - cutoff_mass) * p_right),
    side_jump_left = 1 + (variance_ratio - 1) *
      ((1 - cutoff_mass) * (1 - p_right)),
    cutoff_spike = 1 + (variance_ratio - 1) * hotspot_mass,
    cutoff_dip = 1 + (variance_ratio - 1) * (1 - hotspot_mass))
  conditional_variance <- noise_sd^2 * raw_variance /
    if (normalize_variance) population_variance else 1
  abs_x <- abs(X)
  mu <- switch(curve,
               linear = slope * X,
               quadratic = slope * X + curvature / 2 * X^2,
               cubic = slope * X + curvature * X^3,
               ak_spline = sign(X) * curvature / 2 *
                 (abs_x^2 - 2 * pmax(abs_x - 0.25, 0)^2 +
                    2 * pmax(abs_x - 0.65, 0)^2)) + effect * treated
  epsilon <- stress_errors(n, error = error, sd = 1)
  stress_sample(
    X = X, Y = mu + sqrt(conditional_variance) * epsilon,
    threshold = 0, tau = effect,
    oracle = list(mean = mu, variance = conditional_variance),
    metadata = list(n_draw = n, nominal_support = support_size,
                    population_support = population_support,
                    population_probability = if (continuous) NULL else probability,
                    sampling = sampling, gap = gap, cutoff_mass = cutoff_mass,
                    requested_variance_ratio = variance_ratio,
                    population_hotspot_mass = hotspot_mass,
                    population_noise_variance = noise_sd^2 *
                      if (normalize_variance) 1 else population_variance,
                    origin = "extension",
                    source = "New support and heteroskedasticity stress extension"))
}
