# Imbens and Wager (2019), "Optimized Regression Discontinuity Designs",
# Review of Economics and Statistics 101(2), 264-278, Figures 1-2 and replication.
# https://doi.org/10.1162/rest_a_00793
# https://github.com/swager/optrdd/blob/master/experiments_from_paper/intro/figures_1_and_2.R
# Implementation helper: freeze the published random score population while
# restoring the caller's RNG kind and state. This does not seed outcome draws.
.iw_design_population <- function(support_size, design_seed) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(design_seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  support <- stats::rnorm(support_size)
  probability <- stats::rexp(support_size)
  list(support = support, probability = probability / sum(probability))
}

# Imbens and Wager (2019), "Optimized Regression Discontinuity Designs",
# Review of Economics and Statistics 101(2), 264-278, Figures 1-2.
# https://doi.org/10.1162/rest_a_00793
# https://github.com/swager/optrdd/blob/master/experiments_from_paper/intro/figures_1_and_2.R
# Armstrong and Kolesar (2018), "Optimal Inference in a Class of Regression
# Models", Econometrica 86(2), 655-683, Supplement C.2 supplies the optional
# odd quadratic-spline mean used for an explicitly labeled outcome pairing.
# https://www.princeton.edu/~mkolesar/papers/optimal_supplement.pdf
# IMPORTANT: IW's figures specify score populations, noise variance 1 and a
# curvature bound 5, but NOT an outcome Monte Carlo DGP. All mean/outcome pairings
# here are harness extensions. n_mode = 'pretrim' reproduces their score draw
# then |X| <= trim restriction, so returned sample size may be less than n.
# Discrete population: support_size=40, design_seed=2. Published nominal n grid:
# round(1000 * 3^((-3:12)/3)); Gaussian weight plots use n=1000,3000,9000,27000.
dgp_iw2019 <- function(n, population = c("discrete", "gaussian"),
                       support_size = 40L, design_seed = 2L, trim = 1,
                       n_mode = c("pretrim", "retained"),
                       mean = c("linear", "quadratic", "ak_spline"),
                       noise_sd = 1, effect = 0, slope = 0.5,
                       curvature = 5, knots = c(0.25, 0.65)) {
  stress_check_n(n)
  population <- match.arg(population)
  n_mode <- match.arg(n_mode)
  mean <- match.arg(mean)
  if (length(trim) != 1L || !is.finite(trim) || trim <= 0)
    stop("'trim' must be strictly positive.")
  if (length(support_size) != 1L || !is.finite(support_size) ||
      support_size < 2 || support_size > .Machine$integer.max ||
      support_size != as.integer(support_size))
    stop("'support_size' must be an integer of at least two.")
  if (length(design_seed) != 1L || !is.finite(design_seed) ||
      design_seed < 0 || design_seed > .Machine$integer.max ||
      design_seed != as.integer(design_seed))
    stop("'design_seed' must be a nonnegative integer seed.")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0 ||
      length(effect) != 1L || !is.finite(effect) ||
      length(slope) != 1L || !is.finite(slope) ||
      length(curvature) != 1L || !is.finite(curvature))
    stop("Noise, effect, slope and curvature must be finite scalar parameters.")
  if (length(knots) != 2L || any(!is.finite(knots)) ||
      knots[1] < 0 || knots[2] <= knots[1])
    stop("'knots' must be two increasing nonnegative numbers.")

  if (population == "discrete") {
    design <- .iw_design_population(support_size, design_seed)
    keep <- abs(design$support) <= trim
    if (!any(keep)) stop("The fixed population has no support inside 'trim'.")
    if (n_mode == "pretrim") {
      X <- design$support[sample.int(length(design$support), n, replace = TRUE,
                                    prob = design$probability)]
      X <- X[abs(X) <= trim]
    } else {
      retained_support <- design$support[keep]
      X <- retained_support[sample.int(length(retained_support), n, replace = TRUE,
                                       prob = design$probability[keep])]
    }
    population_support <- design$support[keep]
    population_probability <- design$probability[keep] / sum(design$probability[keep])
  } else {
    if (n_mode == "pretrim") {
      X <- stats::rnorm(n)
      X <- X[abs(X) <= trim]
    } else {
      limits <- stats::pnorm(c(-trim, trim))
      if (limits[1] == limits[2]) stop("'trim' is too small for inverse-CDF sampling.")
      X <- stats::qnorm(stats::runif(n, limits[1], limits[2]))
    }
    population_support <- population_probability <- NULL
  }
  if (!length(X)) stop("Trimming retained no observations.")
  abs_x <- abs(X)
  mu <- switch(mean,
               linear = slope * X,
               quadratic = slope * X + curvature / 2 * X^2,
               ak_spline = sign(X) * curvature / 2 *
                 (abs_x^2 - 2 * pmax(abs_x - knots[1], 0)^2 +
                    2 * pmax(abs_x - knots[2], 0)^2))
  mu <- mu + effect * (X >= 0)
  Y <- mu + noise_sd * stats::rnorm(length(X))
  stress_sample(
    X = X, Y = Y, threshold = 0, tau = effect,
    oracle = list(mean = mu, variance = rep(noise_sd^2, length(X))),
    metadata = list(n_draw = n, n_observed = length(X), n_mode = n_mode,
                    population_support = population_support,
                    population_probability = population_probability,
                    nominal_support = if (population == "discrete") sum(keep) else Inf,
                    design_seed = design_seed,
                    origin = "extension",
                    source = "IW (2019) score design; harness outcome pairing"))
}

# Imbens and Wager (2019), "Optimized Regression Discontinuity Designs",
# Review of Economics and Statistics 101(2), 264-278, accompanying software.
# https://doi.org/10.1162/rest_a_00793
# https://github.com/swager/optrdd/blob/master/example.R
# This is the authors' synthetic SOFTWARE EXAMPLE, not a published Monte Carlo
# table. Defaults reproduce n=4000, 42 grid locations, effect=.4, error SD=.2.
dgp_iw2019_example <- function(n = 4000L, noise_sd = 0.2, effect = 0.4,
                               support = seq(-4, 4, by = 8 / 41.5),
                               steepness = 2) {
  stress_check_n(n)
  if (!is.numeric(support) || any(!is.finite(support)) ||
      !any(support < 0) || !any(support >= 0))
    stop("'support' must contain finite scores on both treatment sides.")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0 ||
      length(effect) != 1L || !is.finite(effect) ||
      length(steepness) != 1L || !is.finite(steepness))
    stop("Noise, effect and steepness must be finite scalars; noise SD >= 0.")
  X <- sample(support, n, replace = TRUE)
  mu <- effect * (X >= 0) + stats::plogis(-steepness * X)
  stress_sample(
    X = X, Y = mu + noise_sd * stats::rnorm(n), threshold = 0, tau = effect,
    oracle = list(mean = mu, variance = rep(noise_sd^2, n)),
    metadata = list(n_draw = n, nominal_support = length(unique(support)),
                    population_support = support, origin = "software_example",
                    source = "Imbens and Wager (2019), optrdd/example.R"))
}
