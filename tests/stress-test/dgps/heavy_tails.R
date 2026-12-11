# Sales and Hansen (2020), Limitless Regression Discontinuity, JEBS 45:143-174,
# Section 5.1, https://doi.org/10.3102/1076998619884904;
# https://files.eric.ed.gov/fulltext/EJ1247335.pdf.
# Published: X~U(-.5,.5), slope .75, error SD .75, n in {50,250,2500};
# errors normal or t3; either constant-zero or independent t3 treatment effects.
# Table 3 uses normal/constant, t3/constant and t3/heterogeneous combinations;
# normal/heterogeneous is supported here as an explicit harness extension.
# Authors' replication: https://github.com/adamSales/lrd/blob/master/R/simCIhet.r,
# makeData(). It uses treatment R>0 and rescales t3 draws by their SAMPLE SD.
# standardization='sample' reproduces that convention; 'population' instead
# scales t3 by sqrt(3), as suggested by the marginal-SD description in the text.
# Sample scaling couples observations, so no iid oracle variance is supplied.
dgp_sales_hansen <- function(n, error = "t3", noise_sd = .75,
                             heterogeneous = FALSE, effect_sd = .75,
                             slope = .75, tau = 0,
                             standardization = c("sample", "population")) {
  stress_check_n(n)
  standardization <- match.arg(standardization)
  if (length(error) != 1L || !error %in% c("normal", "t3"))
    stop("error must be normal or t3.")
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  if (length(heterogeneous) != 1L || is.na(heterogeneous) || !is.logical(heterogeneous))
    stop("heterogeneous must be TRUE or FALSE.")
  if (length(effect_sd) != 1L || !is.finite(effect_sd) || effect_sd < 0)
    stop("effect_sd must be finite and nonnegative.")
  if (length(slope) != 1L || !is.finite(slope) || length(tau) != 1L || !is.finite(tau))
    stop("slope and tau must be finite scalars.")
  X <- runif(n, -.5, .5)
  W <- as.integer(X >= 0)
  if (standardization == "sample" && n < 2L && (error == "t3" || heterogeneous))
    stop("Sample standardization requires at least two observations.")
  eps <- if (error == "normal") rnorm(n, sd = noise_sd) else {
    z <- rt(n, 3)
    scale <- if (standardization == "sample") stats::sd(z) else sqrt(3)
    z / scale
  }
  if (error == "t3") eps <- eps * noise_sd
  effect <- rep(0, n)
  if (heterogeneous) {
    z <- rt(n, 3)
    scale <- if (standardization == "sample") stats::sd(z) else sqrt(3)
    effect <- z / scale
    effect <- effect * effect_sd
  }
  mu <- slope * X + tau * W
  Y <- mu + eps + W * effect
  oracle <- list(mean = mu)
  if (standardization == "population" || (error == "normal" && !heterogeneous))
    oracle$variance <- rep(noise_sd^2, n) + W * heterogeneous * effect_sd^2
  stress_sample(X, Y, tau = tau,
                oracle = oracle,
                metadata = list(heterogeneous = heterogeneous,
                                standardization = standardization))
}

# Sales and Hansen (2020), Limitless Regression Discontinuity, JEBS 45:143-174,
# Section 5.2 and Figure 4, https://doi.org/10.3102/1076998619884904.
# Exact curve formulas are in makeDataShapes() in the authors' replication:
# https://github.com/adamSales/lrd/blob/master/R/simCIhet.r.
# The sine example is also credited there to Wasserman (2006), All of
# Nonparametric Statistics, p.99. Paper rows use n=500, RAW t3 errors, tau=0.
# noise_sd is a marginal SD, so its default sqrt(3) gives exactly raw t3 draws.
dgp_sales_hansen_shapes <- function(n, shape = c("linear", "antisymmetric", "sine"),
                                    error = "t3", noise_sd = sqrt(3), tau = 0) {
  stress_check_n(n)
  shape <- match.arg(shape)
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  if (length(tau) != 1L || !is.finite(tau)) stop("tau must be finite.")
  X <- runif(n, -1, 1)
  mu <- switch(shape,
               linear = .5 * X,
               antisymmetric = ifelse(abs(X) > .5, 3 * X - 1.25 * sign(X), .5 * X),
               sine = sin(3 * X))
  mu <- mu + tau * (X >= 0)
  stress_sample(X, mu + stress_errors(n, error, noise_sd), tau = tau,
                oracle = list(mean = mu, variance = rep(noise_sd^2, n)),
                metadata = list(shape = shape))
}
