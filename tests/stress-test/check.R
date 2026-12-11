# Manual, deterministic checks for the opt-in harness (base R only).
# Rscript /path/to/plrd/tests/stress-test/check.R
check_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(check_file)), "load.R"))
assert <- function(ok, description) {
  if (!isTRUE(ok)) stop(description, call. = FALSE)
}

# Loading definitions is side-effect-free with respect to the RNG.
set.seed(123)
before <- .Random.seed
source(file.path(STRESS_ROOT, "load.R"))
assert(identical(before, .Random.seed), "Loading changed the caller RNG.")
assert(!anyDuplicated(SPEC$scenario_id), "Duplicated scenario ids.")
assert(any(SPEC$scenario_id == "plrd_pure_noise_n500"), "PLRD pure-noise profile missing.")
assert(all(vapply(SPEC$args, is.list, TRUE)), "SPEC parameters are not lists.")
assert(identical(names(METHODS), c("plrd", "llr")), "Unexpected default estimator.")

# Exact reproduction of the PLRD repository's original pure-noise draw sequence.
set.seed(17); expected_x <- runif(500, -1, 1); expected_y <- rnorm(500)
set.seed(17); pure <- dgp_pure_noise(500)
assert(identical(pure$X, expected_x) && identical(pure$Y, expected_y) && pure$tau == 0,
       "Pure-noise setting differs from the original PLRD generator.")
truth <- c(lee = .04, cct_ludwig = -3.45, cct_curvature = .04,
           quad = 0, cate1 = .1, cate2 = .1, cubic = 0, ai_constant = 1)
for (p in names(truth))
  assert(abs(dgp_polynomial(20, profile = p)$tau - truth[p]) < 1e-12,
         paste("Incorrect exact polynomial target:", p))
assert(abs(dgp_ccft(20)$tau - .0494) < 1e-12, "CCFT cutoff covariate mean omitted.")
assert(abs(dgp_kreiss_rothe(20)$tau - .02) < 1e-12, "KR covariate truth incorrect.")
for (sd in c(0, .01, 1, 10))
  assert(all(is.finite(dgp_kreiss_rothe(20, noise_sd = sd)$Y)),
         "Scaling KR noise made the joint covariance invalid.")

# Every SPEC row is actually generatable; bound sample size, but retain at least
# 200 observations so balanced 200-location configurations remain meaningful.
for (i in seq_len(nrow(SPEC))) {
  set.seed(i)
  d <- do.call(get(SPEC$generator[i]), c(list(n = min(SPEC$n[i], 200L)), SPEC$args[[i]]))
  assert(length(d$X) == length(d$Y) && all(is.finite(d$Y)) && is.finite(d$tau),
         paste("Invalid generated sample:", SPEC$scenario_id[i]))
  assert(identical(d$W, as.integer(d$X >= d$threshold)), "Non-sharp assignment.")
}
grid <- dgp_kr2018(10000)
assert(length(unique(grid$X)) == 10L && !any(grid$X == 0), "KR ten-location grid incorrect.")
atom <- dgp_support_variance(1000, support_size = 11, cutoff_mass = .1,
                              sampling = "balanced")
assert(length(unique(atom$X)) == 11 && sum(atom$X == 0) == 100, "Cutoff atom was lost.")
for (variance in c("side_jump", "side_jump_left", "cutoff_spike", "cutoff_dip")) {
  d <- dgp_support_variance(1000, support_size = 10, sampling = "balanced",
                            variance = variance, variance_ratio = 1e6)
  assert(abs(mean(d$oracle$variance) - 1) < 1e-10,
         paste("Population variance not normalized:", variance))
  assert(abs(max(d$oracle$variance) / min(d$oracle$variance) / 1e6 - 1) < 1e-10,
         paste("Requested variance ratio not realized:", variance))
}
set.seed(19); before <- .Random.seed
population <- .iw_design_population(40, 2)
assert(identical(before, .Random.seed), "IW population construction changed caller RNG.")
assert(sum(abs(population$support) <= 1) == 26L, "IW published fixed population changed.")
assert(length(unique(dgp_iw2019_example(10000)$X)) == 42L, "IW software example grid incorrect.")

# Executor tests use real random draws and mock adapters, so no optional package
# or stochastic claim about coverage is needed to test accounting and replay.
spec <- SPEC[c(1L, 2L), , drop = FALSE]
mock <- function(d, level, seed) {
  assert(is.null(d$tau) && is.null(d$oracle), "Oracle values leaked into an estimator.")
  list(estimate = mean(d$Y), lower = -Inf, upper = Inf)
}
bad <- function(d, level, seed) stop("intentional adapter failure")
invalid <- function(d, level, seed) list(estimate = NaN, lower = 0, upper = 1)
bad_diag <- function(d, level, seed) list(estimate = 0, lower = -1, upper = 1, diagnostics = 1)
warn <- function(d, level, seed) { warning("intentional warning"); mock(d, level, seed) }
set.seed(91); before <- .Random.seed
full <- run_stress(spec, list(mock = mock, bad = bad, invalid = invalid,
                              bad_diag = bad_diag, warn = warn), reps = 3L, progress = FALSE)
assert(identical(before, .Random.seed), "Executor changed caller RNG.")
subset <- run_stress(spec[2:1, ], list(warn = warn, mock = mock), reps = 3L, progress = FALSE)
key <- function(z) order(z$scenario_id, z$replication, z$method)
a <- full$raw[full$raw$method %in% c("mock", "warn"), ]
b <- subset$raw
assert(identical(a$estimate[key(a)], b$estimate[key(b)]), "Reordering/subsetting changed data.")
assert(all(full$raw$status[full$raw$method == "bad"] == "fit_error"), "Errors were discarded.")
assert(all(full$raw$status[full$raw$method %in% c("invalid", "bad_diag")] == "invalid_result"),
       "Malformed adapter results were accepted.")
assert(all(nzchar(full$raw$warnings[full$raw$method == "warn"])), "Warnings were lost.")
paired_run <- run_stress(spec, list(plrd = mock, llr = mock), reps = 3L, progress = FALSE)
summary <- summarize_stress(paired_run)
assert(all(summary$plrd_successful == 3 & summary$llr_successful == 3),
       "Successful-fit counts are incorrect.")
assert(all(summary$plrd_coverage == 1 & summary$llr_coverage == 1),
       "Unbounded valid intervals rejected.")
assert(all(summary$mse_ratio == 1), "Equal estimators must have MSE ratio one.")

# Three known replications distinguish the MSE ratio (.25) from its square root
# (.5), exclude an unmatched LLR error from the ratio, and check coverage's
# method-specific successful-fit denominators.
fixture_raw <- data.frame(
  scenario_id = "known", replication = rep(1:3, 2),
  method = rep(c("plrd", "llr"), each = 3), truth = 0,
  estimate = c(1, 2, NA, 2, 4, 6),
  lower = c(-1, 1, NA, -1, -1, -1), upper = c(1, 3, NA, 3, 5, 7),
  status = c("ok", "ok", "fit_error", "ok", "ok", "ok"),
  stringsAsFactors = FALSE)
fixture <- structure(list(raw = fixture_raw), class = "stress_results")
known <- summarize_stress(fixture)
assert(known$attempted == 3 && known$plrd_successful == 2 &&
         known$llr_successful == 3 && known$paired_n == 2,
       "Failure or common-success denominators are incorrect.")
assert(known$plrd_coverage == .5 && known$llr_coverage == 1,
       "Coverage does not use each method's successful intervals.")
assert(abs(known$mse_ratio - .25) < 1e-12,
       "Expected the paired MSE ratio, not the RMSE ratio.")
fixture$raw$status[fixture$raw$method == "plrd"] <- "fit_error"
assert(is.na(summarize_stress(fixture)$mse_ratio), "Empty paired set must give NA.")
fixture$raw <- fixture_raw
fixture$raw$estimate[fixture$raw$method == "llr"] <- 0
assert(is.na(summarize_stress(fixture)$mse_ratio), "Zero LLR MSE must give NA.")

# Legal dots in method/scenario names must not merge distinct summary groups.
dotted <- spec; dotted$scenario_id <- c("a.b", "a")
collision <- run_stress(dotted, list(plrd = mock, llr = mock), reps = 1L, progress = FALSE)
assert(nrow(summarize_stress(collision)) == 2L, "Summary keys collided.")
cat(sprintf("Harness checks passed: %d SPEC scenarios, truth/RNG/support/variance/failure checks.\n", nrow(SPEC)))
