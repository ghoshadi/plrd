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
assert(all(SPEC$validity %in% c("standard", "dependence")),
       "Cutoff identification violations must be excluded from coverage benchmarks.")
small_sample <- SPEC$n <= 200L
assert(nrow(SPEC) == 607L && sum(small_sample) == 119L,
       "Small-sample catalogue settings were not fully restored.")
assert(all(!is.na(SPEC$plrd_diff_curvatures[small_sample]) &
             !SPEC$plrd_diff_curvatures[small_sample]) &&
         all(is.na(SPEC$plrd_diff_curvatures[!small_sample])),
       "Catalogue curvature choices must be FALSE for n <= 200 and automatic otherwise.")
assert(sum(grepl("^hinne2022_", SPEC$scenario_id)) == 72L &&
         sum(SPEC$generator == "dgp_kr2018" & SPEC$n == 100L) == 27L &&
         sum(SPEC$generator == "dgp_sales_hansen" & SPEC$n == 50L) == 4L,
       "Previously excluded small-sample literature settings are missing.")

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
balanced <- dgp_froelich_huber(20)
assert(balanced$tau == balanced$metadata$observed_jump,
       "Froelich-Huber target differs from the unadjusted RD jump.")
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
  # Use the population support, not one draw's realized cells: chance failures
  # remain part of the stress test. The eight-strata rule only applies when
  # the scenario requests automatic curvature selection.
  support <- d$metadata[["population_support"]]
  if (is.null(support)) support <- d$metadata[["support"]]
  if (is.na(SPEC$plrd_diff_curvatures[i]) && !is.null(support)) {
    assert(length(unique(support[support < d$threshold])) >= 8L &&
             length(unique(support[support >= d$threshold])) >= 8L,
           paste("Population support cannot supply eight strata per side:", SPEC$scenario_id[i]))
  }
  if (SPEC$generator[i] == "dgp_clustered") {
    assert(length(d$cluster) == length(d$X) && !anyNA(d$cluster),
           paste("Cluster labels missing or misaligned:", SPEC$scenario_id[i]))
    assert(length(unique(d$cluster)) == ceiling(length(d$X) / SPEC$args[[i]]$cluster_size),
           paste("Incorrect cluster count:", SPEC$scenario_id[i]))
  } else {
    assert(is.null(d$cluster), paste("Unexpected cluster labels:", SPEC$scenario_id[i]))
  }
}

# Cluster labels are part of the data contract, not metadata. They must survive
# non-divisible sample sizes and be supplied even when the cluster-shock ICC is 0.
partial_cluster <- dgp_clustered(203, cluster_size = 8L, icc = 0)
expected_cluster <- rep(seq_len(26L), each = 8L)[seq_len(203L)]
assert(identical(partial_cluster$cluster, expected_cluster),
       "Partial final cluster labels are incorrect.")
assert(tail(as.integer(table(partial_cluster$cluster)), 1L) == 3L,
       "The final partial cluster was lost.")
assert(is.null(dgp_pure_noise(20)$cluster), "Unclustered DGP must return cluster=NULL.")
for (ids in list(1:3, c(1, NA_real_), c(1, Inf), list(1, 2))) {
  rejected <- tryCatch({
    stress_sample(c(-1, 1), c(0, 0), cluster = ids)
    FALSE
  }, error = function(e) TRUE)
  assert(rejected, "Invalid cluster labels were accepted.")
}
for (ids in list(c("group-a", "group-b"), factor(c("group-a", "group-b")))) {
  labels <- stress_sample(c(-1, 1), c(0, 0), cluster = ids)$cluster
  assert(identical(as.character(labels), as.character(ids)),
         "Valid character/factor cluster labels were changed.")
}
grid <- dgp_kr2018(10000)
assert(length(unique(grid$X)) == 10L && !any(grid$X == 0), "KR ten-location grid incorrect.")
atom <- dgp_support_variance(1000, support_size = 11, cutoff_mass = .1,
                              sampling = "balanced")
assert(length(unique(atom$X)) == 11 && sum(atom$X == 0) == 100, "Cutoff atom was lost.")
for (variance in c("side_jump", "side_jump_left", "cutoff_spike", "cutoff_dip")) {
  d <- dgp_support_variance(1000, support_size = 10, sampling = "balanced",
                            variance = variance, variance_ratio = 10)
  assert(abs(mean(d$oracle$variance) - 1) < 1e-10,
         paste("Population variance not normalized:", variance))
  assert(abs(max(d$oracle$variance) / min(d$oracle$variance) / 10 - 1) < 1e-10,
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
assert(!any(summary$clustered) && all(is.na(summary$plrd_cluster_robust)),
       "Cluster inference was inferred without successful-fit diagnostics.")
unknown_robust <- paired_run
for (i in which(unknown_robust$raw$method == "plrd"))
  unknown_robust$raw$fit_diagnostics[[i]] <- list(cluster_robust = NA)
assert(all(is.na(summarize_stress(unknown_robust)$plrd_cluster_robust)),
       "Explicitly unknown cluster-robust diagnostics were converted to FALSE.")

# The default is an actual replication count, not just a documented value.
default_run <- run_stress(spec[1L, , drop = FALSE],
                           list(plrd = mock, llr = mock), progress = FALSE)
assert(identical(default_run$metadata$reps, 200L) &&
         all(table(default_run$raw$method) == 200L) &&
         identical(sort(unique(default_run$raw$replication)), seq_len(200L)),
       "The executor did not use 200 replications by default.")

# Exercise SPEC-to-adapter routing without an optional PLRD installation.
# Replace only the package callee in a copy of the real adapter. The stub sees
# the actual diff.curvatures argument constructed by that adapter.
curvature_seen <- list()
plrd_curvature_stub <- function(Y, X, threshold, alpha, seed, diff.curvatures = NULL) {
  assert(length(X) == 20L && length(Y) == 20L, "Curvature fixture was not generated.")
  curvature_seen[length(curvature_seen) + 1L] <<- list(diff.curvatures)
  list(tau.hat = 0, ci.lower = -1, ci.upper = 1, sampling.se = 1, max.bias = 0,
       Lipschitz.constant = 1, diff.curvatures = diff.curvatures,
       gamma = rep(1 / length(X), length(X)))
}
replace_plrd_callee <- function(expr, replacement = quote(plrd_curvature_stub)) {
  if (identical(expr, quote(plrd::plrd))) return(replacement)
  if (is.call(expr)) return(as.call(lapply(expr, replace_plrd_callee, replacement = replacement)))
  expr
}
curvature_adapter <- stress_method_plrd
body(curvature_adapter) <- replace_plrd_callee(body(curvature_adapter))
attr(curvature_adapter, "package") <- NULL
dgp_short_curvature_fixture <- function(n) {
  stress_check_n(n)
  stress_sample(seq(-1, 1, length.out = 20L), rep(0, 20L))
}
curvature_spec <- SPEC[rep(1L, 3L), , drop = FALSE]
curvature_spec$scenario_id <- c("curvature_false", "curvature_automatic", "curvature_true")
curvature_spec$rng_id <- 1:3
curvature_spec$n <- c(200L, 201L, 202L)
curvature_spec$generator <- "dgp_short_curvature_fixture"
curvature_spec$args <- I(rep(list(list()), 3L))
curvature_spec$plrd_diff_curvatures <- c(FALSE, NA, TRUE)
curvature_run <- run_stress(curvature_spec, list(plrd = curvature_adapter),
                            reps = 1L, progress = FALSE)
assert(all(curvature_run$raw$status == "ok") &&
         identical(curvature_seen, list(FALSE, NULL, TRUE)),
       "SPEC curvature choices did not reach PLRD or were inferred from realized sample size.")
requested <- vapply(curvature_run$raw$fit_diagnostics,
                    function(x) x$diff_curvatures_requested, NA)
assert(identical(requested, c(FALSE, NA, TRUE)), "Requested curvature modes were not recorded.")
assert(all(vapply(curvature_run$raw$fit_diagnostics,
                   function(x) identical(x$cluster_robust, FALSE), TRUE)),
       "Unclustered PLRD calls were labeled as cluster-robust.")

# Older/custom SPECs without the optional column keep PLRD's NULL default.
curvature_legacy <- curvature_spec[2L, , drop = FALSE]
curvature_legacy$plrd_diff_curvatures <- NULL
legacy_run <- run_stress(curvature_legacy, list(plrd = curvature_adapter),
                         reps = 1L, progress = FALSE)
assert(identical(legacy_run$raw$status, "ok") &&
         length(curvature_seen) == 4L && is.null(curvature_seen[[4L]]),
       "A SPEC without a curvature override did not retain automatic selection.")

# Both methods must receive exactly the generated row-aligned cluster vector.
# The labels cannot be reconstructed merely from repeated score values.
cluster_spec <- SPEC[which(SPEC$generator == "dgp_clustered")[1L], , drop = FALSE]
cluster_spec$scenario_id <- "cluster_alignment"
cluster_spec$n <- 203L
cluster_spec$args[[1L]] <- list(cluster_size = 8L, icc = .4, profile = "lee")
cluster_mock <- function(d, level, seed) {
  assert(identical(d$cluster, expected_cluster), "Executor dropped or reordered cluster IDs.")
  assert(all(vapply(split(d$X, d$cluster, drop = TRUE), function(x) length(unique(x)) == 1L, TRUE)),
         "Cluster IDs do not align with their shared scores.")
  assert(is.null(d$tau) && is.null(d$oracle), "Oracle values leaked with clusters.")
  list(estimate = 0, lower = -Inf, upper = Inf,
       diagnostics = list())
}
plrd_cluster_stub <- function(Y, X, threshold, alpha, seed,
                              diff.curvatures = NULL, clusters = NULL) {
  cluster_mock(list(X = X, Y = Y, threshold = threshold, cluster = clusters), alpha, seed)
  list(tau.hat = 0, ci.lower = -Inf, ci.upper = Inf,
       sampling.se = 1, max.bias = 0, Lipschitz.constant = 1,
       diff.curvatures = diff.curvatures, clusters = clusters, rho = .5,
       gamma = rep(1 / length(X), length(X)))
}
cluster_plrd_mock <- stress_method_plrd
body(cluster_plrd_mock) <- replace_plrd_callee(body(cluster_plrd_mock), quote(plrd_cluster_stub))
attr(cluster_plrd_mock, "package") <- NULL
cluster_llr_mock <- function(d, level, seed) {
  f <- cluster_mock(d, level, seed)
  f$diagnostics <- list(cluster_robust = TRUE)
  f
}
cluster_results <- run_stress(cluster_spec,
                              list(plrd = cluster_plrd_mock, llr = cluster_llr_mock),
                              reps = 2L, progress = FALSE)
assert(nrow(cluster_results$raw) == 4L && all(cluster_results$raw$status == "ok") &&
         all(cluster_results$raw$clustered), "Clustered execution was not recorded.")
assert(all(vapply(cluster_results$raw$sample_diagnostics, function(x)
  x$n_clusters == 26L && x$clusters_left + x$clusters_right == 26L, TRUE)),
  "Cluster count diagnostics are incorrect.")
assert(all(vapply(cluster_results$raw$fit_diagnostics[
  cluster_results$raw$method == "plrd"], function(x)
    identical(x$cluster_robust, TRUE), TRUE)),
  "PLRD cluster-robust inference diagnostics were lost.")
assert(all(vapply(cluster_results$raw$fit_diagnostics[
  cluster_results$raw$method == "llr"], function(x)
    identical(x$cluster_robust, TRUE), TRUE)),
  "LLR cluster-robust inference diagnostics were lost.")
cluster_summary <- summarize_stress(cluster_results)
assert(cluster_summary$clustered && cluster_summary$plrd_cluster_robust,
       "Successful PLRD cluster-robust inference is not visible in the summary.")

# Labels must reach PLRD unchanged, not just the executor or an intermediate mock.
dgp_labeled_cluster_fixture <- function(n, label_type) {
  d <- dgp_clustered(n, cluster_size = 8L, icc = .4, profile = "lee")
  labels <- paste0("group-", d$cluster)
  d$cluster <- if (label_type == "factor") factor(labels,
    levels = c("unused", paste0("group-", seq_len(26L)))) else labels
  d
}
numeric_cluster <- expected_cluster
for (label_type in c("character", "factor")) {
  labels <- paste0("group-", numeric_cluster)
  expected_cluster <- if (label_type == "factor") factor(labels,
    levels = c("unused", paste0("group-", seq_len(26L)))) else labels
  labeled_spec <- cluster_spec
  labeled_spec$generator <- "dgp_labeled_cluster_fixture"
  labeled_spec$args[[1L]] <- list(label_type = label_type)
  labeled_run <- run_stress(labeled_spec, list(plrd = cluster_plrd_mock),
                             reps = 1L, progress = FALSE)
  assert(identical(labeled_run$raw$status, "ok"),
         paste("PLRD cluster argument changed", label_type, "labels."))
}
expected_cluster <- numeric_cluster

# Preserve clustered fit errors and never retry without the supplied cluster IDs.
cluster_calls <- 0L
plrd_cluster_error_stub <- function(..., clusters = NULL) {
  cluster_calls <<- cluster_calls + 1L
  assert(identical(clusters, expected_cluster), "A clustered fit retried as independent.")
  stop("intentional clustered fit failure")
}
cluster_error_adapter <- stress_method_plrd
body(cluster_error_adapter) <- replace_plrd_callee(body(cluster_error_adapter), quote(plrd_cluster_error_stub))
attr(cluster_error_adapter, "package") <- NULL
cluster_error_run <- run_stress(cluster_spec,
  list(plrd = cluster_error_adapter, llr = cluster_llr_mock), reps = 2L, progress = FALSE)
failed_plrd <- cluster_error_run$raw[cluster_error_run$raw$method == "plrd", ]
assert(cluster_calls == 2L && all(failed_plrd$status == "fit_error") &&
         all(failed_plrd$error == "intentional clustered fit failure"),
       "Clustered fit errors were hidden or retried without clusters.")
assert(is.na(summarize_stress(cluster_error_run)$plrd_cluster_robust),
       "Failed PLRD fits were labeled as successful cluster-robust inference.")

# Three known replications distinguish the MSE ratio (.25) from its square root
# (.5), exclude an unmatched LLR error from the ratio, and check coverage's
# method-specific successful-fit denominators.
fixture_raw <- data.frame(
  scenario_id = "known", replication = rep(1:3, 2),
  method = rep(c("plrd", "llr"), each = 3), truth = 0,
  estimate = c(1, 2, NA, 2, 4, 6),
  lower = c(-1, 1, NA, -1, -1, -1), upper = c(1, 3, NA, 3, 5, 7),
  status = c("ok", "ok", "fit_error", "ok", "ok", "ok"),
  clustered = FALSE,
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

# Optional real-package regression: shared-score clusters require residual-
# based cluster-robust variance rather than a degenerate clustered NN fit.
if (requireNamespace("rdrobust", quietly = TRUE)) {
  set.seed(42)
  real_cluster <- dgp_clustered(10000L, cluster_size = 5L, icc = .6, profile = "lee")
  actual <- suppressWarnings(stress_method_llr(real_cluster, .95, 1L))
  reference <- suppressWarnings(rdrobust::rdrobust(
    real_cluster$Y, real_cluster$X, c = real_cluster$threshold,
    p = 1, bwselect = "mserd", level = 95, cluster = real_cluster$cluster, vce = "hc0"))
  assert(identical(actual$estimate, as.numeric(reference$coef[1L])) &&
           identical(c(actual$lower, actual$upper), as.numeric(reference$ci[1L, ])) &&
           isTRUE(actual$diagnostics$cluster_robust),
         "LLR adapter did not use the clustered conventional estimate and interval.")
  real_cluster$cluster <- factor(paste0("group-", real_cluster$cluster),
                                levels = c("unused", paste0("group-", 1:2000)))
  labeled <- suppressWarnings(stress_method_llr(real_cluster, .95, 1L))
  assert(isTRUE(all.equal(c(labeled$estimate, labeled$lower, labeled$upper),
                          c(actual$estimate, actual$lower, actual$upper), tolerance = 1e-10)),
         "Cluster labels changed the LLR fit.")
  set.seed(43)
  iid_sample <- dgp_pure_noise(1000L)
  iid_actual <- stress_method_llr(iid_sample, .95, 1L)
  iid_reference <- rdrobust::rdrobust(iid_sample$Y, iid_sample$X,
                                    c = 0, p = 1, bwselect = "mserd", level = 95)
  assert(identical(iid_actual$estimate, as.numeric(iid_reference$coef[1L])) &&
           identical(c(iid_actual$lower, iid_actual$upper), as.numeric(iid_reference$ci[1L, ])) &&
           identical(iid_actual$diagnostics$cluster_robust, FALSE),
         "Unclustered LLR behavior changed.")
}
cat(sprintf("Harness checks passed: %d SPEC scenarios, truth/RNG/support/variance/failure checks.\n", nrow(SPEC)))
