# Manual simulation infrastructure. Sourcing this file never runs simulations.

stress_capture <- function(fun) {
  warnings <- messages <- character()
  error <- NA_character_
  start <- proc.time()[["elapsed"]]
  value <- tryCatch(withCallingHandlers(fun(),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) {
      messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage")
    }), error = function(e) { error <<- conditionMessage(e); NULL })
  list(value = value, error = error, warnings = paste(unique(warnings), collapse = "\n"),
       messages = paste(unique(messages), collapse = "\n"),
       elapsed = proc.time()[["elapsed"]] - start)
}

stress_git <- function(repo, args) {
  out <- suppressWarnings(system2("git", c("-C", shQuote(repo), args),
                                  stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) return(NA_character_)
  paste(out, collapse = "\n")
}

stress_checkout_fingerprint <- function(repo) {
  files <- c(file.path(repo, c("DESCRIPTION", "NAMESPACE")),
             sort(list.files(file.path(repo, "R"), full.names = TRUE,
                             recursive = TRUE, pattern = "\\.[Rr]$")))
  stats::setNames(unname(tools::md5sum(files)), substring(files, nchar(repo) + 2L))
}

# Install the checkout into an isolated library, never into the user's library.
# An existing loaded PLRD namespace is accepted only if it matches this build.
stress_install_checkout <- function(repo = STRESS_REPO,
                                    library = file.path(tempdir(), "plrd-stress-library")) {
  repo <- normalizePath(repo, mustWork = TRUE)
  dir.create(library, recursive = TRUE, showWarnings = FALSE)
  library <- normalizePath(library, mustWork = TRUE)
  fingerprint <- stress_checkout_fingerprint(repo)
  manifest_file <- file.path(library, "plrd-stress-build.rds")
  previous <- if (file.exists(manifest_file)) readRDS(manifest_file) else NULL
  current <- !is.null(previous) && identical(previous$repo, repo) &&
    identical(previous$fingerprint, fingerprint) &&
    file.exists(file.path(library, "plrd", "DESCRIPTION"))
  if ("plrd" %in% loadedNamespaces()) {
    loaded <- normalizePath(getNamespaceInfo(asNamespace("plrd"), "path"))
    if (!current || loaded != file.path(library, "plrd"))
      stop("A different PLRD build is already loaded. Start a fresh R session to test the checkout.")
  }
  if (!current) {
    log <- suppressWarnings(system2(file.path(R.home("bin"), "R"),
      c("CMD", "INSTALL", "--no-multiarch", paste0("--library=", shQuote(library)),
        shQuote(repo)), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(log, "status")))
      stop("Could not install PLRD checkout:\n", paste(log, collapse = "\n"))
    previous <- list(repo = repo, fingerprint = fingerprint,
                     git_sha = stress_git(repo, c("rev-parse", "HEAD")),
                     git_status = stress_git(repo, c("status", "--porcelain")),
                     library = library, install_log = log)
    saveRDS(previous, manifest_file)
  }
  loadNamespace("plrd", lib.loc = library)
  previous$package_path <- getNamespaceInfo(asNamespace("plrd"), "path")
  previous$version <- as.character(utils::packageVersion("plrd", lib.loc = library))
  previous
}

stress_support_diagnostics <- function(d) {
  x <- d$X - d$threshold
  left <- x[x < 0]; right <- x[x >= 0]
  all_support <- sort(unique(x))
  counts <- table(x)
  list(n_observed = length(x), n_left = length(left), n_right = length(right),
       support_left = length(unique(left)), support_right = length(unique(right)),
       distance_left = if (length(left)) min(abs(left)) else NA_real_,
       distance_right = if (length(right)) min(abs(right)) else NA_real_,
       cutoff_n = sum(x == 0),
       largest_gap = if (length(all_support) > 1L) max(diff(all_support)) else NA_real_,
       min_cell_n = if (length(counts)) min(counts) else NA_integer_,
       max_cell_n = if (length(counts)) max(counts) else NA_integer_)
}

stress_fit_diagnostics <- function(fit, d) {
  a <- fit$diagnostics
  if (is.null(a)) a <- list()
  w <- a$weights
  if (!is.null(w) && length(w) == length(d$X) && all(is.finite(w))) {
    ess <- function(z) if (sum(z^2) > 0) sum(z)^2 / sum(z^2) else NA_real_
    a$weight_l1 <- sum(abs(w)); a$max_abs_weight <- max(abs(w))
    a$weight_ess_left <- ess(w[d$X < d$threshold])
    a$weight_ess_right <- ess(w[d$X >= d$threshold])
  }
  a$weights <- NULL                 # Do not save n weights for every fit.
  x <- d$X - d$threshold
  if (!is.null(a$bandwidth_left))
    a$selected_support_left <- length(unique(x[x < 0 & abs(x) <= a$bandwidth_left]))
  if (!is.null(a$bandwidth_right))
    a$selected_support_right <- length(unique(x[x >= 0 & abs(x) <= a$bandwidth_right]))
  a
}

stress_valid_fit <- function(fit) {
  is.list(fit) && all(c("estimate", "lower", "upper") %in% names(fit)) &&
    is.numeric(fit$estimate) && length(fit$estimate) == 1L && is.finite(fit$estimate) &&
    is.numeric(fit$lower) && length(fit$lower) == 1L && !is.na(fit$lower) &&
    is.numeric(fit$upper) && length(fit$upper) == 1L && !is.na(fit$upper) &&
    fit$lower <= fit$upper && fit$lower != Inf && fit$upper != -Inf &&
    (is.null(fit$diagnostics) || is.list(fit$diagnostics))
}

run_stress <- function(spec = SPEC,
                       methods = METHODS[c("plrd", "rdrobust", "RDHonest")],
                       reps = 100L, seed = 2026L, level = .95,
                       checkout = STRESS_REPO, install_checkout = TRUE,
                       library = file.path(tempdir(), "plrd-stress-library"),
                       output_dir = NULL, progress = interactive()) {
  validate_stress_spec(spec)
  stress_check_n(reps)
  if (length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 ||
      seed > .Machine$integer.max) stop("'seed' must be a nonnegative integer.")
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("'level' must be strictly between zero and one.")
  if (!length(methods) || is.null(names(methods)) || any(!nzchar(names(methods))) ||
      anyDuplicated(names(methods)) || !all(vapply(methods, is.function, TRUE)))
    stop("'methods' must be a nonempty list of uniquely named functions.")
  packages <- unique(unlist(lapply(methods, attr, which = "package")))
  build <- NULL
  if ("plrd" %in% packages && install_checkout)
    build <- stress_install_checkout(checkout, library)
  for (p in packages)
    if (!requireNamespace(p, quietly = TRUE)) stop("Install optional baseline package '", p, "'.")
  package_info <- lapply(packages, function(p) list(
    package = p, version = as.character(utils::packageVersion(p)),
    path = getNamespaceInfo(asNamespace(p), "path")))
  metadata <- list(seed = seed, level = level, reps = reps,
                   rng = "L'Ecuyer-CMRG: scenario streams, replication substreams",
                   build = build, packages = package_info,
                   methods = lapply(methods, function(f) list(
                     body = deparse(body(f)), config = attr(f, "configuration"))),
                   harness = list(git_sha = stress_git(checkout, c("rev-parse", "HEAD")),
                     git_status = stress_git(checkout, c("status", "--porcelain")),
                     files_md5 = tools::md5sum(list.files(STRESS_ROOT,
                       recursive = TRUE, full.names = TRUE, pattern = "\\.R$"))),
                   session = utils::sessionInfo())
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(file.path(output_dir, "manifest.rds")))
      stop("output_dir already contains a run manifest; choose a fresh directory.")
    saveRDS(list(spec = spec, metadata = metadata), file.path(output_dir, "manifest.rds"))
  }
  # Scenario ids are persistent catalogue integers, unaffected by filtering/order.
  # No method consumes these streams: each method restarts from the same saved
  # post-generation state, so adding/reordering methods never changes the data.
  scenario_states <- stress_with_seed(seed, function() {
    RNGkind("L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
    set.seed(seed)
    state <- get(".Random.seed", envir = .GlobalEnv)
    states <- vector("list", max(spec$rng_id))
    for (i in seq_along(states)) {
      states[[i]] <- state; state <- parallel::nextRNGStream(state)
    }
    states
  })
  results <- vector("list", nrow(spec))
  for (s in seq_len(nrow(spec))) {
    state <- scenario_states[[spec$rng_id[s]]]
    rows <- vector("list", reps * length(methods)); k <- 0L
    generator <- get(spec$generator[s], mode = "function", inherits = TRUE)
    for (r in seq_len(reps)) {
      generated <- stress_capture(function() stress_with_rng(state, function() {
        d <- do.call(generator, c(list(n = spec$n[s]), spec$args[[s]]))
        # Revalidate custom generators as well as catalogue generators.
        d <- stress_sample(d$X, d$Y, d$threshold, d$tau, d$Z,
                           if (is.null(d$oracle)) list() else d$oracle,
                           if (is.null(d$metadata)) list() else d$metadata)
        fit_seed <- sample.int(.Machine$integer.max, 1L)
        list(d = d, fit_seed = fit_seed,
             method_rng = get(".Random.seed", envir = .GlobalEnv))
      }))
      state <- parallel::nextRNGSubStream(state)
      data_ok <- is.na(generated$error)
      if (data_ok) {
        d <- generated$value$d
        info <- stress_support_diagnostics(d)
        # Deliberately exclude tau and oracle values from ordinary estimators.
        method_data <- d[c("X", "Y", "Z", "W", "threshold")]
        if (!is.null(d$metadata$cluster)) method_data$cluster <- d$metadata$cluster
      }
      for (method in names(methods)) {
        k <- k + 1L
        base <- data.frame(scenario_id = spec$scenario_id[s], replication = r,
                           method = method, rng_id = spec$rng_id[s], n_draw = spec$n[s],
                           truth = if (data_ok) d$tau else NA_real_,
                           estimate = NA_real_, lower = NA_real_, upper = NA_real_,
                           status = "generation_error", error = generated$error,
                           warnings = generated$warnings, messages = generated$messages,
                           elapsed = NA_real_, generation_elapsed = generated$elapsed,
                           stringsAsFactors = FALSE)
        base$sample_diagnostics <- I(list(if (data_ok) info else list()))
        saved_metadata <- if (data_ok) d$metadata else list()
        saved_metadata$cluster <- NULL  # group membership can be length n
        base$dgp_metadata <- I(list(saved_metadata))
        base$fit_diagnostics <- I(list(list()))
        if (data_ok) {
          fitted <- stress_capture(function() stress_with_rng(generated$value$method_rng,
            function() methods[[method]](method_data, level = level,
                                         seed = generated$value$fit_seed)))
          base$elapsed <- fitted$elapsed
          base$error <- fitted$error
          base$warnings <- paste(Filter(nzchar, c(base$warnings, fitted$warnings)), collapse = "\n")
          base$messages <- paste(Filter(nzchar, c(base$messages, fitted$messages)), collapse = "\n")
          if (!is.na(fitted$error)) base$status <- "fit_error"
          else if (!stress_valid_fit(fitted$value)) {
            base$status <- "invalid_result"
            base$error <- "Estimator returned a nonfinite estimate or malformed interval."
          } else {
            base$status <- "ok"
            base$estimate <- fitted$value$estimate
            base$lower <- fitted$value$lower; base$upper <- fitted$value$upper
            details <- stress_capture(function() stress_fit_diagnostics(fitted$value, d))
            if (is.na(details$error)) base$fit_diagnostics <- I(list(details$value))
            else {
              base$status <- "invalid_result"
              base$error <- paste("Could not extract adapter diagnostics:", details$error)
            }
          }
        }
        rows[[k]] <- base
      }
    }
    results[[s]] <- do.call(rbind, rows)
    if (!is.null(output_dir))
      saveRDS(results[[s]], file.path(output_dir, paste0(spec$scenario_id[s], ".rds")))
    if (progress) message(sprintf("[%d/%d] %s: %d/%d fits returned intervals", s,
      nrow(spec), spec$scenario_id[s], sum(results[[s]]$status == "ok"), nrow(results[[s]])))
  }
  raw <- do.call(rbind, results); rownames(raw) <- NULL
  structure(list(raw = raw, spec = spec, metadata = metadata), class = "stress_results")
}

summarize_stress <- function(results, baseline = "rdrobust") {
  if (!inherits(results, "stress_results")) stop("Expected run_stress() results.")
  raw <- results$raw
  groups <- split(seq_len(nrow(raw)), interaction(
    match(raw$scenario_id, unique(raw$scenario_id)),
    match(raw$method, unique(raw$method)), drop = TRUE))
  summary <- lapply(groups, function(idx) {
    z <- raw[idx, , drop = FALSE]; ok <- z$status == "ok"
    n_ok <- sum(ok)
    covered <- ok & z$lower <= z$truth & z$truth <= z$upper
    coverage <- if (n_ok) sum(covered) / n_ok else NA_real_
    point_error <- z$estimate[ok] - z$truth[ok]
    b <- raw[raw$scenario_id == z$scenario_id[1L] & raw$method == baseline &
               raw$status == "ok", , drop = FALSE]
    paired <- merge(z[ok, c("replication", "estimate", "truth")],
                    b[, c("replication", "estimate")], by = "replication", suffixes = c("", "_baseline"))
    denominator <- if (nrow(paired)) sqrt(mean((paired$estimate_baseline - paired$truth)^2)) else NA_real_
    ratio <- if (nrow(paired) && is.finite(denominator) && denominator > 0)
      sqrt(mean((paired$estimate - paired$truth)^2)) / denominator else NA_real_
    data.frame(scenario_id = z$scenario_id[1L], method = z$method[1L],
      attempted = nrow(z), successful = n_ok, failed = sum(!ok),
      coverage = coverage,
      coverage_mcse = if (n_ok) sqrt(coverage * (1 - coverage) / n_ok) else NA_real_,
      covered_and_returned = sum(covered) / nrow(z),
      rmse = if (n_ok) sqrt(mean(point_error^2)) else NA_real_,
      bias = if (n_ok) mean(point_error) else NA_real_,
      mean_width = if (n_ok) mean(z$upper[ok] - z$lower[ok]) else NA_real_,
      unbounded = sum(ok & (!is.finite(z$lower) | !is.finite(z$upper))),
      mean_seconds = if (any(!is.na(z$elapsed))) mean(z$elapsed, na.rm = TRUE) else NA_real_,
      baseline = baseline, paired_n = nrow(paired), paired_rmse_ratio = ratio,
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, summary); rownames(out) <- NULL
  out
}
