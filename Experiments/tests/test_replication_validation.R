# Run with Rscript; no estimator, parquet, or Python dependencies are needed.
file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
experiments <- dirname(dirname(normalizePath(file.arg)))
source(file.path(experiments, "replication_validation.R"))
definitions <- new.env()
sys.source(file.path(experiments, "WGAN_experiments", "evaluations", "wgan_eval_helper.R"), definitions)

rows_for <- function(group, groups) {
  values <- setNames(list(groups, 1:2, definitions$methods), c(group, "rep", "method"))
  data <- do.call(expand.grid, c(values, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
  data$estimate <- data$rep - 1
  data$lower <- data$estimate - 1
  data$upper <- data$estimate + 1
  data$diff.curv <- FALSE
  data$error <- NA_character_
  data$cpu <- 0
  data
}

expect_error <- function(expr, pattern) {
  message <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  stopifnot(!is.na(message), grepl(pattern, message, fixed = TRUE))
}

example <- rows_for("setting", 0:4)
check <- function(data) validate_replications(data, "setting", 0:4, 2, definitions$methods)
stopifnot(is.null(check(example)))
expect_error(check(example[example$rep == 1, ]), "Incomplete replication results")
expect_error(check(example[example$setting != 0, ]), "Incomplete replication results")
expect_error(check(rbind(example, example[example$rep == 1, ])), "Duplicate replication keys")
expect_error(check(transform(example, rep = rep + 1)), "Replication IDs")
expect_error(check(transform(example, rep = 1.5)), "Replication IDs")
expect_error(check(transform(example, rep = NA_real_)), "Replication IDs")
expect_error(check(example[-1, ]), "Missing method rows")
expect_error(check(transform(example, setting = 99)), "Unknown or missing setting")
expect_error(check(transform(example, method = "unknown")), "Unknown or missing method")
expect_error(check(example[FALSE, ]), "No replication rows")
expect_error(check(example[setdiff(names(example), "error")]), "missing required columns")
for (message in c("fit failed", "")) {
  failed <- example
  failed$error[1] <- message
  expect_error(check(failed), "Failed fits recorded")
}
for (column in c("estimate", "lower", "upper")) {
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    failed <- example
    failed[[column]][1] <- value
    expect_error(check(failed), "must be numeric and finite")
  }
  failed <- example
  failed[[column]] <- as.character(failed[[column]])
  expect_error(check(failed), "must be numeric and finite")
}
expect_error(check(transform(example, lower = upper + 1)), "Invalid confidence intervals")

# Exercise both real tables entrypoints in subprocesses, replacing only library loading.
# Tables mode itself needs base R and the sourced helpers, so fitting dependencies are unnecessary.
literal <- function(x) paste(capture.output(dput(x)), collapse = "\n")
run_tables <- function(script, data, file, main, expected.status, error = NULL, expected.rmse = NULL) {
  run <- tempfile("replication_validation_")
  dir.create(file.path(run, "output"), recursive = TRUE)
  on.exit(unlink(run, recursive = TRUE))
  write.csv(data, file.path(run, "output", file), row.names = FALSE)
  wrapper <- file.path(run, "run.R")
  writeLines(c("library <- function(...) invisible(NULL)",
               paste0("script <- ", literal(script)), paste0("run <- ", literal(run)),
               'commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c("tables", run, "2") else paste0("--file=", script)',
               "source(script)"), wrapper)
  output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                      c("--vanilla", shQuote(wrapper)), stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  if (status != expected.status) stop(paste(output, collapse = "\n"))
  tables <- c(main, sub("_main\\.csv$", "_ablation.csv", main))
  stopifnot(all(file.exists(file.path(run, tables)) == (expected.status == 0)))
  if (expected.status != 0) stopifnot(!any(grepl("Main table", output, fixed = TRUE)))
  if (!is.null(error)) stopifnot(any(grepl(error, output, fixed = TRUE)))
  if (!is.null(expected.rmse)) {
    table <- read.csv(file.path(run, main))
    stopifnot(isTRUE(all.equal(table$conventional_rmse[1], expected.rmse)))
  }
}

truths <- read.csv(file.path(experiments, "WGAN_experiments", "evaluations", "ground_truths.csv"))
targets <- list(
  list(script = file.path(experiments, "Simulations", "run_simu.R"), group = "setting", groups = 0:4,
       file = "setting0_reps00001-00002.csv", main = "simu_table_main.csv", truth = 0),
  list(script = file.path(experiments, "WGAN_experiments", "evaluations", "wgan_eval.R"),
       group = "dataset", groups = definitions$datasets$file, file = "Lee_reps00001-00002.csv",
       main = "wgan_table_main.csv", truth = truths$truth[match(definitions$datasets$file[1], truths$dataset)]))
for (target in targets) {
  data <- rows_for(target$group, target$groups)
  run <- function(rows, status, error = NULL, rmse = NULL) {
    run_tables(target$script, rows, target$file, target$main, status, error, rmse)
  }
  run(data, 0, rmse = sqrt(mean((c(0, 1) - target$truth)^2)))
  run(rbind(data, data[data$rep == 1, ]), 1, "Duplicate replication keys")
  run(transform(data, rep = rep + 1), 1, "Replication IDs")
  run(data[-1, ], 1, "Missing method rows")
  run(data[data$rep == 1, ], 1, "Incomplete replication results")
  run(data[data[[target$group]] != target$groups[1], ], 1, "Incomplete replication results")
  for (message in c("fit failed", "")) {
    failed <- data
    failed$error[1] <- message
    run(failed, 1, "Failed fits recorded")
  }
  for (column in c("estimate", "lower", "upper")) {
    for (value in c(NA_real_, Inf)) {
      failed <- data
      failed[[column]][1] <- value
      run(failed, 1, "must be numeric and finite")
    }
  }
  run(transform(data, lower = upper + 1), 1, "Invalid confidence intervals")
}
cat("Replication validation checks passed.\n")
