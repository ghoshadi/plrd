# Require a complete grid of successful fits before computing replication tables.
validate_replications <- function(data, group, groups, reps, methods) {
  if (length(reps) != 1L || !is.numeric(reps) || !is.finite(reps) ||
      reps < 1 || reps != floor(reps)) {
    stop("The requested number of replications must be a positive integer.", call. = FALSE)
  }
  keys <- c(group, "rep", "method")
  values <- c("estimate", "lower", "upper")
  required <- c(keys, values, "error")
  if (!is.data.frame(data) || nrow(data) == 0L || !all(required %in% names(data))) {
    stop("No replication rows, or missing required columns: ", paste(required, collapse = ", "), call. = FALSE)
  }
  if (any(!data[[group]] %in% groups)) {
    stop("Unknown or missing ", group, " in replication rows.", call. = FALSE)
  }
  if (!is.numeric(data$rep) || any(!is.finite(data$rep)) ||
      any(data$rep < 1 | data$rep > reps | data$rep != floor(data$rep))) {
    stop("Replication IDs must be integers in 1:", reps, ".", call. = FALSE)
  }
  if (any(!data$method %in% methods)) {
    stop("Unknown or missing method in replication rows.", call. = FALSE)
  }
  if (anyDuplicated(data[keys])) {
    stop("Duplicate replication keys (", paste(keys, collapse = ", "),
         "); check for overlapping output blocks.", call. = FALSE)
  }
  observed <- unique(data[c(group, "rep")])
  if (nrow(data) != nrow(observed) * length(methods)) {
    stop("Missing method rows: every observed ", group,
         "/rep must contain one row per method.", call. = FALSE)
  }
  if (nrow(observed) != length(groups) * reps) {
    stop("Incomplete replication results: missing requested ", group, "/rep rows.", call. = FALSE)
  }
  if (any(!is.na(data$error))) {
    stop("Failed fits recorded in 'error'; tables were not computed.", call. = FALSE)
  }
  if (!all(vapply(data[values], function(x) is.numeric(x) && all(is.finite(x)), TRUE))) {
    stop("Failed fits: estimates and confidence limits must be numeric and finite.", call. = FALSE)
  }
  if (any(data$lower > data$upper)) {
    stop("Invalid confidence intervals: lower exceeds upper.", call. = FALSE)
  }
  invisible(NULL)
}
