# Check table keys before scoring. Whole missing reps/groups are allowed while a run is in progress,
# but every observed group/rep must contain one row per method, including rows for failed fits.
# Return TRUE only when the complete requested grid is present.
validate_replications <- function(data, group, groups, reps, methods) {
  if (length(reps) != 1L || !is.numeric(reps) || !is.finite(reps) ||
      reps < 1 || reps != floor(reps)) {
    stop("The requested number of replications must be a positive integer.", call. = FALSE)
  }
  keys <- c(group, "rep", "method")
  if (!is.data.frame(data) || nrow(data) == 0L || !all(keys %in% names(data))) {
    stop("No replication rows, or missing required key columns: ", paste(keys, collapse = ", "), call. = FALSE)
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
         "/rep must contain one row per method, including failed fits.", call. = FALSE)
  }
  nrow(observed) == length(groups) * reps
}
