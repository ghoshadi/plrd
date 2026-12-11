# Shared infrastructure for the cited DGPs; this file defines no simulation design.

stress_check_n <- function(n) {
  if (length(n) != 1L || !is.numeric(n) || !is.finite(n) ||
      n < 1 || n != floor(n) || n > .Machine$integer.max)
    stop("'n' must be a positive integer.")
  invisible(as.integer(n))
}

stress_sample <- function(X, Y, threshold = 0, tau = 0, Z = NULL,
                          oracle = list(), metadata = list(), cluster = NULL) {
  if (!is.numeric(X) || !is.numeric(Y) || length(X) != length(Y) ||
      any(!is.finite(X)) || any(!is.finite(Y)))
    stop("DGP must return equally sized, finite numeric X and Y.")
  if (length(threshold) != 1L || !is.finite(threshold) ||
      length(tau) != 1L || !is.finite(tau))
    stop("DGP threshold and population target must be finite scalars.")
  if (!is.null(Z)) {
    Z <- as.matrix(Z)
    if (nrow(Z) != length(X) || !is.numeric(Z) || any(!is.finite(Z)))
      stop("DGP covariates must be a finite numeric matrix with nrow(Z) = length(X).")
  }
  if (!is.list(oracle) || !is.list(metadata))
    stop("DGP oracle and metadata must be lists.")
  if (!is.null(cluster)) {
    valid_type <- (is.numeric(cluster) && !is.complex(cluster)) ||
      is.character(cluster) || is.factor(cluster)
    if (!valid_type || !is.null(dim(cluster)) || length(cluster) != length(X) ||
        anyNA(cluster) || any(!nzchar(as.character(cluster))) ||
        (is.numeric(cluster) && any(!is.finite(cluster))))
      stop("DGP cluster IDs must be a nonmissing numeric, character, or factor vector aligned with X and Y.")
  }
  list(X = as.numeric(X), Y = as.numeric(Y), Z = Z, cluster = cluster,
       W = as.integer(X >= threshold), threshold = threshold, tau = tau,
       oracle = oracle, metadata = metadata)
}

stress_score <- function(n, score = "beta24") {
  stress_check_n(n)
  switch(score,
         beta24 = 2 * stats::rbeta(n, 2, 4) - 1,
         uniform = stats::runif(n, -1, 1),
         normal = stats::rnorm(n),
         beta22 = 2 * stats::rbeta(n, 2, 2) - 1,
         beta_half = 2 * stats::rbeta(n, .5, .5) - 1,
         stop("Unknown score law: ", score))
}

# 'sd' always denotes standard deviation, including for non-Gaussian errors.
stress_errors <- function(n, error = "normal", sd = 1) {
  stress_check_n(n)
  if (!is.numeric(sd) || !(length(sd) %in% c(1L, n)) ||
      any(!is.finite(sd)) || any(sd < 0))
    stop("'sd' must be a nonnegative scalar or a length-n vector.")
  z <- switch(error,
              normal = stats::rnorm(n),
              gaussian = stats::rnorm(n),
              t3 = stats::rt(n, 3) / sqrt(3),
              t6 = stats::rt(n, 6) / sqrt(1.5),
              laplace = stats::rexp(n) * sample(c(-1, 1), n, TRUE) / sqrt(2),
              stop("Unknown standardized error law: ", error))
  sd * z
}

stress_polynomial <- function(x, coef) {
  y <- numeric(length(x))
  for (a in rev(coef)) y <- a + x * y
  y
}

# Restore both the RNG kind and the caller's seed, even when a fit errors.
stress_with_rng <- function(state, fun) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  assign(".Random.seed", state, envir = .GlobalEnv)
  fun()
}

stress_with_seed <- function(seed, fun) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  fun()
}
