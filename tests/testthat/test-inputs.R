test_that("cutoff observations retain their running variables and stay inside small windows", {
  set.seed(18)
  X <- c(runif(900, -1, 1), rep(0, 100))
  Y <- 2 * (X >= 0) + X + rnorm(length(X))
  fit <- function(x, window, bound) {
    plrd(Y, x, 0, max.window = window,
         Lipschitz.constant = bound, sigma.sq = 1,
         diff.curvatures = FALSE, num.bucket = 100)
  }

  expect_message(original <- fit(X, 1, 1), "equal to the threshold")
  expect_message(scaled <- fit(X * 1e-7, 1e-7, 1e21), "equal to the threshold")
  expect_identical(original$X, X)
  expect_identical(scaled$X, X * 1e-7)
  expect_true(all(scaled$W[X == 0] == 1L))
  expect_true(all(scaled$gamma[X == 0] != 0))
  expect_equal(scaled$gamma, original$gamma, tolerance = 1e-7)
  expect_equal(scaled$tau.hat, original$tau.hat, tolerance = 1e-7)
  expect_equal(scaled$tau.plusminus, original$tau.plusminus, tolerance = 1e-7)
})

test_that("supplied sharp treatment indicators give the same fit after windowing", {
  set.seed(17)
  X <- runif(1000, -1, 1)
  Y <- (X >= 0) + X + rnorm(length(X))
  args <- list(Y = Y, X = X, threshold = 0, max.window = .8,
               Lipschitz.constant = 1, sigma.sq = 1,
               diff.curvatures = FALSE, num.bucket = 100)
  automatic <- do.call(plrd, args)
  supplied <- do.call(plrd, c(args, list(W = as.integer(X >= 0))))
  logical <- do.call(plrd, c(args, list(W = X >= 0)))
  expect_identical(supplied, automatic)
  expect_identical(logical, automatic)
})

test_that("invalid treatment indicators are rejected on the original sample", {
  X <- seq(-1, 1, length.out = 20)
  Y <- X + as.integer(X >= 0)
  W <- as.integer(X >= 0)
  expect_error(plrd(Y, X, 0, W = W[-1]), "same length")
  expect_error(plrd(Y, X, 0, W = replace(W, 1, NA)), "only 0 and 1")
  expect_error(plrd(Y, X, 0, W = replace(W, 1, 2)), "only 0 and 1")
  expect_error(plrd(Y, X, 0, W = as.character(W)), "only 0 and 1")
  expect_error(plrd(Y, X, 0, W = 1 - W), "Only sharp RDD")
  # The mismatch is outside the fitting window and must still be detected.
  expect_error(plrd(Y, X, 0, W = replace(W, 1, 1), max.window = .5),
               "Only sharp RDD")
})
