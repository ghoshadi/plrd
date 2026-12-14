test_that("cutoff observations retain their running variables and stay inside small windows", {
  set.seed(18)
  X <- c(runif(900, -1, 1), rep(0, 100))
  Y <- 2 * (X >= 0) + X + rnorm(length(X))
  fit <- function(x, window, bound) {
    plrd(Y, x, 0, cubic.regr.window = window,
         Lipschitz.constant = bound, sigma.sq = 1,
         diff.curvatures = FALSE, num.bucket = 100)
  }

  expect_message(original <- fit(X, 1, 1), "equal to the threshold")
  expect_message(scaled <- fit(X * 1e-7, 1e-7, 1e21), "equal to the threshold")
  expect_identical(original$X, X)
  expect_identical(scaled$X, X * 1e-7)
  expect_true(all(scaled$gamma[X == 0] != 0))
  expect_equal(scaled$gamma, original$gamma, tolerance = 1e-7)
  expect_equal(scaled$tau.hat, original$tau.hat, tolerance = 1e-7)
  expect_equal(scaled$tau.plusminus, original$tau.plusminus, tolerance = 1e-7)
})
