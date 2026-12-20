test_that("effective windows use final observation mass and keep tied distances together", {
  # Unequal occupancies and signs: abs(sum(gamma)) would lose the mass at -2.
  x <- list(threshold = 0,
            X = c(-1, -2, -2, -3, 1, 2, 2, 3, -10, 10),
            gamma = c(-1, -4, 3, -2, 1, 4, -3, 2, 0, 0))
  expect_equal(find_weight_window(x, .5), list(l_below = 1, l_above = 1))
  expect_equal(find_weight_window(x, .8), list(l_below = 2, l_above = 2))
  expect_equal(find_weight_window(x, 1), list(l_below = 3, l_above = 3))
  expect_equal(find_weight_window(x, .01), list(l_below = 1, l_above = 1))

  # The result does not depend on the order of observations or bin summaries.
  x$gamma.fun.0 <- x$gamma.fun.1 <- data.frame(xx = 100, gamma = 1)
  order <- c(10, 2, 5, 8, 4, 1, 9, 6, 3, 7)
  x$X <- x$X[order]
  x$gamma <- x$gamma[order]
  expect_equal(find_weight_window(x, .8), list(l_below = 2, l_above = 2))
})

test_that("cutoff observations belong to the treated window and can give zero radius", {
  x <- list(threshold = 2, X = c(1, 0, 2, 2, 3),
            gamma = c(-.5, -.5, .4, .4, .2))
  expect_equal(find_weight_window(x, .8), list(l_below = 1, l_above = 0))
  expect_equal(find_weight_window(x, 1), list(l_below = 2, l_above = 1))
})

test_that("effective windows reject missing and nonscalar percentages", {
  x <- list(threshold = 0, X = c(-1, 1), gamma = c(-1, 1))
  for (share in list(NA_real_, NaN, Inf, numeric(), c(.5, .9))) {
    expect_error(find_weight_window(x, share), "must be in")
  }
})

test_that("weights-only plots do not require an outcome spline", {
  set.seed(12)
  X <- rep(c(-6:-1, 1:6)/2, each = 50)
  Y <- 2 * (X >= 0) + rnorm(length(X))
  fit <- plrd(Y, X, 0, max.window = 3, Lipschitz.constant = 1, sigma.sq = 1,
              diff.curvatures = TRUE)
  expect_error(suppressWarnings(plot(fit, spline.df = 10)), "spline.df")
  expect_no_error(coordinates <- plot(fit, type = "weights", spline.df = 1,
                                      annotate.tau = TRUE))
  expect_equal(coordinates$main, list(x_coordinates = numeric(), y_coordinates = numeric()))
  expect_equal(coordinates$gamma$x_coordinates,
               c(fit$gamma.fun.0[[1]], fit$gamma.fun.1[[1]]))
  expect_error(plot(fit, type = "bad", spline.df = 1), "select plot type")
})

test_that("outcome plots support a zero-radius treated window", {
  set.seed(18)
  X <- c(runif(900, -1, 1), rep(0, 100))
  Y <- 2 * (X >= 0) + X + rnorm(length(X))
  expect_message(fit <- plrd(Y, X, 0, max.window = 1, Lipschitz.constant = 1, sigma.sq = 1,
                             diff.curvatures = FALSE), "equal to the threshold")
  expect_no_error(coordinates <- plot(fit, percentage.cumulative.weights = .001))
  expect_equal(coordinates$gamma$weight_window[2], 0)
  expect_true(all(is.finite(coordinates$main$y_coordinates)))
})
