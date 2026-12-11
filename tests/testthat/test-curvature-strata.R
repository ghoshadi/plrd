strata.error <- paste0(
  "Automatic validation of the linear CATE assumptions requires being able to create ",
  "at least 8 distinct strata of the running variable on each side of the cutoff, ",
  "with 10 datapoints each. To proceed, please  set the diff.curvatures argument in ",
  "the plrd call to either TRUE or FALSE rather than NULL."
)

test_that("curvature selection retains adequate bins and merges adjacent short bins", {
  for (counts in list(rep(10, 8), c(rep(10, 8), 1),
                      c(rep(10, 6), 9, 1, 8, 2))) {
    x <- rep(seq_along(counts)/length(counts), counts)
    x <- c(-x, x)
    y <- withr::with_seed(731, rnorm(length(x)))
    expect_no_error(pretest_for_diff_curv(y, x, .001, 400))
  }

  # The current 16 quantile bins of five observations merge into eight of ten.
  x <- c(-seq_len(80)/80, seq_len(80)/80)
  y <- withr::with_seed(731, rnorm(length(x)))
  expect_no_error(pretest_for_diff_curv(y, x, .001, 400))
})

test_that("infeasible strata fail before fitting the curvature regressions", {
  for (counts in list(rep(100, 3), rep(20, 7), rep(9, 8), rep(6, 14))) {
    x <- rep(seq_along(counts)/length(counts), counts)
    x <- c(-x, x)
    expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400),
                 strata.error, fixed = TRUE)
  }

  x <- c(rep(-(1:8)/8, each = 10), rep((1:7)/8, each = 10))
  expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400),
               strata.error, fixed = TRUE)
})

test_that("cutoff observations belong to the right-side strata", {
  x <- rep(c(-(1:8)/8, (0:7)/8), each = 10)
  y <- withr::with_seed(731, rnorm(length(x)))
  expect_no_error(pretest_for_diff_curv(y, x, .001, 400))
  x[x == 0] <- -.01
  expect_error(pretest_for_diff_curv(y, x, .001, 400), strata.error, fixed = TRUE)
})

test_that("the strata requirement respects max.window and explicit curvature choices", {
  x <- rep(c(-(1:9)/9, (1:9)/9), each = 20)
  y <- withr::with_seed(731, x + rnorm(length(x)))
  expect_error(plrd(y, x, 0, max.window = 7/9, Lipschitz.constant = 1),
               strata.error, fixed = TRUE)
  for (different in c(FALSE, TRUE)) {
    expect_no_error(plrd(y, x, 0, max.window = 7/9, Lipschitz.constant = 1,
                         sigma.sq = 1, diff.curvatures = different,
                         num.bucket = 40, use.spline = FALSE))
  }
})
