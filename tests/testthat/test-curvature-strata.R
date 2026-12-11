strata.error <- paste0(
  "Automatic validation of the linear CATE assumptions requires being able to create ",
  "at least 8 distinct strata of the running variable on each side of the cutoff, ",
  "with at least 3 datapoints each. To proceed, please set the diff.curvatures argument in ",
  "the plrd call to either TRUE or FALSE rather than NULL."
)

test_that("curvature strata retain at least three observations in every bucket", {
  for (counts in list(rep(3, 8), c(2, 1, rep(3, 7)),
                      c(rep(3, 8), 2), rep(2, 16))) {
    x <- rep(seq_along(counts)/length(counts), counts)
    x <- c(-x, x)
    bins <- curvature_strata(x)
    expect_true(all(table(bins) >= 3))
    expect_gte(length(unique(bins[x < 0])), 8)
    expect_gte(length(unique(bins[x >= 0])), 8)
    expect_length(intersect(unique(bins[x < 0]), unique(bins[x >= 0])), 0)
    y <- withr::with_seed(731, rnorm(length(x)))
    expect_no_error(pretest_for_diff_curv(y, x, .001, 400))
  }

  x <- rep(c(-(1:8)/8, (1:8)/8), each = 3)
  bins <- curvature_strata(x)
  expect_length(unique(bins), 16)
  expect_true(all(table(bins) == 3))

  # Continuous scores exercise the initial quantile partition as well.
  x <- c(-seq_len(80)/80, seq_len(80)/80)
  expect_true(all(table(curvature_strata(x)) >= 3))
  y <- withr::with_seed(731, rnorm(length(x)))
  expect_no_error(pretest_for_diff_curv(y, x, .001, 400))
})

test_that("the final short bucket merges with its adjacent predecessor", {
  counts <- c(rep(3, 8), 2)
  x <- rep(seq_along(counts), counts)
  bins <- curvature_strata(c(-x, x))
  positive <- bins[(length(x) + 1):length(bins)]
  expect_length(unique(positive), 8)
  expect_length(unique(positive[x >= 8]), 1)
  expect_true(all(table(positive) >= 3))
})

test_that("infeasible strata fail before fitting the curvature regressions", {
  for (counts in list(rep(100, 3), rep(20, 7), rep(2, 8), rep(1, 14))) {
    x <- rep(seq_along(counts)/length(counts), counts)
    x <- c(-x, x)
    expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400),
                 strata.error, fixed = TRUE)
  }

  x <- c(rep(-(1:8)/8, each = 10), rep((1:7)/8, each = 10))
  expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400),
               strata.error, fixed = TRUE)
})

test_that("clustered strata require three observed clusters in each bucket", {
  x <- rep(c(-(1:8)/8, (1:8)/8), each = 30)
  # Large buckets and many clusters in the sample cannot replace three IDs
  # within each individual bucket.
  for (per.bucket in 1:2) {
    groups <- rep(seq_len(16 * per.bucket), each = 30/per.bucket)
    expect_error(curvature_strata(x, groups),
                 "at least 3 distinct clusters each", fixed = TRUE)
    expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400, groups),
                 "at least 3 distinct clusters each", fixed = TRUE)
  }

  x <- rep(c(-(1:8)/8, (1:8)/8), each = 3)
  groups <- seq_along(x)
  bins <- curvature_strata(x, groups)
  expect_length(unique(bins), 16)
  expect_true(all(vapply(split(groups, bins), function(z) length(unique(z)), 0L) == 3))
  # A cluster represented on both sides must be counted within each bucket.
  shared <- rep(seq_len(length(x)/2), 2)
  expect_identical(curvature_strata(x, shared), bins)
  y <- withr::with_seed(731, rnorm(length(x)))
  expect_no_error(pretest_for_diff_curv(y, x, .001, 400, groups))
})

test_that("cluster counts are recomputed as distinct unions after adjacent merges", {
  x <- rep((1:10)/10, each = 6)
  groups <- c(rep(c("a", "b"), 6), rep("c", 6),
              unlist(lapply(4:10, function(k) rep(paste0(k, letters[1:3]), 2))))
  x <- c(-x, x)
  groups <- c(paste0("left-", groups), paste0("right-", groups))
  # Unused levels must never count as represented clusters.
  groups <- factor(groups, levels = c(unique(groups), "unused"))
  bins <- curvature_strata(x, groups)
  expect_length(unique(bins), 16)
  for (side in c(FALSE, TRUE)) {
    take <- (x >= 0) == side
    # The first two levels share both cluster IDs: merging just those levels
    # still leaves two clusters, so the third level must join them.
    expect_length(unique(bins[take & abs(x) <= .3]), 1)
    expect_true(all(vapply(split(groups[take], bins[take]),
                           function(z) length(unique(z)), 0L) >= 3))
  }
  expect_true(all(table(bins) >= 3))
  expect_identical(curvature_strata(x, as.character(groups)), bins)
})

test_that("cluster support on one side cannot satisfy the other side", {
  x <- rep(c(-(1:8)/8, (1:8)/8), each = 6)
  groups <- c(rep(seq_len(24), each = 2), rep(25:40, each = 3))
  expect_error(curvature_strata(x, groups),
               "at least 3 distinct clusters each", fixed = TRUE)
})

test_that("cutoff observations belong to the right-side strata", {
  x <- rep(c(-(1:8)/8, (0:7)/8), each = 3)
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

  groups <- rep(seq_len(18), each = 20)
  expect_error(plrd(y, x, 0, clusters = groups, Lipschitz.constant = 1),
               "at least 3 distinct clusters each", fixed = TRUE)
  for (different in c(FALSE, TRUE)) {
    expect_no_error(plrd(y, x, 0, clusters = groups, Lipschitz.constant = 1,
                         sigma.sq = 1, diff.curvatures = different,
                         num.bucket = 40, use.spline = FALSE))
  }
})
