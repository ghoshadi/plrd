adaptive_cubic_with_gof <- function(gof) {
  probe <- adaptive_cubic_fit
  environment(probe) <- list2env(list(cubic_gof_pvalue = gof),
                                 parent = environment(probe))
  probe
}

test_that("adaptive cubic tuning parameters control the reduction rule", {
  probe <- adaptive_cubic_with_gof(function(...) .03)
  x <- seq_len(1000)/1000
  y <- sin(x)
  expect_equal(probe(y, x)$n, 1000)
  tuned <- probe(y, x, signif.gof = .05, shrink.fraction = .5,
                 sample.size.exponent = .8)
  expect_equal(tuned$history$n, c(1000, 500))
  supported <- probe(y, x, signif.gof = .05, shrink.fraction = .5,
                     sample.size.exponent = .8, min.distinct.x = 501L)
  expect_equal(supported$n, 1000)
  expect_identical(supported$stop.reason, "sample_or_support_floor")

  groups <- c(rep(1:2, 250), rep(3:4, 250))
  grouped <- probe(y, x, clusters = groups, signif.gof = .05,
                   shrink.fraction = .5, sample.size.exponent = .8,
                   min.clusters = 3L)
  expect_equal(grouped$n, 1000)
  expect_identical(grouped$stop.reason, "insufficient_candidate_clusters")
  expect_error(probe(y, x, shrink.fraction = 1), "strictly between 0 and 1")
  expect_error(probe(y, x, min.clusters = 1), "at least 2")

  # Relaxed support settings must still leave residual degrees of freedom.
  small.x <- seq_len(128)/128
  small <- probe(sin(small.x), small.x, signif.gof = .05,
                  shrink.fraction = .5, sample.size.exponent = 0,
                  min.distinct.x = 4L)
  expect_equal(small$n, 8)
  expect_identical(small$stop.reason, "no_candidate_residual_df")
})

test_that("rejected pilots retain the initial sample floor and whole score ties", {
  reject <- adaptive_cubic_with_gof(function(...) 0)
  x <- seq_len(1000)/1000
  fit <- reject(sin(x), x)
  expect_equal(fit$history$n, c(1000, 800, 640, 512))
  expect_equal(fit$n0, 1000)
  expect_gte(fit$n, 1000^0.9)
  expect_lt(fit$candidate.n, 1000^0.9)
  expect_identical(fit$stop.reason, "sample_or_support_floor")

  # The 80% target cuts through a tied score; retain its whole inner neighbor.
  x <- rep(seq_len(8), c(100, 100, 100, 100, 200, 180, 120, 100))
  tied <- reject(sin(seq_along(x)), x)
  expect_identical(tied$indices, which(x <= 6))
  expect_equal(tied$history$n, c(1000, 780))
  expect_equal(tied$unique, 6)
  expect_gte(tied$candidate.n, 1000^0.9)
  expect_equal(tied$candidate.unique, 5)
  expect_identical(tied$stop.reason, "sample_or_support_floor")

  # The supported inner window must not discard the only second cluster.
  x <- rep(seq_len(8), c(rep(100, 7), 300))
  groups <- c(rep("inner", 700), rep(c("outer1", "outer2", "outer3"), 100))
  grouped <- reject(sin(seq_along(x)), x, clusters = groups)
  expect_identical(list(grouped$stop.reason, grouped$indices),
                   list("insufficient_candidate_clusters", seq_along(x)))

  # A joint window cannot remove the side needed for its intercept and slope.
  x <- c(-rep(8:9, each = 100), rep(1:7, length.out = 800))
  singular <- reject(sin(seq_along(x)), x, include.discontinuity.at.cutoff = TRUE)
  expect_identical(singular$stop.reason, "rank_deficient_candidate")
  expect_identical(singular$indices, seq_along(x))
})

test_that("bound calibration tests its actual model and localizes sides independently", {
  designs <- fits <- list()
  pilot <- adaptive_cubic_with_gof(function(y, Z, bins, clusters = NULL) {
    designs[[length(designs) + 1L]] <<- Z
    if (ncol(Z) == 6L || all(Z[, "xc"] > 0)) 1 else 0
  })
  bound <- get.Lipschitz.constant
  env <- new.env(parent = environment(bound))
  env$adaptive_cubic_fit <- function(...) {
    fit <- pilot(...)
    fits[[length(fits) + 1L]] <<- fit
    fit
  }
  environment(bound) <- env
  x <- c(-seq_len(1000), seq_len(1000))/1000
  y <- x^3 + sin(seq_along(x))
  groups <- rep(seq_len(100), length.out = length(x))
  expect_true(is.finite(bound(y, x, 0, diff.curvatures = FALSE, clusters = groups)))
  expect_true(is.finite(bound(y, x, 0, diff.curvatures = TRUE, clusters = groups)))
  expect_equal(vapply(fits, `[[`, 0L, "n"), c(2000, 512, 1000))
  expect_equal(vapply(fits, `[[`, 0L, "n0"), c(2000, 1000, 1000))
  expect_equal(ncol(designs[[1]]), 6)
  common <- cbind(1, x >= 0, x, x * (x >= 0), x^2, x^3)
  expect_equal(qr(cbind(designs[[1]], common))$rank, 6)
  for (Z in designs[-1]) {
    expect_equal(ncol(Z), 4)
    expect_equal(qr(cbind(Z, outer(Z[, "xc"], 0:3, `^`)))$rank, 4)
  }
})

test_that("a noncubic mean can reject the real cubic goodness-of-fit test", {
  x <- seq_len(1000)/1000
  y <- withr::with_seed(733, 10*x^5 + rnorm(length(x), sd = .02))
  fit <- adaptive_cubic_fit(y, x)
  expect_lt(fit$history$gof.pvalue[1], .01)
  expect_lt(fit$n, length(x))
})

test_that("an unavailable goodness-of-fit comparison stops without passing", {
  # Four score locations span a cubic, leaving no estimable bin alternative.
  x <- rep(seq_len(4), each = 5)
  fit <- adaptive_cubic_fit(sin(seq_along(x)), x)
  expect_identical(fit$stop.reason, "gof_unavailable")
  expect_true(is.na(fit$gof.pvalue))
  expect_identical(fit$indices, seq_along(x))
  expect_equal(nrow(fit$history), 1)

  grouped <- adaptive_cubic_fit(sin(seq_len(20)), seq_len(20), rep(1:2, 10))
  expect_identical(grouped$stop.reason, "gof_unavailable")
  expect_true(is.na(grouped$gof.pvalue))
  expect_error(adaptive_cubic_fit(seq_len(9), rep(1:3, each = 3)), "support for a cubic pilot")
  expect_error(adaptive_cubic_fit(seq_len(20), seq_len(20), rep(1, 20)), "at least 2 clusters")
})
