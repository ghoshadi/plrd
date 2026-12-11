# Independent dense reference for the OLS clustered sandwich.
dense_cluster_vcov <- function(X, r, clusters) {
  bread = solve(crossprod(X))
  block = outer(clusters, clusters, `==`) * tcrossprod(r)
  bread %*% crossprod(X, block %*% X) %*% bread
}

test_that("clustered pilot covariance matches the dense block sandwich", {
  set.seed(731)
  x = runif(160, -1, 1)
  clusters = rep(seq_len(40), each = 4)
  X = cbind(1, x, x^2)
  y = x + rnorm(40)[clusters] + rnorm(length(x))
  fit = stats::lm.fit(X, y)
  expected = dense_cluster_vcov(X, fit$residuals, clusters)
  actual = cluster_vcov(X, fit$residuals, clusters)
  expect_equal(unname(actual), unname(expected), tolerance = 1e-10)
  labels = factor(paste0("g", clusters), levels = paste0("g", 40:1))
  expect_equal(cluster_vcov(X, fit$residuals, labels), actual)
  test = 2:3
  statistic = drop(crossprod(fit$coefficients[test], solve(expected[test, test], fit$coefficients[test])))
  pvalue = curvature_wald_pvalue(fit$coefficients, actual, test, clusters)
  expect_equal(pvalue, stats::pchisq(statistic, 2, lower.tail = FALSE), tolerance = 1e-10)
  D = diag(c(1, 1e-12, 1e-21))
  expect_equal(curvature_wald_pvalue(drop(D %*% fit$coefficients), D %*% actual %*% D,
                                    test, clusters), pvalue, tolerance = 1e-10)
  expect_error(cluster_vcov(X, fit$residuals, rep(1, length(x))), "at least two clusters")
})

test_that("common and separate cubic pilot bounds use clustered coefficient SEs", {
  set.seed(731)
  xc = runif(320, -1, 1)
  w = xc >= 0
  clusters = rep(seq_len(80), each = 4)
  y = xc^3 + rnorm(80)[clusters] + rnorm(length(xc))
  bound = function(fit, groups) {
    X = stats::model.matrix(fit)
    j = match("I(xc^3)", colnames(X))
    se = sqrt(dense_cluster_vcov(X, stats::residuals(fit), groups)[j, j])
    b = stats::coef(fit)[j]
    6 * max(abs(b + stats::qnorm(.025)*se), abs(b - stats::qnorm(.025)*se))
  }
  eps = stats::sd(y)/(100*stats::sd(xc)^3)
  common = stats::lm(y ~ w*xc + I(xc^2) + I(xc^3))
  left = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = !w)
  right = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = w)
  expect_equal(get.Lipschitz.constant(y, xc, 0, FALSE, clusters = clusters),
               max(eps, bound(common, clusters)), tolerance = 1e-9)
  expect_equal(get.Lipschitz.constant(y, xc, 0, TRUE, clusters = clusters),
               max(eps, bound(left, clusters[!w]), bound(right, clusters[w])), tolerance = 1e-9)
  sparse = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = xc %in% xc[1:3])
  expect_error(cubic_coefficient(sparse, clusters[1:3]), "support for a clustered cubic")
})

test_that("clustered curvature validation preserves the merged strata requirements", {
  for(counts in list(rep(10, 8), c(rep(10, 8), 1), c(rep(10, 6), 9, 1, 8, 2))) {
    x = rep(seq_along(counts)/length(counts), counts)
    x = c(-x, x)
    y = withr::with_seed(731, rnorm(length(x)))
    groups = rep(seq_len(length(x)/2), each = 2)
    expect_error(pretest_for_diff_curv(y, x, .001, 400, groups), NA)
  }
  x = c(-seq_len(80)/80, seq_len(80)/80)
  y = withr::with_seed(731, rnorm(length(x)))
  expect_error(pretest_for_diff_curv(y, x, .001, 400, rep(1:80, each = 2)), NA)
  for(counts in list(rep(100, 3), rep(20, 7), rep(2, 8), rep(1, 14))) {
    x = rep(seq_along(counts)/length(counts), counts)
    x = c(-x, x)
    expect_error(pretest_for_diff_curv(rep(0, length(x)), x, .001, 400, seq_along(x)),
                 "at least 8 distinct strata", fixed = TRUE)
  }
  x = rep(c(-(1:8)/8, (0:7)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)
  expect_error(pretest_for_diff_curv(y, x, .001, 400, groups), NA)
  x[x == 0] = -.01
  expect_error(pretest_for_diff_curv(y, x, .001, 400, groups), "at least 8 distinct strata", fixed = TRUE)
})

test_that("unidentified clustered omnibus tests give an actionable error", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  expect_error(pretest_for_diff_curv(y, x, .001, 400, rep(1:4, length.out = length(x))),
               "set diff.curvatures explicitly", fixed = TRUE)
})

test_that("the goodness-of-fit branch passes cluster labels to the bias-aware fallback", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)
  calls = 0L; seen = NULL
  probe.env = new.env(parent = environment(pretest_for_diff_curv))
  probe.env$curvature_wald_pvalue = function(...) {
    calls <<- calls + 1L
    if(calls == 1L) 1 else 0
  }
  fallback = bias_aware_pretest
  body(fallback) = quote({
    seen <<- clusters
    FALSE
  })
  environment(fallback) = environment()
  probe.env$bias_aware_pretest = fallback
  probe = pretest_for_diff_curv
  environment(probe) = probe.env
  expect_identical(probe(y, x, .001, 400, groups)$diff.curvatures, FALSE)
  expect_identical(seen, groups)
})

test_that("the bias-aware fallback uses a signed clustered residual variance", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  groups = rep(seq_len(length(x)/2), each = 2)
  y = withr::with_seed(731, rnorm(length(x)))
  # Expose the calculation from a local copy for an independent dense comparison.
  probe = bias_aware_pretest
  body(probe) = as.call(c(as.list(body(probe)), list(quote(list(a = a, fit = quad.fit, se = se)))))
  got = probe(y, x, .001, 400, groups)
  nz = got$a != 0
  residual = stats::residuals(got$fit)
  block = outer(groups[nz], groups[nz], `==`) * tcrossprod(residual)
  expected = drop(crossprod(got$a[nz], block %*% got$a[nz]))
  expect_equal(got$se^2, expected, tolerance = 1e-10)
})

test_that("clustered PLRD supports fully automatic calibration reproducibly", {
  set.seed(613)
  # The lower observation minimum can retain 100 GOF bins: use enough
  # independent clusters to identify the joint Wald test as well.
  n.clusters = 160L
  groups = rep(seq_len(n.clusters), each = 8)
  x = runif(length(groups), -1, 1)
  y = 1 + (x >= 0) + .2*x + rnorm(n.clusters)[groups] + rnorm(length(x), sd = .3)
  args = list(Y = y, X = x, threshold = 0, clusters = groups, num.bucket = 100)
  rng = .Random.seed
  fit = do.call(plrd, args)
  expect_identical(.Random.seed, rng)
  expect_true(all(is.finite(c(fit$tau.hat, fit$sampling.se, fit$Lipschitz.constant))))
  expect_identical(do.call(plrd, args), fit)
  args$clusters = factor(paste0("g", groups), levels = paste0("g", rev(seq_len(n.clusters))))
  other = do.call(plrd, args)
  expect_equal(other$gamma, fit$gamma)
  expect_equal(other$sampling.se, fit$sampling.se)
  args$clusters = groups
  args$X = 3*x; args$Y = 7*y
  scaled = do.call(plrd, args)
  expect_equal(scaled$gamma, fit$gamma, tolerance = 1e-8)
  expect_equal(scaled$sampling.se, 7*fit$sampling.se, tolerance = 1e-8)
  for(separate in c(FALSE, TRUE)) {
    args$diff.curvatures = separate
    expect_error(do.call(plrd, args), NA)
  }
  # Thirty observations cannot supply eight three-observation bins per side.
  args$max.window = sort(abs(args$X))[30L]; args$diff.curvatures = NULL
  expect_error(do.call(plrd, args), "at least 8 distinct strata", fixed = TRUE)
})


test_that("both curvature comparisons receive a clustered covariance", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)
  original = cluster_vcov
  seen = list()
  probe.env = new.env(parent = environment(pretest_for_diff_curv))
  probe.env$cluster_vcov = function(X, r, clusters, bread) {
    got = original(X, r, clusters, bread)
    expected = dense_cluster_vcov(X, r, clusters)
    expect_equal(unname(got), unname(expected), tolerance = 1e-8)
    seen[[length(seen) + 1L]] <<- clusters
    got
  }
  probe.env$curvature_wald_pvalue = function(...) 1
  probe = pretest_for_diff_curv
  environment(probe) = probe.env
  probe(y, x, .001, 400, groups)
  expect_length(seen, 2)
  expect_identical(seen[[1]], groups)
  expect_identical(seen[[2]], groups)
})


test_that("the optimizer's own automatic bound receives cluster labels", {
  set.seed(731)
  x = runif(160, -1, 1)
  groups = rep(1:40, each = 4)
  y = x + rnorm(40)[groups] + rnorm(length(x))
  got = plrd.optim(y, x, 0, sigma.sq = 1, num.bucket = 40,
                   spline.df = 10, clusters = groups)
  expect_equal(got$Lipschitz.constant, get.Lipschitz.constant(y, x, 0, clusters = groups))
})
