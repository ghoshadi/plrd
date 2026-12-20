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
  expect_error(cluster_vcov(X, fit$residuals, rep(1, length(x))), "at least two clusters")
})

test_that("common and separate cubic bounds use the appropriate coefficient SEs", {
  set.seed(731)
  xc = runif(320, -1, 1)
  w = xc >= 0
  clusters = rep(seq_len(80), each = 4)
  y = ifelse(w, 3, -4)*xc^3 + rnorm(80)[clusters] + rnorm(length(xc))
  bound = function(fit, groups) {
    X = stats::model.matrix(fit)
    j = match("I(xc^3)", colnames(X))
    se = if(is.null(groups)) summary(fit)$coefficients[j, 2] else
      sqrt(dense_cluster_vcov(X, stats::residuals(fit), groups)[j, j])
    b = stats::coef(fit)[j]
    6 * max(abs(b + stats::qnorm(.025)*se), abs(b - stats::qnorm(.025)*se))
  }
  eps = stats::sd(y)/(100*stats::sd(xc)^3)
  common = stats::lm(y ~ w*xc + I(xc^2) + I(xc^3))
  left = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = !w)
  right = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = w)
  for(groups in list(NULL, clusters)) {
    expect_equal(get.Lipschitz.constant(y, xc, 0, FALSE, clusters = groups),
                 max(eps, bound(common, groups)), tolerance = 1e-9)
    expect_equal(get.Lipschitz.constant(y, xc, 0, TRUE, clusters = groups),
                 max(eps, bound(left, groups[!w]), bound(right, groups[w])), tolerance = 1e-9)
  }
  sparse = stats::lm(y ~ xc + I(xc^2) + I(xc^3), subset = xc %in% xc[1:3])
  expect_error(cubic_coefficient(sparse, clusters[1:3]), "support for a clustered cubic")
})

test_that("a curvature test with one cluster gives an actionable error", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  expect_error(cubic_pretest(y, x, .01, rep(1, length(x))),
               "diff.curvatures explicitly", fixed = TRUE)
})

test_that("clustered PLRD supports fully automatic calibration reproducibly", {
  set.seed(613)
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
  expect_equal(scaled$sampling.se, 7*fit$sampling.se, tolerance = 1e-7)
  for(separate in c(FALSE, TRUE)) {
    args$diff.curvatures = separate
    expect_error(do.call(plrd, args), NA)
  }
  # Six observations leave too few distinct X values in each fold.
  args$max.window = sort(abs(args$X))[6L]; args$diff.curvatures = NULL
  expect_error(do.call(plrd, args), "Each fold needs three distinct X values on each side", fixed = TRUE)
})


test_that("the curvature F-test receives a clustered covariance", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)
  original = cluster_vcov
  seen = list()
  probe.env = new.env(parent = environment(cubic_pretest))
  probe.env$cluster_vcov = function(X, r, clusters, bread) {
    got = original(X, r, clusters, bread)
    expected = dense_cluster_vcov(X, r, clusters)
    expect_equal(unname(got), unname(expected), tolerance = 1e-8)
    seen[[length(seen) + 1L]] <<- clusters
    got
  }
  probe = cubic_pretest
  environment(probe) = probe.env
  probe(y, x, .01, groups)
  expect_length(seen, 1)
  expect_identical(seen[[1]], groups)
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
