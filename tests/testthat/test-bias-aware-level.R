test_that("curvature selection uses a one-coefficient robust F-test", {
  set.seed(731)
  x = runif(400, -1, 1)
  w = as.numeric(x >= 0)
  y = .5*w + .4*w*x + .2*x^3 + .6*w*x^2 + rnorm(length(x))
  model = stats::lm(y ~ x + I(x^2) + I(x^3) + w + w:x + w:I(x^2))
  Z = stats::model.matrix(model)
  j = match("I(x^2):w", colnames(Z))
  if(is.na(j)) j = match("w:I(x^2)", colnames(Z))
  bread = solve(crossprod(Z))
  r = stats::residuals(model)
  groups = rep(1:100, each = 4)
  expect_identical(formals(plrd)$signif.curvature, .01)
  for(clusters in list(NULL, groups)) {
    scores = if(is.null(clusters)) Z*(r/(1-stats::hatvalues(model))) else rowsum(Z*r, clusters)
    V = bread %*% crossprod(scores) %*% bread
    df = if(is.null(clusters)) stats::df.residual(model) else length(unique(clusters))-1
    p = stats::pf(stats::coef(model)[j]^2/V[j, j], 1, df, lower.tail = FALSE)
    expect_false(pretest_for_diff_curv(y, x, p/2, 40, clusters)$diff.curvatures)
    expect_true(pretest_for_diff_curv(y, x, (1+p)/2, 40, clusters)$diff.curvatures)
  }
  x = rep(c(-.9, -.6, -.3, .1, .3, .5, .7), c(1, 5, 5, 5, 5, 5, 5))
  expect_error(pretest_for_diff_curv(rnorm(length(x)), x, .01, 40), "Unit leverage")
})

test_that("the bias-aware default uses a ninety-percent critical interval", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)
  for(clusters in list(NULL, groups)) {
    seen = numeric()
    original = get.plusminus
    probe.env = new.env(parent = environment(bias_aware_pretest))
    probe.env$get.plusminus = function(max.bias, sampling.se, alpha) {
      seen <<- c(seen, alpha)
      original(max.bias, sampling.se, alpha)
    }
    probe = bias_aware_pretest
    environment(probe) = probe.env
    expect_type(probe(y, x, num.bucket = 40, clusters = clusters), "logical")
    expect_identical(seen, .9)

    seen = numeric()
    expect_type(probe(y, x, level = .001, num.bucket = 40, clusters = clusters), "logical")
    expect_identical(seen, .999)
  }
})
