# Raw-row formula fits provide an independent reference for CV and inference.
curvature_reference <- function(y, x, groups = NULL, seed = 42) {
  id = if(is.null(groups)) seq_along(y) else match(groups, unique(groups))
  folds = withr::with_seed(seed, sample(rep(1:5, length.out = max(id))))[id]
  data = data.frame(y = y, x = x, w = as.numeric(x >= 0))
  errors = vapply(4:7, function(df) {
    sum(vapply(1:5, function(fold) {
      model = stats::lm(y ~ splines::ns(x, df = df) + w + I(w*x) + I(w*x^2),
                        data = data[folds != fold, ])
      sum((y[folds == fold] - stats::predict(model, data[folds == fold, ]))^2)
    }, 0))/length(y)
  }, 0)
  df = (4:7)[which.min(errors)]
  model = stats::lm(y ~ splines::ns(x, df = df) + w + I(w*x) + I(w*x^2), data = data)
  X = stats::model.matrix(model)
  r = stats::residuals(model)
  bread = solve(crossprod(X))
  if(is.null(groups)) {
    V = bread %*% crossprod(X * (r/(1 - stats::hatvalues(model)))) %*% bread
    df2 = stats::df.residual(model)
  } else {
    block = outer(groups, groups, `==`) * tcrossprod(r)
    V = bread %*% crossprod(X, block %*% X) %*% bread
    df2 = max(id) - 1L
  }
  j = ncol(X)
  F = unname(stats::coef(model)[j]^2/V[j, j])
  list(df = df, errors = errors, p.value = stats::pf(F, 1, df2, lower.tail = FALSE))
}

test_that("curvature selection predicts the full model and uses HC3 F inference", {
  data = withr::with_seed(731, {
    x = stats::runif(240, -1, 1)
    y = sin(4*x) + (x >= 0)*(1 + x + 2*x^2) + stats::rnorm(length(x), sd = .2 + abs(x))
    list(x = x, y = y)
  })
  set.seed(901)
  rng = .Random.seed
  actual = pretest_for_diff_curv(data$y, data$x, .01, 400)
  expect_identical(.Random.seed, rng)
  expected = curvature_reference(data$y, data$x)
  expect_equal(unname(actual$cv.error), expected$errors, tolerance = 1e-9)
  expect_equal(actual$spline.df, expected$df)
  expect_equal(actual$p.value, expected$p.value, tolerance = 1e-9)
  expect_identical(actual$diff.curvatures, actual$p.value <= .01)
  expect_identical(actual$separate.cubics, actual$diff.curvatures)
  expect_identical(formals(plrd)$signif.curvature, .01)
  scaled = pretest_for_diff_curv(7*data$y + 4, data$x*1e-6, .01, 400)
  expect_equal(scaled$p.value, actual$p.value, tolerance = 1e-9)
  expect_equal(scaled$spline.df, actual$spline.df)
})

test_that("clustered curvature CV holds out groups and uses their sandwich", {
  groups = rep(seq_len(20), each = 8)
  data = withr::with_seed(732, {
    x = stats::runif(length(groups), -1, 1)
    y = x^3 + (x >= 0)*(1 + x^2) + stats::rnorm(20)[groups] + stats::rnorm(length(x))
    list(x = x, y = y)
  })
  expected = curvature_reference(data$y, data$x, groups)
  actual = pretest_for_diff_curv(data$y, data$x, .01, 400, clusters = groups)
  expect_equal(unname(actual$cv.error), expected$errors, tolerance = 1e-9)
  expect_equal(actual$spline.df, expected$df)
  expect_equal(actual$p.value, expected$p.value, tolerance = 1e-9)
  expect_equal(actual$df2, 19L)
  labels = factor(paste0("group", groups), levels = paste0("group", 21:1))
  expect_equal(pretest_for_diff_curv(data$y, data$x, .01, 400, clusters = labels), actual)
})

test_that("unsupported automatic curvature fits ask for an explicit choice", {
  x = rep(c(-1, 1), each = 20)
  expect_error(pretest_for_diff_curv(seq_along(x), x, .01, 400), "set diff.curvatures explicitly")
  expect_error(pretest_for_diff_curv(seq_along(x), x, .01, 400, clusters = rep(1:4, each = 10)),
               "at least five independent observations or clusters")
})
