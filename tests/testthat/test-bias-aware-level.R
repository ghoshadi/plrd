test_that("the bias-aware default is independent of the cubic test thresholds", {
  x = rep(c(-(1:8)/8, (1:8)/8), each = 10)
  y = withr::with_seed(731, rnorm(length(x)))
  groups = rep(seq_len(length(x)/2), each = 2)

  probe_tests = function(wald, gof, signif.curvature = .001, clusters = NULL) {
    calls = 0L
    seen = NULL
    probe.env = new.env(parent = environment(pretest_for_diff_curv))
    probe.env$curvature_wald_pvalue = function(...) {
      calls <<- calls + 1L
      if(calls == 1L) wald else gof
    }
    # Preserve the production default argument while observing the call.
    fallback = bias_aware_pretest
    body(fallback) = quote({
      seen <<- list(level = level, num.bucket = num.bucket, clusters = clusters)
      TRUE
    })
    environment(fallback) = environment()
    probe.env$bias_aware_pretest = fallback
    probe = pretest_for_diff_curv
    environment(probe) = probe.env
    result = probe(y, x, signif.curvature, 40, clusters)
    list(result = result, fallback = seen, calls = calls)
  }

  expect_identical(formals(plrd)$signif.curvature, .001)
  for(clusters in list(NULL, groups)) {
    # A p-value below .1 but above .001 must not reject the cubic comparison.
    wald = probe_tests(.05, 1, clusters = clusters)
    expect_false(wald$result$diff.curvatures)
    expect_false(wald$result$separate.cubics)
    expect_null(wald$fallback)
    expect_identical(wald$calls, 2L)

    # The same intermediate p-value must not trigger the GOF fallback either.
    gof = probe_tests(0, .05, clusters = clusters)
    expect_true(gof$result$diff.curvatures)
    expect_null(gof$fallback)

    fallback = probe_tests(0, 0, clusters = clusters)
    expect_true(fallback$result$diff.curvatures)
    expect_identical(fallback$fallback$level, .1)
    expect_identical(fallback$fallback$num.bucket, 40)
    expect_identical(fallback$fallback$clusters, clusters)

    # Customizing the earlier tests must not overwrite the fallback default.
    custom = probe_tests(.015, .01, signif.curvature = .02, clusters = clusters)
    expect_identical(custom$fallback$level, .1)
  }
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
