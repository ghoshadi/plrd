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
