test_that("IK bandwidth works as expected", {
  set.seed(42)
  n = 1000; threshold = 2.4
  X = runif(n, -7, 12)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)

  for (kernel in c("triangular", "uniform", "epanechnikov")) {
    ik = IK_bandwidth(Y, X, threshold, kernel = kernel)
    expect_equal(ik, IK_bandwidth(-Y, X, threshold, kernel = kernel))
    expect_equal(ik, IK_bandwidth(Y, -X, -threshold, kernel = kernel))
    expect_equal(ik, IK_bandwidth(Y + 42, X, threshold, kernel = kernel))
    expect_equal(ik, IK_bandwidth(10*Y, X, threshold, kernel = kernel))
    ik.scaled.X = IK_bandwidth(Y, 10*X, 10*threshold, kernel = kernel)
    expect_equal(ik.scaled.X$bandwidth, 10 * ik$bandwidth)
    expect_equal(ik.scaled.X$weights, ik$weights)
  }
})
