
test_that("plrd basic example runs", {
  library(plrd)
  # Simple example of regression discontinuity design
  set.seed(42)
  n = 1000; threshold = 0
  X = runif(n, -1, 1)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
  out = plrd(Y, X, threshold)
  print(out)
  summary(out)
  plot(out)

  expect_true(TRUE)
})


test_that("plrd retains its numerical regression example", {
  set.seed(42)
  n = 10000; threshold = 1.42
  X = runif(n, -3, 3)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
  out = plrd(Y, X, threshold)
  expect_equal(out$tau.hat, 6.06943262890859, tolerance = 1e-7)
  expect_equal(out$sampling.se, 0.0616838911260023)
})

test_that("plrd works as expected under translation and scaling", {
  set.seed(42)
  n = 1000; threshold = 1.42
  X = runif(n, -3, 3)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)

  out = plrd(Y, X, threshold)
  out.flipped.Y = plrd(-Y, X, threshold)
  # Hold the class fixed under reflection: the PR41 spline selector can change it.
  out.flipped.X = plrd(Y, -X, -threshold, diff.curvatures = out$diff.curvatures)
  out.flipped.both = plrd(-Y, -X, -threshold, diff.curvatures = out$diff.curvatures)
  out.translated.Y = plrd(Y + 42, X, threshold)
  out.translated.X = plrd(Y, X + 42, threshold = threshold + 42)
  out.scaled.Y = plrd(10*Y, X, threshold)
  out.scaled.X = plrd(Y, 10*X, threshold = 10*threshold)

  expect_equal(out$tau.hat, -1 * out.flipped.X$tau.hat, tolerance = 1e-6)
  expect_equal(out$tau.hat, -1 * out.flipped.Y$tau.hat)
  expect_equal(out$tau.hat, out.flipped.both$tau.hat, tolerance = 1e-6)
  expect_equal(out$tau.hat, out.translated.Y$tau.hat, tolerance = 1e-6)
  # Independently reconstructed pilot windows can differ at floating-point
  # precision; compare optimized estimates at the optimizer's numerical scale.
  expect_equal(out$tau.hat, out.translated.X$tau.hat, tolerance = 1e-6)
  expect_equal(out$tau.hat, out.scaled.Y$tau.hat/10, tolerance = 1e-6)
  expect_equal(out$tau.hat, out.scaled.X$tau.hat, tolerance = 1e-6)
  expect_equal(out.scaled.Y$Lipschitz.constant, 10 * out$Lipschitz.constant)
  expect_equal(out.scaled.X$Lipschitz.constant, out$Lipschitz.constant / 10^3)
})

test_that("Treatment effect flips if running variable is reversed", {
  set.seed(42)
  n = 1000; threshold = 0
  X = runif(n, -1, 1)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)

  out = plrd(Y, X, threshold)
  out.flipped = plrd(Y, -X, threshold)

  expect_equal(out$tau.hat, -1 * out.flipped$tau.hat, tolerance =  1e-6)
})

test_that("Treatment effect flips if discrete running variable is reversed", {
  set.seed(42)
  n = 1000; threshold = 0
  X = runif(n, -1, 1)
  # Discretize running var
  X = round(X,2)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)

  expect_warning(out <- plrd(Y, X, threshold), "Mass points detected", fixed = TRUE)
  # Take care of units exactly at threshold, should be not treated when reversed
  X.rev = X
  X.rev[X.rev == threshold] = .Machine$double.eps
  X.rev = -X.rev
  expect_warning(out.flipped <- plrd(Y, X.rev, -threshold), "Mass points detected", fixed = TRUE)
  expect_equal(out$tau.hat, -1 * out.flipped$tau.hat, tolerance = 1e-6)
})


test_that("cubic.regr.window limits calibration while weights use the full sample", {
  set.seed(42)
  n.init = 1000; threshold = 0
  X = runif(n.init, -1, 1)
  W = as.numeric(X >= threshold)
  Y = (1 + 0.1*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n.init, sd = .5)
  out <- plrd(Y, X, threshold, cubic.regr.window = 1, diff.curvatures = FALSE)

  n = 2*n.init
  X.new = c(runif((n-n.init)/2, -10, -1), runif((n-n.init)/2, 1, 10))
  W.new = as.numeric(X.new >= threshold)
  Y.new = (1 + 0.1*W.new)*(1 + X.new^2) + 1 / (1 + exp(X.new)) + rnorm(n-n.init, sd = .5)
  X = c(X, X.new); W = c(W, W.new); Y = c(Y, Y.new)
  out.new <- plrd(Y, X, threshold, cubic.regr.window = 1, diff.curvatures = FALSE)

  expect_equal(out$Lipschitz.constant, out.new$Lipschitz.constant)
  expect_true(any(out.new$gamma[abs(X) > 1] != 0))
  expect_equal(out.new$tau.hat, sum(out.new$gamma * Y))
})

test_that("distant observations preserve optimization resolution near the cutoff", {
  set.seed(103)
  x = runif(1000, -1, 1)
  y = 2 * (x >= 0) + x
  fit = plrd(c(y, 1002), c(x, 1000), 0, cubic.regr.window = 1,
             diff.curvatures = FALSE, Lipschitz.constant = 1, sigma.sq = 1)
  # The distant observation lies on the same piecewise-linear regression.
  # A full-range grid previously estimated 2.42 with an interval excluding 2.
  expect_equal(fit$tau.hat, 2, tolerance = .01)
  expect_lt(fit$ci.lower, 2)
  expect_gt(fit$ci.upper, 2)
  centers = c(fit$gamma.fun.0$xx, fit$gamma.fun.1$xx)
  expect_equal(centers/.005, round(centers/.005), tolerance = 1e-8)
})

test_that("supplied curvature and bounds skip unused selectors and cubic fits", {
  probe = plrd
  probe.env = new.env(parent = environment(probe))
  unused = function(...) stop("Unused automatic calibration was called.")
  for(name in c("rdrobust_d_bw", "pretest_for_diff_curv", "pretest_for_diff_curv_spline",
                "get.Lipschitz.constant")) probe.env[[name]] = unused
  environment(probe) = probe.env
  x = rep(c(-3, -2, -1, 1, 2, 3), each = 40)
  y = x + (x >= 0) + sin(seq_along(x))
  for(variance in list(NULL, 1)) {
    fit = probe(y, x, 0, Lipschitz.constant = 1, sigma.sq = variance, diff.curvatures = FALSE)
    expect_true(is.finite(fit$tau.hat))
    expect_equal(fit$cubic.regr.window, 3)
  }
})


test_that("scaling invariance with discrete running variable and nonzero threshold", {
  set.seed(42)
  n = 1000; threshold = 1.42
  X = runif(n, -3, 3)
  # Discretize running variable
  X = round(X,2)
  W = as.numeric(X >= threshold)
  Y = (1 + 2*W)*(1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = .5)
  expect_warning(out <- plrd(Y, X, threshold), "Mass points detected", fixed = TRUE)
  # Take care of units exactly at threshold, should be not treated when reversed
  X.rev = X
  # Reverse cutoff labels without breaking rdrobust's NN distance ties.
  X.rev[X.rev == threshold] = threshold + 1e-12
  X.rev = -X.rev
  expect_warning(out.flipped <- plrd(Y, X.rev, -threshold,
                                   diff.curvatures = out$diff.curvatures), "Mass points detected", fixed = TRUE)
  expect_equal(out$tau.hat, -1 * out.flipped$tau.hat, tolerance = 1e-7)
})

# Tests adapted from optrdd (https://github.com/swager/optrdd/tree/master/tests/testthat)
set.seed(42)
K <- 20
vv <- 1.27 * 1:K
supp <- 2 * (vv - trunc(vv)) - 1
prob <- rexp(K)
prob <- prob / sum(prob)
n <- 1000
bucket <- as.numeric(1:K %*% rmultinom(n, 1, prob))
X <- supp[bucket]
threshold <- 0
W <- as.numeric(X >= threshold)
Y <- 10 + X + rnorm(n) + W

rdd.free <- plrd(Y, X, threshold, cubic.regr.window = max(abs(X - threshold)), Lipschitz.constant = 1, sigma.sq = 1, diff.curvatures = FALSE)
rdd.diff <- plrd(Y, X, threshold, cubic.regr.window = max(abs(X - threshold)), Lipschitz.constant = 1, sigma.sq = 1, diff.curvatures = TRUE)

test_that("plrd gammas satisfy constraints", {
  # tolerance for the binning error
  half.bin <- diff(range(X)) / 400 / 2
  for (fit in list(rdd.free, rdd.diff)) {
    tol <- sum(abs(fit$gamma)) * half.bin
    expect_equal(sum(fit$gamma), 0)
    expect_equal(sum(fit$gamma * W), 1)
    expect_equal(sum(fit$gamma * X), 0, tolerance = tol)
    expect_equal(sum(fit$gamma * X * W), 0, tolerance = tol)
  }
  tol.sq <- function(fit) sum(abs(fit$gamma)) * half.bin * (2 * max(abs(X)) + half.bin)
  expect_equal(sum(rdd.free$gamma * X^2), 0, tolerance = tol.sq(rdd.free))
  expect_equal(sum(rdd.diff$gamma * X^2 * W), 0, tolerance = tol.sq(rdd.diff))
  expect_equal(sum(rdd.diff$gamma * X^2 * (1 - W)), 0, tolerance = tol.sq(rdd.diff))
})

test_that("different curvatures constraint hurts", {
  expect_true(rdd.diff$tau.plusminus > rdd.free$tau.plusminus)
})

test_that("spline approximation doesn't affect plrd", {
  set.seed(42)
  n <- 1000
  X <- runif(n, -1, 1)
  W <- as.numeric(X >= 0)
  Y <- 10 + X + rnorm(n) + W
  rdd.spline <- plrd(Y, X, 0, Lipschitz.constant = 1, sigma.sq = 1, diff.curvatures = FALSE, num.bucket = 100)
  rdd.raw <- plrd(Y, X, 0, Lipschitz.constant = 1, sigma.sq = 1, diff.curvatures = FALSE, num.bucket = 100,
                  use.spline = FALSE)
  expect_equal(rdd.spline$tau.hat, rdd.raw$tau.hat, tolerance = 2e-5)
  expect_equal(rdd.spline$tau.plusminus, rdd.raw$tau.plusminus, tolerance = 1e-5)
})

rdd <- plrd(Y, X, threshold, cubic.regr.window = max(abs(X - threshold)))
rdd.fixed <- plrd(Y, X, threshold, cubic.regr.window = max(abs(X - threshold)), sigma.sq = 1)
rdd.homosk <- plrd(Y, X, threshold, cubic.regr.window = max(abs(X - threshold)), sigma.sq = 1, use.homoskedastic.variance = TRUE)

test_that("plrd gets variance almost right", {
  expect_equal(rdd$tau.hat, rdd.fixed$tau.hat, tolerance = 0.01)
  expect_equal(rdd$tau.plusminus, rdd.fixed$tau.plusminus, tolerance = 0.01)
  expect_equal(rdd.homosk$tau.hat, rdd.fixed$tau.hat)
  expect_equal(rdd$tau.plusminus, rdd.homosk$tau.plusminus, tolerance = 0.15)
  expect_equal(rdd.homosk$sampling.se, sqrt(sum(rdd.homosk$gamma^2)))
})

test_that("test plusminus function", {
  max.bias <- 1
  se <- 2
  alpha <- 0.95
  pm <- get.plusminus(max.bias, se, alpha)
  err <- pnorm(-(pm + max.bias) / se) + pnorm(-(pm - max.bias) / se)
  expect_equal(alpha + err, 1, tolerance = 1e-6)

  pm2 <- get.plusminus(0, 1, 0.9)
  expect_equal(pm2, qnorm(0.95), tolerance = 1e-5)
})

ludwig.miller <- function(x) {
  ifelse(x < 0,
         3.71 + 2.3 * x + 3.28 * x^2 + 1.45 * x^3 + 0.23 * x^4 + 0.03 * x^5,
         0.26 + 18.49 * x - 54.81 * x^2 + 74.30 * x^3 - 45.02 * x^4 + 9.83 * x^5)
}

test_that("plrd covers the truth on the Ludwig-Miller example", {
  set.seed(42)
  tau.true <- -3.71 + 0.26
  n <- 1000
  X <- 2 * rbeta(n, 2, 4) - 1
  Y <- ludwig.miller(X) + 0.1295 * rnorm(n)
  fit <- plrd(Y, X, 0)
  expect_true(abs(fit$tau.hat - tau.true) < fit$tau.plusminus)
})

test_that("the pre-test picks diff.curvatures = TRUE on the Ludwig-Miller example and FALSE on pure noise", {
  set.seed(42)
  n <- 1000
  X <- 2 * rbeta(n, 2, 4) - 1
  Y <- ludwig.miller(X) + 0.1295 * rnorm(n)
  expect_true(plrd(Y, X, 0)$diff.curvatures)
  set.seed(42)
  X <- runif(n, -1, 1)
  Y <- rnorm(n)
  expect_false(plrd(Y, X, 0)$diff.curvatures)
})

test_that("plrd weights depend on the Lipschitz constant and noise variance only through their ratio", {
  set.seed(42)
  n <- 1000
  threshold <- 0
  X <- runif(n, -1, 1)
  W <- as.numeric(X >= threshold)
  Y <- (1 + 2 * W) * (1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = 0.5)
  fit <- plrd(Y, X, threshold, Lipschitz.constant = 2, sigma.sq = 0.25, num.bucket = 100)
  fit.scaled <- plrd(Y, X, threshold, Lipschitz.constant = 2 * 10, sigma.sq = 0.25 * 10^2, num.bucket = 100)
  expect_equal(fit.scaled$gamma, fit$gamma, tolerance = 1e-5)
  expect_equal(fit.scaled$tau.hat, fit$tau.hat, tolerance = 1e-5)
  expect_equal(fit.scaled$max.bias, 10 * fit$max.bias, tolerance = 1e-5)
  expect_equal(fit.scaled$sampling.se, fit$sampling.se, tolerance = 1e-5)
})

test_that("a user-supplied Lipschitz constant and noise variance follow the units of X and Y", {
  set.seed(42)
  n <- 1000
  threshold <- 0
  X <- runif(n, -1, 1)
  W <- as.numeric(X >= threshold)
  Y <- (1 + 2 * W) * (1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = 0.5)
  fit <- plrd(Y, X, threshold, Lipschitz.constant = 2, sigma.sq = 0.25)
  expect_equal(fit$Lipschitz.constant, 2)
  fit.Y <- plrd(10 * Y, X, threshold, Lipschitz.constant = 2 * 10, sigma.sq = 0.25 * 10^2)
  # The public pilot is checked more tightly in test-mserd-window.R; small
  # numerical changes to its width can be amplified by the weight optimizer.
  expect_equal(fit.Y$gamma, fit$gamma, tolerance = 1e-7)
  expect_equal(fit.Y$tau.hat, 10 * fit$tau.hat, tolerance = 1e-6)
  expect_equal(fit.Y$max.bias, 10 * fit$max.bias, tolerance = 1e-6)
  expect_equal(fit.Y$sampling.se, 10 * fit$sampling.se, tolerance = 1e-6)
  fit.X <- plrd(Y, 10 * X, 10 * threshold, Lipschitz.constant = 2 / 10^3, sigma.sq = 0.25)
  expect_equal(fit.X$gamma, fit$gamma, tolerance = 1e-7)
  expect_equal(fit.X$tau.hat, fit$tau.hat, tolerance = 1e-6)
  expect_equal(fit.X$max.bias, fit$max.bias, tolerance = 1e-6)
  expect_equal(fit.X$sampling.se, fit$sampling.se)
})

test_that("a plrd workflow with a discrete, non-uniform running variable works", {
  set.seed(42)
  n <- 1000
  threshold <- 2
  X <- round(rnorm(n, mean = threshold, sd = 1), 2)
  W <- as.numeric(X >= threshold)
  Y <- 0.5 - 0.25 * X - 0.04 * X^2 + 1.5 * W + rnorm(n, sd = 0.35)
  expect_warning(expect_message(fit <- plrd(Y, X, threshold), "equal to the threshold"),
                 "Mass points detected", fixed = TRUE)
  capture_output(print(fit))
  expect_equal(coef(fit), c(estimate = fit$tau.hat))
  expect_equal(sum(fit$gamma * Y), fit$tau.hat)
  s <- summary(fit)
  expect_equal(s$Estimate, fit$tau.hat)
  expect_equal(c(s$`CI Lower`, s$`CI Upper`), fit$tau.hat + c(-1, 1) * fit$tau.plusminus)
  expect_true(s$`p-value` >= 0 && s$`p-value` <= 1)
  expect_no_error(plot(fit))
})

test_that("plrd rejects invalid inputs", {
  set.seed(42)
  n <- 1000
  X <- runif(n, -1, 1)
  Y <- X + rnorm(n)
  expect_error(plrd(Y[-1], X, 0), "cannot have different lengths")
  expect_error(plrd(Y, X, 2), "within the range of the running variable")
  Y.na <- Y
  Y.na[1] <- NA
  expect_error(plrd(Y.na, X, 0), "remove any NA values")
  X.na <- X
  X.na[1] <- NA
  expect_error(plrd(Y, X.na, 0), "remove any NA values")
})

test_that("unavailable automatic curvature selection asks for an explicit choice", {
  set.seed(42)
  n <- 1000
  X <- rnorm(n, mean = 2, sd = 1)
  W <- as.numeric(X >= 4)
  Y <- 1 - 0.4 * X^2 + 2.0 * W + rnorm(n, sd = 0.9)
  window <- sort(abs(X - 4))[6L]
  expect_error(plrd(Y, X, 4, cubic.regr.window = window), "Curvature selection unavailable")
})

test_that("plrd leaves the random number state unchanged and its seed fixes the sample splits", {
  set.seed(42)
  n <- 1000
  threshold <- 0
  X <- runif(n, -1, 1)
  W <- as.numeric(X >= threshold)
  Y <- (1 + 2 * W) * (1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = 0.5)
  state <- .Random.seed
  fit <- plrd(Y, X, threshold)
  expect_identical(.Random.seed, state)
  expect_identical(plrd(Y, X, threshold)$tau.hat, fit$tau.hat)
  expect_false(identical(plrd(Y, X, threshold, seed = 1)$Lipschitz.constant, fit$Lipschitz.constant))
})

test_that("alpha sets the confidence level", {
  set.seed(42)
  n <- 1000
  threshold <- 0
  X <- runif(n, -1, 1)
  W <- as.numeric(X >= threshold)
  Y <- (1 + 2 * W) * (1 + X^2) + 1 / (1 + exp(X)) + rnorm(n, sd = 0.5)
  fit <- plrd(Y, X, threshold)
  fit.90 <- plrd(Y, X, threshold, alpha = 0.9)
  expect_equal(fit.90$tau.hat, fit$tau.hat)
  expect_equal(fit.90$tau.plusminus, get.plusminus(fit.90$max.bias, fit.90$sampling.se, 0.9))
  expect_true(fit.90$tau.plusminus < fit$tau.plusminus)
})

test_that("plrd's p-value agrees with its confidence interval", {
  set.seed(42)
  n <- 1000
  X <- runif(n, -1, 1)
  Y <- rnorm(n)
  fit <- plrd(Y, X, 0)
  expect_equal(get.plusminus(fit$max.bias, fit$sampling.se, 1 - fit$pval), abs(fit$tau.hat), tolerance = 1e-3)
})
