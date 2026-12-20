cluster_example <- function() {
  set.seed(613)
  clusters = rep(seq_len(80), each = 8)
  X = runif(length(clusters), -1, 1)
  Y = 1 + (X >= 0) + .2*X + rnorm(80)[clusters] + rnorm(length(X), sd = .3)
  list(Y = Y, X = X, threshold = 0, clusters = clusters,
       Lipschitz.constant = 1, sigma.sq = 1.09,
       diff.curvatures = FALSE, num.bucket = 100)
}

test_that("the working correlation recovers independent optimizer weights", {
  args = cluster_example()
  args$clusters = NULL
  args$spline.df = 20
  for (separate in c(FALSE, TRUE)) {
    args$diff.curvatures = separate
    iid = do.call(plrd.optim, args)
    grouped = do.call(plrd.optim, c(args, list(clusters = rep(1:80, each = 8), rho = 0)))
    expect_equal(grouped$gamma, iid$gamma, tolerance = 1e-10)
    expect_equal(grouped$max.bias, iid$max.bias, tolerance = 1e-10)
    for (rho in c(.5, .9)) {
      singleton = do.call(plrd.optim, c(args, list(clusters = seq_along(args$Y), rho = rho)))
      expect_equal(singleton$gamma, iid$gamma, tolerance = 1e-10)
      expect_equal(singleton$max.bias, iid$max.bias, tolerance = 1e-10)
    }
  }
})

test_that("cluster optimization improves its working variance plus squared bias", {
  args = cluster_example()
  args$spline.df = 20
  iid.args = args
  iid.args$clusters = NULL
  iid = do.call(plrd.optim, iid.args)
  grouped = do.call(plrd.optim, args)
  objective = function(fit) {
    variance = args$sigma.sq * (.5*sum(fit$gamma^2) +
      .5*sum(rowsum(fit$gamma, args$clusters)^2))
    variance + fit$max.bias^2
  }
  expect_lte(objective(grouped), objective(iid) + 1e-8)
  expect_equal(sum(grouped$gamma), 0, tolerance = 1e-10)
  expect_equal(sum(grouped$gamma * (args$X >= 0)), 1, tolerance = 1e-10)
  half.bin = diff(range(args$X))/args$num.bucket/2
  tol = sum(abs(grouped$gamma))*half.bin
  expect_lt(abs(sum(grouped$gamma*args$X)), tol)
  expect_lt(abs(sum(grouped$gamma*args$X*(args$X >= 0))), tol)
  expect_lt(abs(sum(grouped$gamma*args$X^2)), tol*(2*max(abs(args$X)) + half.bin))
})

test_that("cross-fitting keeps clusters together and leaves RNG unchanged", {
  args = cluster_example()
  args$max.window = max(abs(args$X - args$threshold))
  original.optim = plrd.optim
  seen = list()
  recording.env = new.env(parent = environment(plrd))
  recording.env$plrd.optim = function(..., clusters = NULL, rho = .5) {
    seen[[length(seen) + 1L]] <<- clusters
    original.optim(..., clusters = clusters, rho = rho)
  }
  recording.plrd = plrd
  environment(recording.plrd) = recording.env
  rng = .Random.seed
  fit = do.call(recording.plrd, args)
  expect_identical(.Random.seed, rng)
  expect_length(seen, 2)
  expect_length(intersect(seen[[1]], seen[[2]]), 0)
  expect_equal(sort(c(seen[[1]], seen[[2]])), args$clusters)
  expect_identical(fit$clusters, args$clusters)
  expect_identical(fit$rho, .5)
  expect_identical(do.call(plrd, args)$gamma, fit$gamma)
})

test_that("the clustered SE is the cluster sandwich of each fold's out-of-fold cubic-fit residuals", {
  args = cluster_example()
  fit = do.call(plrd, args)
  inside = abs(args$X - args$threshold) <= fit$window[1]
  y = args$Y[inside]; xc = args$X[inside] - args$threshold; groups = args$clusters[inside]
  scale.Y = diff(range(y))
  folds = withr::with_seed(42, sample(rep(1:2, length.out = length(unique(groups)))))[match(groups, unique(groups))]
  residual = numeric(length(y))
  for (k in 1:2) {
    idx = which(folds == k); out = which(folds != k)
    cubic = half_fit(y[out]/scale.Y, xc[out]/fit$max.window, fit$diff.curvatures, 0, groups[out])$fit
    residual[idx] = y[idx] - scale.Y * stats::predict(cubic, newdata = data.frame(xc = xc[idx]/fit$max.window, w = as.numeric(xc[idx] >= 0)))
  }
  variance = sum(rowsum(fit$gamma[inside] * residual, groups)^2)
  expect_equal(fit$sampling.se^2, variance, tolerance = 1e-10)
  expect_equal(fit$tau.plusminus, get.plusminus(fit$max.bias, fit$sampling.se, fit$alpha))
  expect_equal(fit$ci.lower, fit$tau.hat - fit$tau.plusminus)
  expect_identical(fit$pval <= 1 - fit$alpha, fit$ci.lower > 0 || fit$ci.upper < 0)
  expect_equal(fit$tau.hat, sum(fit$gamma * args$Y))
})

test_that("cluster labels and window filtering preserve alignment", {
  args = cluster_example()
  args$max.window = .65
  windowed = do.call(plrd, args)
  inside = abs(args$X) <= args$max.window
  smaller = args
  for (name in c("Y", "X", "clusters")) smaller[[name]] = smaller[[name]][inside]
  trimmed = do.call(plrd, smaller)
  expect_equal(windowed$gamma[inside], trimmed$gamma)
  expect_true(all(windowed$gamma[!inside] == 0))
  expect_equal(windowed$sampling.se, trimmed$sampling.se)
  args$clusters = factor(paste0("group-", args$clusters), levels = paste0("group-", 80:1))
  relabeled = do.call(plrd, args)
  expect_equal(relabeled$gamma, windowed$gamma)
  expect_equal(relabeled$sampling.se, windowed$sampling.se)
})

test_that("clustered fits preserve the existing scale conventions", {
  args = cluster_example()
  fit = do.call(plrd, args)
  scaled = args
  scaled$Y = 7*args$Y
  scaled$X = 3*args$X
  scaled$Lipschitz.constant = 7/27*args$Lipschitz.constant
  scaled$sigma.sq = 49*args$sigma.sq
  other = do.call(plrd, scaled)
  # Bandwidth/API tests use tighter tolerances; these comparisons also include
  # the optimizer's response to roundoff in independently selected windows.
  expect_equal(other$gamma, fit$gamma, tolerance = 1e-7)
  expect_equal(other$tau.hat, 7*fit$tau.hat, tolerance = 1e-6)
  expect_equal(other$sampling.se, 7*fit$sampling.se, tolerance = 1e-6)
  expect_equal(other$max.bias, 7*fit$max.bias, tolerance = 1e-6)
})

test_that("cluster validation rejects unsupported inputs", {
  args = cluster_example()
  args$max.window = max(abs(args$X - args$threshold))
  for (rho in list(-.1, 1, Inf, NA_real_, numeric(), c(.2, .5), "0.5")) {
    bad = args; bad$rho = rho
    expect_error(do.call(plrd, bad), "rho")
  }
  for (clusters in list(args$clusters[-1], replace(args$clusters, 1, NA), matrix(args$clusters))) {
    bad = args; bad$clusters = clusters
    expect_error(do.call(plrd, bad), "clusters")
  }
  bad = args; bad$use.homoskedastic.variance = TRUE
  expect_error(do.call(plrd, bad), "use.homoskedastic.variance")
  bad = args; bad$clusters[] = 1
  expect_error(do.call(plrd, bad), "At least two clusters")
  bad = args; bad$clusters = as.integer(args$X >= 0)
  expect_error(do.call(plrd, bad), "Each fold needs")
})


test_that("rho defaults to one half and can be changed without affecting iid calls", {
  args = cluster_example()
  default = do.call(plrd, args)
  changed = args; changed$rho = .8
  other = do.call(plrd, changed)
  expect_identical(other$rho, .8)
  expect_false(isTRUE(all.equal(other$gamma, default$gamma, tolerance = 1e-8)))
  changed$rho = .5
  expect_identical(do.call(plrd, changed), default)
  args$clusters = NULL; changed$clusters = NULL; changed$rho = .8
  expect_identical(do.call(plrd, args), do.call(plrd, changed))
})
