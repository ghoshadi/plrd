# ploptrdd: alternative (d) of the ablation, PLRD without Assumption 1. Bias-aware inference over
# regression functions mu_0, mu_1 with M-Lipschitz first derivatives and mu_1 - mu_0 linear (Assumption 2)
ploptrdd <- function(Y, X, cutoff = 0,
                     max.window = NULL,
                     max.second.derivative = NULL,
                     alpha = 0.95,
                     num.bucket = 400,
                     use.spline = TRUE,
                     spline.df = 40,
                     verbose = TRUE) {
  if (is.null(max.window)) max.window <- max(abs(X - cutoff))
  keep <- which(abs(X - cutoff) <= max.window)
  X <- matrix(X[keep], ncol = 1)
  Y <- Y[keep]
  n <- length(Y)
  W <- as.numeric(X > cutoff)

  # two folds; each fold uses the noise variance and the bound M estimated on the other fold
  folds <- sample(rep(1:2, length.out = n))
  fold2.idx <- which(folds == 1)
  fold1.idx <- which(folds != 1)
  sigma.sq.fold1 <- summary(lm(Y[fold2.idx] ~ X[fold2.idx] * W[fold2.idx]))$sigma^2
  sigma.sq.fold2 <- summary(lm(Y[fold1.idx] ~ X[fold1.idx] * W[fold1.idx]))$sigma^2
  if (is.null(max.second.derivative)) {
    M.fold2 <- get.max.deriv(Y[fold1.idx], X[fold1.idx], cutoff, d = 2)
    M.fold1 <- get.max.deriv(Y[fold2.idx], X[fold2.idx], cutoff, d = 2)
    if (verbose) print(c(M.fold1, M.fold2))
  } else {
    M.fold1 <- M.fold2 <- max.second.derivative
  }

  out.fold1 <- ploptrdd.optim(Y[fold1.idx], X[fold1.idx], cutoff, M.fold1, sigma.sq.fold1,
                              num.bucket, use.spline, spline.df, verbose)
  out.fold2 <- ploptrdd.optim(Y[fold2.idx], X[fold2.idx], cutoff, M.fold2, sigma.sq.fold2,
                              num.bucket, use.spline, spline.df, verbose)

  # average of the two folds and the bias-aware interval
  tau.hat <- (out.fold1$tau.hat + out.fold2$tau.hat)/2
  max.bias <- (out.fold1$max.bias + out.fold2$max.bias)/2
  gamma <- rep(0, n)
  gamma[fold2.idx] <- out.fold2$gamma/2
  gamma[fold1.idx] <- out.fold1$gamma/2
  se.hat.tau <- sqrt(sum(gamma[fold1.idx]^2 * sigma.sq.fold1) + sum(gamma[fold2.idx]^2 * sigma.sq.fold2))
  tau.plusminus <- get.plusminus(max.bias, se.hat.tau, alpha)

  list(tau.hat = tau.hat,
       tau.plusminus = tau.plusminus,
       alpha = alpha,
       max.bias = max.bias,
       sampling.se = se.hat.tau,
       gamma = gamma,
       Lipschitz.constant = (M.fold1 + M.fold2)/2)
}

# weights of one fold, from a quadratic program over a grid of X values;
# mu_w(x) = intercept_w + slope_w (x - c) + f(x), with f shared by both sides, f(c) = f'(c) = 0 and |f''| <= M
ploptrdd.optim <- function(Y, X, cutoff, max.second.derivative, sigma.sq, num.bucket, use.spline, spline.df,
                           verbose) {
  W <- as.numeric(X > cutoff)
  X <- matrix(X, ncol = 1)

  # grid of bin centers with spacing bin.width, and the two grid points around the cutoff
  bin.width <- (max(X[, 1]) - min(X[, 1]))/num.bucket
  breaks <- seq(min(X[, 1]) - bin.width/2, max(X[, 1]) + bin.width, by = bin.width)
  xx.grid <- breaks[-1] - bin.width/2
  num.bucket <- length(xx.grid)
  xx.grid <- matrix(xx.grid, ncol = 1)
  xx.centered <- matrix(xx.grid - cutoff, ncol = 1)
  zeroed.idx <- max(which(xx.centered < 0)) + c(0, 1)

  # bin of each observation, and the bins with observations on each side of the cutoff
  idx.to.bucket <- as.numeric(cut(X[, 1], breaks = breaks))
  fact <- factor(idx.to.bucket, levels = as.character(1:num.bucket))
  bucket.map <- Matrix::sparse.model.matrix(~fact + 0, transpose = TRUE)
  X.counts <- as.numeric(bucket.map %*% rep(1, length(W)))
  W.counts <- as.numeric(bucket.map %*% W)
  realized.idx.0 <- which(X.counts > W.counts)
  realized.idx.1 <- which(W.counts > 0)
  num.realized.0 <- length(realized.idx.0)
  num.realized.1 <- length(realized.idx.1)

  # f on the grid is basis.mat %*% coefficients
  if (use.spline) {
    basis.mat.raw <- splines::bs(xx.grid, degree = 3, df = spline.df, intercept = TRUE)
    class(basis.mat.raw) <- "matrix"
    basis.mat <- Matrix::Matrix(basis.mat.raw)
  } else {
    basis.mat <- diag(num.bucket)
  }
  num.df <- ncol(basis.mat)

  # f at the realized bins, f at the two grid points around the cutoff, and second differences of f
  selector.0 <- Matrix::Diagonal(num.bucket, 1)[realized.idx.0, ] %*% basis.mat
  selector.1 <- Matrix::Diagonal(num.bucket, 1)[realized.idx.1, ] %*% basis.mat
  centering.matrix <- Matrix::sparseMatrix(dims = c(length(zeroed.idx), num.bucket),
                                           i = 1:length(zeroed.idx), j = zeroed.idx,
                                           x = rep(1, length(zeroed.idx))) %*% basis.mat
  D2 <- Matrix::bandSparse(n = num.bucket - 2, m = num.bucket, k = c(0, 1, 2),
                           diag = list(rep(1, num.bucket), rep(-2, num.bucket))[c(1, 2, 1)]) %*% basis.mat

  # quadratic program in the G.i's of the realized bins, the multipliers lambda.1, ..., lambda.5 and the
  # coefficients of f: lambda.1 for the bound on f'', lambda.2 and lambda.3 for the intercepts above and
  # below the cutoff, lambda.4 and lambda.5 for the slopes through x and (2W - 1) x
  num.lambda <- 5
  num.params <- num.realized.0 + num.realized.1 + num.lambda + num.df
  Dmat.diagonal <- c((X.counts[realized.idx.0] - W.counts[realized.idx.0])/2/sigma.sq,
                     (W.counts[realized.idx.1])/2/sigma.sq,
                     1/2,
                     rep(0, num.lambda - 1 + num.df))
  dvec <- c(rep(0, num.realized.0 + num.realized.1 + 1), 1, -1, rep(0, num.lambda - 3 + num.df))
  Amat <- rbind(
    # G.i's of the bins below the cutoff
    cbind(Matrix::Diagonal(num.realized.0, -1),
          Matrix::Matrix(0, num.realized.0, num.realized.1),
          0, 0, 1,
          xx.centered[realized.idx.0, ],
          -xx.centered[realized.idx.0, ],
          selector.0),
    # G.i's of the bins above the cutoff
    cbind(Matrix::Matrix(0, num.realized.1, num.realized.0),
          Matrix::Diagonal(num.realized.1, -1),
          0, 1, 0,
          xx.centered[realized.idx.1, ],
          xx.centered[realized.idx.1, ],
          selector.1),
    # f(c) = f'(c) = 0: f is zero at the two grid points around the cutoff
    cbind(Matrix::Matrix(0, length(zeroed.idx), num.realized.0 + num.realized.1 + num.lambda),
          centering.matrix),
    # |D2 f| <= bin.width^2 * M * lambda.1
    cbind(Matrix::Matrix(0, 2 * nrow(D2), num.realized.0 + num.realized.1),
          bin.width^2 * max.second.derivative,
          matrix(0, 2 * nrow(D2), num.lambda - 1),
          rbind(D2, -D2)))
  meq <- num.realized.0 + num.realized.1 + length(zeroed.idx)
  bvec <- rep(0, nrow(Amat))

  if (verbose) {
    print(paste0("Running quadprog with problem of size: ", dim(Amat)[1], " x ", dim(Amat)[2], "..."))
  }
  soln <- quadprog::solve.QP(Matrix::Diagonal(num.params, Dmat.diagonal + 1e-6),
                             -dvec, Matrix::t(Amat), bvec, meq = meq)

  # weights per bin, then per observation, scaled to sum to -1 below and 1 above the cutoff
  gamma.0 <- rep(0, num.bucket)
  gamma.1 <- rep(0, num.bucket)
  gamma.0[realized.idx.0] <- -soln$solution[1:num.realized.0]/sigma.sq/2
  gamma.1[realized.idx.1] <- -soln$solution[num.realized.0 + 1:num.realized.1]/sigma.sq/2
  gamma <- rep(0, length(W))
  gamma[W == 0] <- as.numeric(Matrix::t(bucket.map[, which(W == 0)]) %*% gamma.0)
  gamma[W == 1] <- as.numeric(Matrix::t(bucket.map[, which(W == 1)]) %*% gamma.1)
  gamma[W == 0] <- -gamma[W == 0]/sum(gamma[W == 0])
  gamma[W == 1] <- gamma[W == 1]/sum(gamma[W == 1])

  t.hat <- soln$solution[num.realized.0 + num.realized.1 + 1]/(2 * max.second.derivative)
  max.bias <- max.second.derivative * t.hat
  tau.hat <- sum(gamma * Y)

  list(tau.hat = tau.hat, max.bias = max.bias, gamma = gamma)
}

# largest absolute d-th derivative of degree-d polynomial fits on each side of the cutoff, at least sd(y)/100
get.max.deriv <- function(y, x, cutoff, d = 2) {
  fit_left <- stats::lm(y[x < cutoff] ~ poly((x - cutoff)[x < cutoff], d, raw = TRUE))
  fit_right <- stats::lm(y[x > cutoff] ~ poly((x - cutoff)[x > cutoff], d, raw = TRUE))
  eps <- stats::sd(y)/100
  M_left <- abs(factorial(d) * stats::coef(fit_left)[(d + 1)])
  M_right <- abs(factorial(d) * stats::coef(fit_right)[(d + 1)])
  max(c(M_left, M_right, eps))
}

# half-width of the bias-aware confidence interval
get.plusminus <- function(max.bias, sampling.se, alpha = 0.95) {
  rel.bias <- max.bias/sampling.se
  zz <- stats::uniroot(function(z) stats::pnorm(rel.bias - z) + stats::pnorm(-rel.bias - z) + alpha - 1,
                       c(0, rel.bias - stats::qnorm((1 - alpha)/3)))$root
  zz * sampling.se
}
