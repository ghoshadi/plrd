# Characterization of the exported rdrobust() API used by R/rdrobust_d_bw.R.
# References below were recorded from unmodified CRAN rdrobust 4.1.3, not from
# PLRD's window formula or private rdrobust helpers. Keep these as fixed numbers:
# an upstream change to NN/CR1 variances, derivative scaling, or bias conventions
# must be reviewed before updating the references. These run in R CMD check.
test_that("rdrobust retains its cubic NN and CR1 pilot conventions", {
  # Eighty deterministic observations; adjacent pairs share a cluster label.
  # Both pilot windows contain at least fourteen clusters on each side.
  x = c(-((seq_len(40) - .5) / 40)^1.1,
         ((seq_len(40) - .3) / 40)^.9)
  y = sin(3*x) + (x >= 0)*(1 + x^2) + .08*cos(seq_along(x)*sqrt(2)) +
    rep(.06*sin(seq_len(40)), each = 2)
  span = c(-min(x), max(x)) * (1 + sqrt(.Machine$double.eps))
  references = list(
    nn = c(se = 27.5937337118899,
           V_l = 9.42477464397503, V_r = 11.7256181383219,
           bias_l = 7.03448723004703, bias_r = 55.2664764973251),
    cr1 = c(se = 22.0157433399763,
            V_l = 5.36578119902585, V_r = 8.09791199018828,
            bias_l = 7.03448723019164, bias_r = 55.2664764973251))

  for (vce in names(references)) {
    args = list(y = y, x = x, c = 0, p = 3, q = 4, deriv = 3, h = .72,
                kernel = "tri", masspoints = "off", stdvars = FALSE,
                vce = vce, nnmatch = 3)
    if (vce == "cr1") args$cluster = rep(seq_len(40), each = 2)
    variance = do.call(rdrobust::rdrobust, c(args, list(b = .72)))
    bias = do.call(rdrobust::rdrobust, c(args, list(b = span)))

    # ?rdrobust documents se as conventional/robust SEs, bias as left/right
    # estimated biases, and V_cl_l/r as conventional covariance matrices. Pin
    # the conventional row used by the wrapper and its underlying cubic-
    # coefficient variances: se includes the derivative's 3! scaling, whereas
    # V_cl_l/r do not.
    expect_identical(rownames(variance$se),
                     c("Conventional", "Bias-Corrected", "Robust"))
    expect_equal(c(se = variance$se[1],
                   V_l = variance$V_cl_l[4, 4], V_r = variance$V_cl_r[4, 4],
                   bias_l = bias$bias[1], bias_r = bias$bias[2]),
                 references[[vce]], tolerance = 1e-8, info = vce)
    expect_equal(variance$N_h, c(30L, 28L))
    expect_equal(bias$N_b, c(40L, 40L))
  }
})

test_that("the public cubic fit requires five locations in its quartic window", {
  # Twenty observations, with four right-side locations in h=b=.57 but five
  # over the full right support. If upstream relaxes this requirement, review
  # whether PLRD still needs its preliminary-pilot expansion.
  x = c(-seq(.05, .75, by = .05), .1, .2, .3, .4, .9)
  y = sin(3*x) + .05*cos(seq_along(x))
  expect_error(rdrobust::rdrobust(y, x, c = 0, p = 3, q = 4, deriv = 3,
                                 h = .57, b = .57, kernel = "tri", vce = "nn",
                                 nnmatch = 3, masspoints = "off", stdvars = FALSE),
               "Not enough distinct running-variable values")
})

test_that("rdrobust retains NN matching behavior with repeated score values", {
  # Fifty-six observations at fourteen locations exercise matching tied scores.
  # masspoints='off' is intentional: PLRD handles pilot support before calling
  # rdrobust and must not trigger another bandwidth-selection adjustment here.
  x = rep(c(-1, -.8, -.61, -.44, -.29, -.15, -.04,
             .02, .11, .26, .43, .6, .79, .98), each = 4)
  y = cos(2*x) + (x >= 0)*(.7 + x^3) + .07*sin(seq_along(x)*sqrt(3))
  args = list(y = y, x = x, c = 0, p = 3, q = 4, deriv = 3, h = .82,
              kernel = "tri", masspoints = "off", stdvars = FALSE,
              vce = "nn", nnmatch = 3)
  variance = do.call(rdrobust::rdrobust, c(args, list(b = .82)))
  span = c(1, .98) * (1 + sqrt(.Machine$double.eps))
  bias = do.call(rdrobust::rdrobust, c(args, list(b = span)))
  expect_equal(c(se = variance$se[1],
                 V_l = variance$V_cl_l[4, 4], V_r = variance$V_cl_r[4, 4],
                 bias_l = bias$bias[1], bias_r = bias$bias[2]),
               c(se = 11.1309450788256,
                 V_l = 1.95870523014056, V_r = 1.48290416841031,
                 bias_l = -4.69286343406304, bias_r = 3.74831195229672),
               tolerance = 1e-8)
  expect_equal(variance$N_h, c(24L, 24L))
  expect_equal(bias$N_b, c(28L, 28L))
})

test_that("rdrobust retains CR1 pilots with ties and unequal crossing clusters", {
  # Fifty-four observations at fourteen locations; unequal clusters cross the
  # cutoff, and cluster 12 appears only in the wider bias window. There are
  # eleven clusters on each side in h, so no few-cluster warning is expected.
  x = rep(c(-1, -.8, -.61, -.44, -.29, -.15, -.04,
             .02, .11, .26, .43, .6, .79, .98),
          times = c(2, 3, 5, 2, 6, 4, 3, 5, 2, 4, 6, 3, 5, 4))
  cluster = rep(1:11, length.out = length(x))
  cluster[abs(x) > .9] = 12L
  y = cos(2*x) + (x >= 0)*(.7 + x^3) + .07*sin(seq_along(x)*sqrt(3)) +
    .03*cos(cluster*sqrt(5))
  args = list(y = y, x = x, c = 0, p = 3, q = 4, deriv = 3, h = .82,
              kernel = "tri", masspoints = "off", stdvars = FALSE,
              vce = "cr1", cluster = cluster, nnmatch = 3)
  variance = do.call(rdrobust::rdrobust, c(args, list(b = .82)))
  span = c(1, .98) * (1 + sqrt(.Machine$double.eps))
  bias = do.call(rdrobust::rdrobust, c(args, list(b = span)))
  # Fixed references recorded directly from unmodified rdrobust 4.1.3.
  expect_equal(c(se = variance$se[1],
                 V_l = variance$V_cl_l[4, 4], V_r = variance$V_cl_r[4, 4],
                 bias_l = bias$bias[1], bias_r = bias$bias[2]),
               c(se = 11.1280508066738602,
                 V_l = 2.0440060099464059, V_r = 1.3958138443845591,
                 bias_l = -7.1407835103647130, bias_r = 67.3247671479684868),
               tolerance = 1e-8)
  expect_equal(variance$N_h, c(23L, 25L))
  expect_equal(bias$N_b, c(25L, 29L))
})
