test_that("the default window matches the rdrobust 4.1.3 cubic pilot", {
  set.seed(173)
  x = 2*rbeta(500, 2, 4) - 1
  y = sin(2*x) + (x >= 0) + rnorm(500, sd = .2)
  rng = .Random.seed
  # Reference values from unmodified rdrobust 4.1.3, p = 1, q = 2, MSERD.
  d = rdrobust_d_bw(y, x, 0)
  # Quartic fits vary slightly across R/BLAS platforms; retain a tight
  # characterization without requiring agreement at floating-point noise.
  expect_equal(d, .66509936326065111, tolerance = 1e-9)
  expect_equal(rdrobust_d_bw(y, x, 0, rep(1:100, each = 5)),
               .66013271391244033, tolerance = 1e-9)
  expect_equal(rdrobust_d_bw(3*y, 7 + 2*x, 7), 2*d, tolerance = 1e-10)
  expect_identical(.Random.seed, rng)
  expect_warning(discrete <- rdrobust_d_bw(y, round(x, 1), 0), "Mass points")
  expect_equal(discrete, 1.0000000149011612, tolerance = 1e-12)

  fit = plrd(y, x, 0)
  expect_equal(fit$max.window, d)
  # same curvature choice in both fits
  expect_equal(plrd(y, x, 0, max.window = d, diff.curvatures = fit$diff.curvatures),
               plrd(y, x, 0, diff.curvatures = fit$diff.curvatures))
  expect_true(all(fit$gamma[abs(x) > d] == 0))
})

test_that("the public pilot expands sparse support and rejects an unidentified quartic", {
  # Twenty distinct scores: the normal-reference pilot has ten on the left
  # and only four on the right. Expanding it to include the fifth right score
  # allows the public quartic fit; this is deliberately a different pilot.
  x = c(-.342, .246, .111, -.136, -.550, -.612, -.036, .408, -.307, -.310,
        -.894, -.365, -.014, .863, -.281, .140, -.856, -.344, -.593, -.080)
  y = sin(x) + rep(c(-.3, .2, .7, -.4), length.out = length(x))
  # Reference from the public rdrobust 4.1.3 fits after the documented expansion.
  expect_equal(rdrobust_d_bw(y, x, 0), .88352134466020948, tolerance = 1e-7)
  expect_equal(rdrobust_d_bw(3*y, 7 + 2*x, 7),
               2*rdrobust_d_bw(y, x, 0), tolerance = 1e-7)

  sparse = rep(c(-.8, -.5, -.2, -.1, .1, .2, .5, .8), each = 4)
  expect_error(rdrobust_d_bw(sin(seq_along(sparse)), sparse, 0),
               "five distinct.*max.window explicitly")
})
