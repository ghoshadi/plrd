methods.main <- c("conventional", "bias_corrected", "rdrobust", "RDHonest", "plrd")
methods.ablation <- c("alt_a", "alt_b", "alt_c", "alt_d", "plrd")
methods <- union(methods.main, methods.ablation)

datasets <- data.frame(
  file = c("Lee", "senate", "LudMill", "Meyersson", "Mats_read", "Mats_math", "JL_read", "JL_math",
           "Oreopoulos", "Akhtari_4th_grade", "Akhtari_8th_grade", "Akhtari_teacher"),
  dataset = c("Lee (2008)", "Cattaneo et al. (2015)", "Ludwig and Miller (2007)", "Meyersson (2014)",
              "Matsudaira (2008) (reading)", "Matsudaira (2008) (math)",
              "Jacob and Lefgren (2004) (reading)", "Jacob and Lefgren (2004) (math)", "Oreopoulos (2006)",
              "Akhtari et al. (2022) (4th grade)", "Akhtari et al. (2022) (8th grade)",
              "Akhtari et al. (2022) (headmaster)"))

# fits all methods to one dataset; seed sets the random sample split of ploptrdd
fit_methods <- function(d, seed) {
  fit <- function(f) tryCatch(suppressMessages(f()), error = function(e) gsub("\n", " ", conditionMessage(e)))
  rd1 <- fit(function() rdrobust(d$y, d$x, c = 0))
  rd2 <- fit(function() rdrobust(d$y, d$x, c = 0, p = 2))
  ci <- function(rd, row) if (is.character(rd)) rd else c(rd$coef[row], rd$ci[row, ], NA)
  # conventional interval with the critical value of Armstrong and Kolesar (2020) at bias-sd ratio t
  inflated <- function(rd, t) {
    if (is.character(rd)) rd else c(rd$coef[1], rd$coef[1] + c(-1, 1) * CVb(t) * rd$se[1], NA)
  }
  res <- list(
    conventional = ci(rd1, 1),
    bias_corrected = ci(rd1, 2),
    rdrobust = ci(rd1, 3),
    RDHonest = fit(function() {
      h <- RDHonest(y ~ x, data = d)$coefficients
      c(h$estimate, h$conf.low, h$conf.high, NA)
    }),
    plrd = fit(function() {
      p <- plrd(d$y, d$x, threshold = 0)
      c(p$tau.hat, p$ci.lower, p$ci.upper, p$diff.curvatures)
    }),
    alt_a = inflated(rd1, 1/2),
    alt_b = inflated(rd2, 1/sqrt(6)),
    alt_c = fit(function() {
      p <- plrd(d$y, d$x, threshold = 0, diff.curvatures = TRUE)
      c(p$tau.hat, p$ci.lower, p$ci.upper, NA)
    }),
    alt_d = fit(function() withr::with_seed(seed, {
      f <- ploptrdd(d$y, d$x, 0, verbose = FALSE)
      c(f$tau.hat, f$tau.hat - f$tau.plusminus, f$tau.hat + f$tau.plusminus, NA)
    })))[methods]
  m <- t(vapply(res, function(r) if (is.character(r)) rep(NA_real_, 4) else as.numeric(r), numeric(4)))
  data.frame(method = methods, estimate = m[, 1], lower = m[, 2], upper = m[, 3], diff.curv = as.logical(m[, 4]),
             error = vapply(res, function(r) if (is.character(r)) r else NA_character_, ""), row.names = NULL)
}

metrics <- function(r, method, truth) {
  z <- r[r$method == method & !is.na(r$estimate), ]
  values <- c(mean(z$lower <= truth & truth <= z$upper), mean(z$upper - z$lower), sqrt(mean((z$estimate - truth)^2)))
  setNames(values, paste(method, c("coverage", "width", "rmse"), sep = "_"))
}

# one row per dataset: coverage, width and rmse of each method, and the share of reps with diff.curv = TRUE for plrd
summary_row <- function(r, truth) {
  data.frame(dataset = datasets$dataset[datasets$file == r$dataset[1]],
             t(unlist(lapply(methods, metrics, r = r, truth = truth))),
             diff.curv = mean(r$diff.curv[r$method == "plrd"], na.rm = TRUE), check.names = FALSE)
}
