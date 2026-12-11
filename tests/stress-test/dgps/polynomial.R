# Named polynomial coefficient profiles (constant first). These are mathematical
# DGP specifications, not fits to external data. Source-specific variants are
# deliberately distinct: the literature does not use one universal Ludwig curve.
# References using this family:
# Imbens and Kalyanaraman (2012), Optimal Bandwidth Choice for the Regression
# Discontinuity Estimator, REStud 79:933-959, https://doi.org/10.1093/restud/rdr043.
# Calonico, Cattaneo and Titiunik (2014), Robust Nonparametric Confidence Intervals
# for Regression-Discontinuity Designs, Econometrica 82:2295-2326, Section 6,
# https://doi.org/10.3982/ECTA11757.
# Armstrong and Kolesar (2018), A Simple Adjustment for Bandwidth Snooping,
# REStud 85:732-765, Supplemental Section S5 (lee and cate2 profiles),
# https://doi.org/10.1093/restud/rdx051;
# https://tbarmstr.github.io/files/2017/06/supplemental-materials-1dmb5yr.pdf.
# Arai and Ichimura (2018), Simultaneous Selection of Optimal Bandwidths for the
# Sharp Regression Discontinuity Estimator, QE 9:441-482,
# https://doi.org/10.3982/QE590; source equations in 2014 WP Figure 2,
# https://www.cirje.e.u-tokyo.ac.jp/research/dp/2014/2014cf927.pdf, and 2015 WP
# Figure 3, https://www.cirje.e.u-tokyo.ac.jp/research/dp/2015/2015cf984.pdf.
# Their constant-effect design changes from tau=1 in 2014 to tau=.1 in 2015.
# Branson, Rischard, Bornn and Miratrix (2019), A Nonparametric Bayesian Methodology
# for Regression Discontinuity Designs, JSPI 202:14-30, Section 4,
# https://doi.org/10.1016/j.jspi.2019.01.003.
# Pei, Lee, Card and Weber (2022), Local Polynomial Order in Regression
# Discontinuity Designs, JBES 40:1259-1267, https://doi.org/10.1080/07350015.2021.1920961.
# Long and Rooklyn (2024), Regression(s) discontinuity: Using bootstrap aggregation
# to yield estimates of RD treatment effects, https://doi.org/10.1515/jci-2022-0028.
# Fang, Guo, Hong and Qiao (2025), On Robust Empirical Likelihood for Nonparametric
# Regression with Application to RDDs, Section 5.2, https://arxiv.org/abs/2504.01535.
# Hinne, Leeftink, van Gerven and Ambrogioni (2022), Bayesian Model Averaging for
# Nonparametric Discontinuity Design, PLOS ONE 17:e0270310,
# https://doi.org/10.1371/journal.pone.0270310 (explicit hinne_* variants below).
# Wu (2021/2022), Hierarchical Gaussian Process Models for Regression
# Discontinuity/Kink under Sharp and Fuzzy Designs, Section 6.1,
# https://arxiv.org/abs/2110.00921 (sharp branch only).
# Ghosh, Imbens and Wager (2025/2026), PLRD: Partially Linear Regression
# Discontinuity Inference, https://arxiv.org/abs/2503.09907, Section 4.1;
# also the repository's Experiments/Simulations/simu_helper.R.
stress_polynomial_profiles <- function() {
  lee_left <- c(.48, 1.27, 7.18, 20.21, 21.54, 7.33)
  lee_right <- c(.52, .84, -3, 7.99, -9.01, 3.56)
  ludwig_left <- c(3.71, 2.30, 3.28, 1.45, .23, .03)
  ludwig_right <- c(.26, 18.49, -54.81, 74.30, -45.02, 9.83)
  curvature_left <- c(.48, 1.27, -.5 * 7.18, .7 * 20.21,
                      1.1 * 21.54, 1.5 * 7.33)
  curvature_right <- c(.52, .84, -.1 * 3, -.3 * 7.99, -.1 * 9.01, 3.56)
  list(
    lee = list(left = lee_left, right = lee_right),
    cct_ludwig = list(left = ludwig_left, right = ludwig_right),
    cct_curvature = list(left = curvature_left, right = curvature_right),
    quad = list(left = c(0, 0, 3), right = c(0, 0, 4)),
    cate1 = list(left = c(.42, .84, -3, 7.99, -9.01, 3.56),
                 right = c(.52, .84, -3, 7.99, -9.01, 3.56)),
    cate2 = list(left = c(.42, .84, 0, 7.99, -9.01, 3.56),
                 right = c(.52, .84, 0, 7.99, -9.01, 3.56)),
    cubic = list(left = c(0, 0, 0, 3), right = c(0, 0, 0, 4)),
    # Arai--Ichimura 2014 WP Figure 2 and 2015 WP Figure 3 use these source-specific
    # Ludwig coefficients. These
    # should not silently replace the CCT/PLRD coefficients above.
    ai_ludwig1 = list(left = c(3.70, 2.99, 3.28, 1.45, .22, .03),
                      right = c(.26, 18.49, -54.8, 74.3, -45.02, 9.83)),
    ai_ludwig2 = list(left = c(.03, -2.26, -13.14, -30.89, -31.98, -12.1),
                      right = c(.09, 5.76, -42.56, 120.90, -139.71, 55.59)),
    # Only the 2014 WP has right intercept 1.42; use cate1 for the 2015 WP.
    ai_constant = list(left = c(.42, .84, -3, 7.99, -9.01, 3.56),
                        right = c(1.42, .84, -3, 7.99, -9.01, 3.56)),
    # Hinne et al. remove the built-in level jumps and supply d separately.
    hinne_linear = list(left = c(.23, .89), right = c(.23, .89)),
    hinne_lee = list(left = lee_left,
                     right = replace(lee_right, 1L, .48)),
    hinne_ludwig = list(left = ludwig_left,
                        right = replace(ludwig_right, 1L, 3.71)),
    # The printed Hinne equation has -3.44 (rather than CCT's -3.59).
    hinne_curvature = list(left = c(.48, 1.27, -3.44, 14.147, 23.694, 10.995),
                           right = c(.48, .84, -.3, -2.397, -.901, 3.56)),
    wu_common_quintic = list(left = c(.42, .84, -3, 7.99, -9.01, 3.56),
                             right = c(.52, .84, -3, 7.99, -9.01, 3.56)),
    # Wu Section 6.1 prints -54.18, not the -54.81 in CCT/PLRD.
    wu_piecewise_quintic = list(left = ludwig_left,
                                right = c(.26, 18.49, -54.18, 74.30, -45.02, 9.83)),
    wu_cubic = list(left = c(0, 0, 0, 1), right = c(0, 0, 0, 1))
  )
}

# Polynomial means used by Imbens--Kalyanaraman (2012), CCT (2014),
# Armstrong--Kolesar (2018, Bandwidth Snooping),
# Arai--Ichimura (2018), Branson et al. (2019), Pei et al. (2022),
# Long--Rooklyn (2024), Fang et al. (2025), Hinne et al. (2022), Wu (2021/2022),
# and Ghosh--Imbens--Wager (2025/2026); full citations and URLs immediately above
# stress_polynomial_profiles(). profile selects exact coefficients, not a fitted
# model; tau optionally replaces the profile's level jump (a DGP adaptation).
stress_polynomial_mean <- function(x, profile = "lee", tau = NULL) {
  profiles <- stress_polynomial_profiles()
  if (length(profile) != 1L || !profile %in% names(profiles))
    stop("Unknown polynomial profile: ", paste(profile, collapse = ", "))
  p <- profiles[[profile]]
  mu <- ifelse(x < 0, stress_polynomial(x, p$left),
               stress_polynomial(x, p$right))
  if (!is.null(tau)) {
    if (length(tau) != 1L || !is.finite(tau)) stop("tau must be finite.")
    mu <- mu + (tau - (p$right[1L] - p$left[1L])) * (x >= 0)
  }
  mu
}

# DGPs used by Imbens and Kalyanaraman (2012), CCT (2014), Armstrong and Kolesar
# (2018, Bandwidth Snooping), Arai and Ichimura
# (2018), Branson et al. (2019), Pei et al. (2022), Long and Rooklyn (2024),
# Fang et al. (2025), Hinne et al. (2022), Wu (2021/2022), and Ghosh, Imbens and
# Wager (2025/2026). Full citations/URLs are above stress_polynomial_profiles().
# SPEC records each paper's score/noise/n settings separately; sharing this engine
# does not claim all papers used every coefficient profile.
dgp_polynomial <- function(n, profile = "lee", score = "beta24",
                           noise_sd = .1295, error = "normal", tau = NULL) {
  stress_check_n(n)
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  X <- stress_score(n, score)
  mu <- stress_polynomial_mean(X, profile, tau)
  p <- stress_polynomial_profiles()[[profile]]
  truth <- if (is.null(tau)) p$right[1L] - p$left[1L] else tau
  stress_sample(X, mu + stress_errors(n, error, noise_sd), tau = truth,
                oracle = list(mean = mu, variance = rep(noise_sd^2, n)),
                metadata = list(profile = profile, score = score))
}

# Ghosh, Imbens and Wager (2025/2026), PLRD: Partially Linear Regression
# Discontinuity Inference, https://arxiv.org/abs/2503.09907, Section 4.1.
# Exact pure-noise setting from Experiments/Simulations/simu_helper.R:
# X ~ Uniform(-1,1), Y ~ N(0,1), independently; treatment effect is zero.
# Changing score or noise_sd is an explicit harness extension.
dgp_pure_noise <- function(n, noise_sd = 1, score = "uniform") {
  stress_check_n(n)
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  X <- stress_score(n, score)
  stress_sample(X, stress_errors(n, "normal", noise_sd), tau = 0,
                oracle = list(mean = rep(0, n), variance = rep(noise_sd^2, n)))
}

# Long and Rooklyn (2024), Regression(s) discontinuity: Using bootstrap
# aggregation to yield estimates of RD treatment effects, JCI 12:20220028,
# Section 3, https://doi.org/10.1515/jci-2022-0028.
# Their L1/LM1 curves also occur in Imbens and Kalyanaraman (2012),
# https://doi.org/10.1093/restud/rdr043; Calonico, Cattaneo and Titiunik (2014),
# https://doi.org/10.3982/ECTA11757; and Pei, Lee, Card and Weber (2022),
# https://doi.org/10.1080/07350015.2021.1920961 (see coefficient caveats above).
# J1 is their published quadratic calibration to Jacob et al.'s math assessments;
# its coefficients are constants in the paper, so no student data are needed.
# Published n={500,5000,50000}, 500 MC replicates; L2/LM2 multiply error SD by 10.
# The shared Lee outcome profile is also used by Arai--Ichimura (2018), Branson
# et al. (2019), Armstrong--Kolesar (2018, Bandwidth Snooping), Fang et al.
# (2025), and Ghosh--Imbens--Wager (2025/2026). See the full citations at the
# top of this file; sharing a mean does not imply identical score/noise settings.
dgp_long_rooklyn <- function(n, profile = c("L1", "LM1", "L2", "LM2", "J1"),
                             noise_sd = NULL) {
  stress_check_n(n)
  profile <- match.arg(profile)
  if (profile != "J1") {
    if (is.null(noise_sd)) noise_sd <- if (profile %in% c("L2", "LM2")) 1.295 else .1295
    ans <- dgp_polynomial(n,
                          profile = if (profile %in% c("L1", "L2")) "lee" else "cct_ludwig",
                          noise_sd = noise_sd)
    ans$metadata$long_rooklyn_profile <- profile
    return(ans)
  }
  if (is.null(noise_sd)) noise_sd <- 9.5
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be finite and nonnegative.")
  X <- rnorm(n, mean = 215, sd = 12.9)
  x <- X - 215
  mu <- ifelse(x < 0, 227 + .638 * x - .005 * x^2,
               217 + .784 * x + .007 * x^2)
  stress_sample(X, mu + stress_errors(n, "normal", noise_sd), threshold = 215, tau = -10,
                oracle = list(mean = mu, variance = rep(noise_sd^2, n)),
                metadata = list(long_rooklyn_profile = profile))
}
