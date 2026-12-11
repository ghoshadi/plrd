# One row per scenario. List-column args contains generator inputs, not method
# tuning. Generators carry the complete citations above their definitions.
# 'literature' means the specified source equations/settings; it is not a claim
# that this harness reproduces a paper's estimator choices or published results.
make_stress_spec <- function() {
  rows <- list()
  next_rng_id <- 0L
  # Reserve removed catalogue entries without renumbering retained RNG streams.
  retire <- function(count = 1L) next_rng_id <<- next_rng_id + count
  add <- function(id, generator, n, args = list(), suite = "literature",
                  origin = "literature", source, location, url,
                  paper_reps = NA_integer_, validity = "standard", notes = "") {
    next_rng_id <<- next_rng_id + 1L
    row <- data.frame(scenario_id = id, generator = generator, n = as.integer(n),
      suite = suite, origin = origin, source = source, source_location = location,
      source_url = url, paper_reps = as.integer(paper_reps), validity = validity,
      notes = notes, rng_id = next_rng_id,
      plrd_diff_curvatures = if (n <= 200L) FALSE else NA,
      stringsAsFactors = FALSE)
    row$args <- I(list(args))
    rows[[length(rows) + 1L]] <<- row
  }
  poly <- function(prefix, profiles, ns, source, url, location, paper_reps,
                   noise_sd = .1295, origin = "literature", notes = "") {
    for (p in profiles) for (n in ns) add(paste(prefix, p, n, sep = "_"),
      "dgp_polynomial", n, list(profile = p, noise_sd = noise_sd), source = source,
      location = location, url = url, paper_reps = paper_reps,
      origin = origin, notes = notes)
  }
  plrd_url <- "https://arxiv.org/abs/2503.09907"
  add("plrd_pure_noise_n500", "dgp_pure_noise", 500L,
      source = "Ghosh, Imbens and Wager (2025/2026)",
      location = "Section 4.1; Experiments/Simulations/simu_helper.R, setting 0",
      url = plrd_url, notes = "X uniform(-1,1), independent Y normal(0,1); exact tau=0.")
  poly("plrd", c("lee", "cct_ludwig", "cct_curvature", "quad"), 500L,
       "Ghosh, Imbens and Wager (2025/2026)", plrd_url,
       "Section 4.1; repository simulation settings 1-4", NA_integer_)
  poly("ik2012", c("lee", "quad", "cate1", "cate2"), 500L,
       "Imbens and Kalyanaraman (2012)", "https://doi.org/10.1093/restud/rdr043",
       "Monte Carlo designs; also collected in Branson et al. Section 4", NA_integer_)
  poly("cct2014", c("lee", "cct_ludwig", "cct_curvature"), 500L,
       "Calonico, Cattaneo and Titiunik (2014)", "https://doi.org/10.3982/ECTA11757",
       "Section 6, Models 1-3", 5000L)
  poly("ak2018_snooping", c("lee", "cate2"), 500L,
       "Armstrong and Kolesar (2018), Bandwidth Snooping", "https://doi.org/10.1093/restud/rdx051",
       "Supplement S5, Tables S2-S5", 10000L)
  poly("branson2019", c("lee", "quad", "cate1", "cate2", "cct_curvature", "cubic"),
       500L, "Branson, Rischard, Bornn and Miratrix (2019)",
       "https://arxiv.org/abs/1704.04858", "Section 4, seven mean functions", 1000L)
  poly("branson2019_ludwig_variant", "cct_ludwig", 500L,
       "Branson, Rischard, Bornn and Miratrix (2019)", "https://arxiv.org/abs/1704.04858",
       "Section 4; canonical CCT coefficient implementation", 1000L, origin = "adaptation",
       notes = "Branson text gives tau=-3.35; these canonical coefficients imply -3.45. Explicit adaptation.")
  poly("arai_ichimura2015", c("lee", "ai_ludwig1", "cate1", "ai_ludwig2"),
       c(500L, 2000L, 5000L), "Arai and Ichimura (2015 WP; published 2018)",
       "https://www.cirje.e.u-tokyo.ac.jp/research/dp/2015/2015cf984.pdf",
       "2015 WP Section 3.1 and Figure 3", 10000L)
  poly("arai_ichimura2014", "ai_constant", 500L, "Arai and Ichimura (2014 WP)",
       "https://www.cirje.e.u-tokyo.ac.jp/research/dp/2014/2014cf927.pdf",
       "2014 WP Figure 2, constant-effect design", NA_integer_)
  poly("pei2022_lee", "lee", c(6558L, 60000L), "Pei, Lee, Card and Weber (2022)",
       "https://www.princeton.edu/~davidlee/wp/localpoly.pdf", "Section 3, Lee calibration", NA_integer_)
  poly("pei2022_ludwig", "cct_ludwig", c(3105L, 30000L), "Pei, Lee, Card and Weber (2022)",
       "https://www.princeton.edu/~davidlee/wp/localpoly.pdf", "Section 3, Ludwig-Miller calibration", NA_integer_)
  poly("fang2025", "lee", c(500L, 1000L), "Fang, Guo, Hong and Qiao (2025 WP)",
       "https://arxiv.org/abs/2504.01535", "Section 5.2, Lee DGP", 10000L)
  poly("wu2022", c("wu_common_quintic", "wu_piecewise_quintic", "wu_cubic"), c(300L, 500L),
       "Wu (2021/2022 WP)", "https://arxiv.org/abs/2110.00921",
       "Section 6.1, sharp branch; source-specific quintic coefficients", 300L)
  for (p in c("hinne_linear", "quad", "cubic", "hinne_lee", "cate1", "cate2", "hinne_ludwig", "hinne_curvature"))
    for (effect in seq(0, 4, .5)) add(paste0("hinne2022_", p, "_d", effect),
      "dgp_polynomial", 100L, list(profile = p, score = "uniform", noise_sd = 1, tau = effect),
      source = "Hinne, Leeftink, van Gerven and Ambrogioni (2022)",
      location = "Simulations, polynomial functions and effect-size configurations",
      url = "https://doi.org/10.1371/journal.pone.0270310", paper_reps = 100L)
  for (p in c("L1", "LM1", "L2", "LM2", "J1")) for (n in c(500L, 5000L, 50000L))
    add(paste0("long_rooklyn2024_", p, "_", n), "dgp_long_rooklyn", n,
        list(profile = p), source = "Long and Rooklyn (2024)", location = "Section 3, five DGPs",
        url = "https://doi.org/10.1515/jci-2022-0028", paper_reps = 500L)

  for (design in 1:4) for (curvature in c(1, 3)) for (v in c(.1295, .518))
    add(paste("ak2018", design, curvature, v, sep = "_"), "dgp_ak2018", 500L,
      list(design = design, curvature = curvature, noise_variance = v),
      source = "Armstrong and Kolesar (2018)", location = "Supplement C.2, prose knot ordering",
      url = "https://www.princeton.edu/~mkolesar/papers/optimal_supplement.pdf",
      paper_reps = 11000L,
      notes = "Source writes variance, not SD; prose/table design numbering differs.")
  for (gl in c(5L, 25L, 50L)) for (gr in c(5L, 25L, 50L))
    for (j in 1:3) for (n in c(100L, 1000L, 10000L)) {
      # Small-sample rows use explicit common curvature; larger rows must be
      # able to supply PR #37's eight strata of ten observations per side.
      if (n > 200L && (gl < 8L || gr < 8L)) {
        retire()
        next
      }
      add(paste("kr2018", gl, gr, j, n, sep = "_"), "dgp_kr2018", n,
        list(support_left = gl, support_right = gr,
             lambda = list(c(0, 0), c(.05, 0), c(0, .05))[[j]]),
        source = "Kolesar and Rothe (2018)", location = "Supplement S.2, synthetic grid designs",
        url = "https://arxiv.org/html/1606.04086",
        notes = "Each side has probability 1/2; per-point masses normalized accordingly.")
    }
  for (design in 1:8) for (het in c(FALSE, TRUE)) for (n in c(200L, 500L, 1000L))
    add(paste("babii_kumar2023", design, het, n, sep = "_"), "dgp_isotonic", n,
      list(design = design, heteroskedastic = het),
      source = "Babii and Kumar (2023)", location = "Section 4 and Supplement SM.3",
      url = "https://ababii.github.io/papers/irdd.pdf", paper_reps = 5000L)
  for (err in c("normal", "t3")) for (het in c(FALSE, TRUE))
    for (n in c(50L, 250L, 2500L)) {
      add(paste("sales_hansen2020", err, het, n, sep = "_"), "dgp_sales_hansen", n,
        list(error = err, heterogeneous = het, standardization = "sample"),
        source = "Sales and Hansen (2020)", location = "Section 5.1; authors' simCIhet.r",
        url = "https://github.com/adamSales/lrd/blob/master/R/simCIhet.r",
        paper_reps = if (err == "normal" && het) NA_integer_ else 5000L,
        origin = if (err == "normal" && het) "extension" else "literature",
        validity = if (err == "t3" || het) "dependence" else "standard",
        notes = "Authors' sample-SD normalization couples observations; population option also available.")
    }
  for (shape in c("linear", "antisymmetric", "sine"))
    add(paste0("sales_hansen2020_shape_", shape), "dgp_sales_hansen_shapes", 500L,
      list(shape = shape), source = "Sales and Hansen (2020)", location = "Section 5.2, makeDataShapes()",
      url = "https://github.com/adamSales/lrd/blob/master/R/simCIhet.r", paper_reps = 5000L)

  for (trials in c(5L, 10L, 25L, 50L, 100L, 200L)) for (n in c(1000L, 2000L, 10000L)) {
    if (trials %in% c(5L, 10L)) {
      retire() # Fewer than eight possible score locations on each side.
      next
    }
    add(paste("eckles2025_binomial", trials, n, sep = "_"), "dgp_eckles_binomial", n,
      list(trials = trials), source = "Eckles, Ignatiadis, Wager and Wu (2025)",
      location = "Section 9.1, Table 2", url = "https://arxiv.org/html/2004.09458", paper_reps = 1000L)
  }
  for (noise in c("normal", "t6", "laplace"))
    add(paste0("eckles2025_continuous_", noise), "dgp_eckles_continuous", 10000L,
      list(noise = noise), source = "Eckles, Ignatiadis, Wager and Wu (2025)",
      location = "Section 9.2, Figure 6", url = "https://arxiv.org/html/2004.09458", paper_reps = 1000L)
  add("iw2019_software_example", "dgp_iw2019_example", 4000L, origin = "software_example",
      source = "Imbens and Wager (2019), software", location = "optrdd/example.R",
      url = "https://github.com/swager/optrdd/blob/master/example.R")
  for (population in c("discrete", "gaussian")) {
    ns <- if (population == "discrete") as.integer(round(1000 * 3^((-3:12) / 3))) else
      c(1000L, 3000L, 9000L, 27000L)
    for (n in ns) add(paste("iw2019", population, n, sep = "_"), "dgp_iw2019", n,
      list(population = population, mean = "ak_spline"), suite = "iw_pairings", origin = "extension",
      source = "Imbens-Wager (2019) scores; Armstrong-Kolesar (2018) spline",
      location = "IW Figures 1-2; AK Supplement C.2",
      url = "https://github.com/swager/optrdd/blob/master/experiments_from_paper/intro/figures_1_and_2.R",
      notes = "Outcome pairing is new. n is pre-trim; fixed score-population seed=2.")
  }

  for (model in 2:4) add(paste0("ccft2019_model", model), "dgp_ccft", 1000L,
    list(model = model), source = "Calonico, Cattaneo, Farrell and Titiunik (2019)",
    location = "Supplement Part V, Models 2-4", paper_reps = 5000L,
    url = "https://maxhfarrell.com/research/Calonico-Cattaneo-Farrell-Titiunik2019_RESTAT--Supplement.pdf")
  for (p in c(5L, 10L, 50L, 100L, 250L, 500L))
    for (effect in c("none", "fast", "slow", "dense"))
      add(paste("aos2025", p, effect, sep = "_"), "dgp_ccft", 500L,
        list(model = if (effect == "none") 1L else 2L, p_extra = p,
             extra_effect = effect, curve_version = "aos2025_printed"),
        source = "Arai, Otsu and Seo (2025)", location = "Section 5, DGPs 1-4",
        url = "https://arxiv.org/abs/2109.08351", paper_reps = 1000L,
        notes = "Literal printed covariate polynomial (including repeated x^5); see generator comment.")
  for (signal in c("sparse", "dense")) add(paste0("kreiss_rothe2023_", signal),
    "dgp_kreiss_rothe", 1000L, list(signal = signal),
    source = "Kreiss and Rothe (2023)", location = "Section 4.2; Appendix C.2",
    url = "https://arxiv.org/abs/2110.13725", paper_reps = 10000L)
  for (p in c(0L, 2L, 4L)) for (n in c(1000L, 2000L))
    add(paste("ma_yu2024", p + 1L, n, sep = "_"), "dgp_ccft", n,
      list(p_extra = p, extra_effect = "fast", extra_start = 1L,
           noise_sd = 1, covariate_sd = 1, rho = .269, curve_version = "ma2024"),
      source = "Ma and Yu (2024 WP version)", location = "Section 7, 1/3/5 covariates",
      url = "https://arxiv.org/abs/2008.09263", paper_reps = 5000L)
  for (n in c(1000L, 4000L))
    add(paste("froelich_huber2019", 0, n, sep = "_"), "dgp_froelich_huber", n,
      source = "Froelich and Huber (2019)", location = "Section 4, balanced sharp branch (alpha=0)",
      url = "https://doi.org/10.1080/07350015.2017.1421544", paper_reps = 1000L,
      notes = "Only balanced covariates; discontinuous-covariate settings are excluded.")
  # Reserve retired discontinuous-covariate streams so retained scenarios replay.
  retire(2L)
  for (n in c(500L, 2000L)) add(paste0("cgs2023_n", n), "dgp_cgs", n,
    source = "Chib, Greenberg and Simoni (2023)", location = "Section 6.1, Table 9",
    url = "https://siddharthachib.org/papers/cgsrdd2021.pdf", paper_reps = 1000L)
  for (G in c(250L, 500L, 1000L)) for (size in c(5L, 25L, 200L))
    for (icc in c(0, .2, .4, .6, .8)) for (profile in c("lee", "curvature", "quad", "cate1", "linear"))
      add(paste("bartalotti_brummet", G, size, icc, profile, sep = "_"), "dgp_clustered", G * size,
        list(cluster_size = size, icc = icc, profile = profile), suite = "dependence",
        source = "Bartalotti and Brummet (2015/2017)", location = "Section 4 and Appendix B",
        url = "https://www.census.gov/content/dam/Census/library/working-papers/2015/adrm/carra-wp-2015-06.pdf",
        validity = if (icc == 0) "standard" else "dependence")
  # Reserve the five retired donut-family RNG streams as well.
  retire(5L)

  extension <- function(id, n, args, suite) add(id, "dgp_support_variance", n,
    args, suite = suite, origin = "extension", source = "New harness stress configuration",
    location = "support_variance_stress.R", url = "https://doi.org/10.1257/aer.20160945")
  for (K in c(4L, 6L, 8L, 10L, 12L, 16L, 20L, 30L, 50L, 100L, 200L)) {
    if (K < 16L) {
      retire(6L) # Three sample sizes and two curves with fewer than eight locations per side.
      next
    }
    for (n in c(500L, 2000L, 10000L)) for (curve in c("linear", "ak_spline"))
      extension(paste("support", K, n, curve, sep = "_"), n,
        list(support_size = K, gap = .02, curve = curve, sampling = "balanced"), "support")
  }
  # The nine gap/imbalance and six cutoff-atom settings had only 9-11 total locations.
  retire(9L)
  retire(6L)
  for (ratio in c(1, 10))
    for (variance in c("side_jump", "side_jump_left", "cutoff_spike", "cutoff_dip"))
      for (K in c(10L, Inf)) {
        if (is.finite(K)) {
          retire() # The former ten-location variance settings cannot pass.
          next
        }
        extension(paste("variance", variance, format(ratio, scientific = FALSE, trim = TRUE), K, sep = "_"), 2000L,
          list(support_size = K, gap = 0.02, curve = "ak_spline", variance = variance,
               variance_ratio = ratio, hotspot_width = .1), "variance")
      }
  # Reserve streams for the 32 retired variance-ratio configurations above 10.
  retire(32L)
  retire() # Former Eckles ten-location extension, also below the strata minimum.
  out <- do.call(rbind, rows); rownames(out) <- NULL
  validate_stress_spec(out)
  out
}

validate_stress_spec <- function(spec) {
  required <- c("scenario_id", "generator", "n", "args", "suite", "origin",
                 "source", "source_location", "source_url", "paper_reps", "validity", "rng_id")
  if (!is.data.frame(spec) || nrow(spec) < 1L || !all(required %in% names(spec)))
    stop("SPEC must be a nonempty dataframe with the documented columns.")
  if (anyNA(spec$scenario_id) || anyDuplicated(spec$scenario_id) ||
      any(!grepl("^[A-Za-z0-9_.-]+$", spec$scenario_id)))
    stop("scenario_id values must be unique, nonempty, and safe as filenames.")
  if (anyNA(spec$rng_id) || anyDuplicated(spec$rng_id) ||
      any(spec$rng_id < 1 | spec$rng_id != floor(spec$rng_id)) || max(spec$rng_id) > 1000000)
    stop("rng_id values must be unique positive integers no greater than 1000000.")
  if (!is.list(spec$args)) stop("SPEC args must be a list column.")
  if ("plrd_diff_curvatures" %in% names(spec) &&
      (!is.logical(spec$plrd_diff_curvatures) || !is.null(dim(spec$plrd_diff_curvatures))))
    stop("SPEC plrd_diff_curvatures must be logical: TRUE/FALSE, or NA for automatic selection.")
  if (any(!spec$origin %in% c("literature", "software_example", "adaptation", "extension")))
    stop("Unknown SPEC origin label.")
  for (i in seq_len(nrow(spec))) {
    stress_check_n(spec$n[i])
    if (!grepl("^dgp_", spec$generator[i]) ||
        !exists(spec$generator[i], mode = "function", inherits = TRUE))
      stop("Unknown generator: ", spec$generator[i])
    a <- spec$args[[i]]
    if (!is.list(a) || (length(a) && (is.null(names(a)) || any(!nzchar(names(a))) ||
                                     anyDuplicated(names(a)) || "n" %in% names(a))))
      stop("Each args entry must be a uniquely named list without 'n'.")
    formal_names <- names(formals(get(spec$generator[i], mode = "function", inherits = TRUE)))
    if (!all(names(a) %in% formal_names)) stop("Unknown arguments for ", spec$scenario_id[i])
  }
  invisible(spec)
}
