# Sharp RD stress tests

This is an opt-in research harness for the existing `plrd` package. All data are
generated in R; no datasets, trained models, downloads, or extra generator
packages are needed. Each DGP function has literature citations immediately
above its definition. `SPEC` records the source and the parameter choices.
It contains 607 scenarios. PLRD uses a common curvature at the cutoff for
settings with nominal `n <= 200`; larger settings use automatic curvature
selection subject to [PR #37](https://github.com/ghoshadi/plrd/pull/37).

The harness is excluded from package builds and ordinary `R CMD check` runs.
Sourcing `load.R` defines functions and constructs a dataframe; it does not draw
data, install packages, or run simulations. A full catalogue run is intentionally
expensive. Start with a subset and a small replication count.

## Quick start

Start a fresh R session in the repository root:

```r
source("tests/stress-test/load.R")

# The PLRD paper's exact pure-noise setting and two illustrative comparisons.
ids <- c("plrd_pure_noise_n500", "cct2014_lee_500",
         "support_16_500_ak_spline")
spec <- SPEC[match(ids, SPEC$scenario_id), , drop = FALSE]
results <- run_stress(spec, seed = 2026)
summarize_stress(results)
```

`run_stress()` defaults to **200 replications per scenario**. Pass `reps` to
choose a different count.

The two methods are PLRD and conventional local linear regression (LLR) from
`rdrobust(p = 1, bwselect = "mserd")`, using its conventional estimate and 95%
confidence interval. `rdrobust` is an optional package; it is not added to PLRD's
dependencies. The summary reports 95% coverage for both methods and the
PLRD-to-LLR MSE ratio.

Clustered DGPs return observation-aligned cluster IDs. PLRD passes these as
`clusters = ...`, using the API introduced in
[PR #38](https://github.com/ghoshadi/plrd/pull/38). LLR passes them to
`rdrobust(cluster = ..., vce = "hc0")` for cluster-robust residual-based inference;
unclustered samples keep rdrobust's default nearest-neighbor variance estimator.

Clustered PLRD calls use the package's default calibration and the SPEC row's
curvature choice, as do unclustered calls. Unclustered PLRD calls omit the
cluster argument and remain compatible with builds predating PR #38.

By default, the executor installs **this checkout** into an isolated temporary
library before loading PLRD. It refuses to mix that build with a different PLRD
namespace already loaded in the session. This avoids accidentally measuring an
older installed package. The run manifest records the tested source-file hashes,
package versions and paths, Git commit/status, and session information. Pass
`checkout` and `library` to select a different source tree and isolated library.
`install_checkout = FALSE` explicitly opts into testing already installed code.

```r
# Generators can be used independently of either estimator.
d <- dgp_pure_noise(500)

# Save a manifest and one RDS result file after each completed scenario.
# Use a fresh directory for each run; existing manifests are not overwritten.
results <- run_stress(spec, reps = 1000,
                      output_dir = "tests/stress-test/results/run-001")
saveRDS(results, "tests/stress-test/results/run-001/combined.rds")
```

Per-scenario files are checkpoints for inspection, not an automatic resume
mechanism. Failed fits are retained; incomplete scenarios must be rerun.

## Generator catalogue

One file covers each mathematical family, rather than copying a generator for
every paper that reused it. Full author/title/source citations and coefficient
caveats are in the comments above the functions. Generators remain reusable for
custom settings beyond the narrower set of scenarios included in `SPEC`.

| File | Functions and designs |
| --- | --- |
| `polynomial.R` | `dgp_pure_noise()`: exact PLRD setting 0, uniform score and independent standard-normal outcome. `dgp_polynomial()`: source-specific IK/CCT/Arai-Ichimura/Branson/Pei/Wu/Hinne/Fang/PLRD profiles, including bandwidth-snooping reuse. `dgp_long_rooklyn()`: all five published synthetic designs, including the quadratic math-score calibration. |
| `armstrong_kolesar.R` | `dgp_ak2018()`: native RD simulations from Supplement C.2, three odd quadratic splines and a zero function. Noise inputs are **variances** as printed in that source. |
| `kolesar_rothe.R` | `dgp_kr2018()`: synthetic finite grids, linear/sine/cosine means, including five locations on each side. |
| `imbens_wager.R` | `dgp_iw2019()`: published one-dimensional score populations paired with explicitly new outcome functions. `dgp_iw2019_example()`: authors' 42-location software example. |
| `eckles_et_al.R` | `dgp_eckles_binomial()` and `dgp_eckles_continuous()`: the published binomial and continuous-noise experiments. |
| `isotonic.R` | `dgp_isotonic()`: Babii-Kumar's eight beta-score/mean configurations, with homoskedastic and heteroskedastic errors. |
| `heavy_tails.R` | `dgp_sales_hansen()` and `dgp_sales_hansen_shapes()`: normal/t3 errors, heterogeneous effects, linear/antisymmetric/sine curves. Sample versus population standardization is explicit. |
| `ccft_covariates.R` | `dgp_ccft()`: CCFT, Arai-Otsu-Seo and Ma-Yu variants. `dgp_kreiss_rothe()`: its distinct joint Gaussian covariate/error system. |
| `froelich_huber.R` | `dgp_froelich_huber()`: balanced sharp design with quadratic covariate effects. |
| `chib_greenberg_simoni.R` | `dgp_cgs()`: nonlinear scalar covariate, normal-mixture errors and unequal side scales. |
| `clustered.R` | `dgp_clustered()`: shared cluster scores and random-effects errors, five mean profiles, and a cluster ID for every observation (including ICC-zero controls). |
| `support_variance_stress.R` | `dgp_support_variance()`: new support, cutoff-gap, mass-imbalance, cutoff-atom, and heteroskedasticity extensions. |

The original BART/CATE calibration exercises, subgroup-pooling studies,
multi-score treatment-feedback studies, empirical resampling, WGAN designs,
and fuzzy designs are outside this initial sharp, scalar-target catalogue.
Ma-Sasaki-Yu's quantile/kink study is cited on the common covariate engine;
there is no separate claim to reproduce those estimands here.
Cutoff-contamination designs are excluded, including the entire donut family
and Frölich-Huber's discontinuous-covariate settings. The methods are evaluated
against their RD targets without an extraneous outcome jump at the cutoff.

## SPEC and provenance

`SPEC` is a base-R dataframe with these columns:

- `scenario_id`: persistent descriptive name, also safe as a result filename.
- `generator`, `n`, `args`: function name, requested draw count, named argument
  list. Unspecified arguments use the documented generator defaults.
- `plrd_diff_curvatures`: PLRD's curvature choice, separate from DGP `args`.
  `FALSE` requests `diff.curvatures = FALSE`; `NA` requests the automatic
  `NULL` default. Custom specifications can also use `TRUE`. The catalogue uses
  `FALSE` for nominal `n <= 200` and `NA` for larger settings.
- `suite`: `literature`, `support`, `variance`, `iw_pairings`, or `dependence`.
- `origin`: `literature`, `software_example`, `adaptation`, or `extension`.
- `source`, `source_url`, `source_location`, `notes`: provenance and caveats.
- `paper_reps`: the original replication count when verified. `run_stress(reps=)`
  controls the actual run; missing historical counts are left as `NA`.
- `validity`: `standard` or `dependence`.
- `rng_id`: catalogue RNG-stream integer. Preserve it when filtering/reordering
  rows and give newly added scenarios unused integers.
  Gaps reserve streams from removed scenarios so retained designs replay unchanged.

For every catalogue setting with nominal `n <= 200`, the PLRD adapter passes
`diff.curvatures = FALSE`, including all 103 restored small-sample settings.
This applies to 119 scenarios in total, including the 16 Babii-Kumar settings at
`n = 200`. The choice comes from the SPEC row, not the realized or trimmed sample
size. It does not change the LLR adapter.

Larger settings retain automatic curvature validation, requiring at least eight
running-variable strata per side with at least ten observations each. The
catalogue omits 90 larger settings whose population support cannot meet that
requirement. The [exclusion inventory](spec-pr37-exclusions.md) lists those
settings and the restored groups. DGP parameters and original RNG IDs are
preserved. An automatically selected design can still fail in an unlucky
replication; the executor records that failure without redrawing data.

`literature` identifies source equations and settings, not a claim to recreate
the paper's complete estimator comparison. Some papers reuse identical shapes;
those rows must not be interpreted as independent evidence about design breadth.
Coefficient variants stay distinct. For example:

- Ludwig-Miller coefficients differ across papers. Branson's reported Ludwig
  effect conflicts with the canonical coefficient jump; that row is an adaptation.
- The Arai-Otsu-Seo printed covariate polynomial repeats an `x^5` term. Its named
  profile preserves the printed equation and records the issue. A CCFT variant
  is available separately.
- CCFT's covariate mean at zero contributes to its exact marginal RD target;
  it is not the same target as Kreiß-Rothe's zero-mean covariate design.
- Imbens-Wager Figures 1-2 compare weights and worst-case conditional MSE;
  they do not specify an outcome Monte Carlo DGP. Every outcome pairing is
  an extension. Their fixed random score population stays fixed across
  replications. `n_mode="pretrim"` preserves the source's pre-trimming draw count;
  `n_mode="retained"` is a conditional-distribution adaptation.
- Eckles et al.'s binomial `trials=K` gives **K+1 theoretical locations**, not K.
  Working noise models used by the NIR estimator are not extra DGPs.

## Support and variance sweeps

```r
support_spec <- SPEC[SPEC$suite == "support", , drop = FALSE]
variance_spec <- SPEC[SPEC$suite == "variance", , drop = FALSE]
literature_spec <- SPEC[SPEC$origin == "literature" &
                        SPEC$validity == "standard", , drop = FALSE]
```

SPEC's support scenarios use **16**, 20, 30, 50, 100, or 200 total population
locations, crossing sample size with linear and spline means. The ten-location
gap sweeps and the 9--11-location cutoff-atom sweeps are omitted because they
cannot provide eight strata on each side. The generator still accepts these
and other custom settings. Balanced sampling rounds expected cell counts;
rare locations can still be empty. The returned sample diagnostics always
measure realized support.

SPEC's variance sweeps use continuous running-variable support and
population-normalized side jumps in both directions, cutoff spikes, and cutoff
dips, with max/min variance ratios of 1 and 10. Their ten-location counterparts
are omitted because they cannot pass automatic curvature validation.
The extension generator accepts any finite variance ratio at least 1.
Normalization uses the known population distribution rather than the realized
sample, keeping average noise variance fixed. Degenerate choices with no mass
in a designated region cannot realize the requested ratio;
the generator reports the population variance and actual conditional variances.

Discrete-support targets are defined by the DGP's specified underlying response
functions at the cutoff. Sparse fixed support can leave the target only partially
identified under smoothness restrictions. This is distinct from fitting errors.
At least eight distinct locations per side are necessary for automatic curvature
validation; sufficient observations within strata are also needed. Custom
generators can still explore sparser settings, whose PLRD failures remain visible.

No DGP jitters cutoff atoms. PLRD preserves their exact coordinates and assigns
observations at the cutoff to the treated group. Internal
PLRD fold assignments are not returned by the package and are not reconstructed
by this harness.

## Return values and estimator adapters

Every generator returns `X`, `Y`, optional matrix `Z`, sharp treatment `W`,
optional vector `cluster`, `threshold`, exact scalar target `tau`, `oracle`,
and `metadata`. `cluster` is `NULL` for unclustered samples; otherwise it has
one nonmissing label per observation and is passed to both method adapters.
Numeric, character and factor cluster labels are supported. For ordinary
profiles `n` is the number of observations; trimming can reduce the returned
length. Noise arguments ending in `_sd` mean SD; `_variance` means variance.

The executor strips `tau` and `oracle` before calling methods. Current PLRD is
unadjusted because it has no covariate argument; `W` is treatment, not covariates.
Neither method adjusts for auxiliary covariates. Both forward the supplied
cluster IDs: PLRD uses `clusters`, and LLR uses `cluster` with `vce="hc0"`.
Successful PLRD fits report whether clusters were returned by the package and
record its working correlation `rho` when available. No oracle smoothness or
variance is supplied to the estimators. Repeated running-variable values alone
do not define clusters.

Custom adapters accept `(d, level, seed)` and return:

```r
list(estimate = ..., lower = ..., upper = ..., diagnostics = list())
```

Set `attr(adapter, "package")` for optional dependency checks. The confidence
level is translated to PLRD's `alpha=level` and rdrobust's percentage scale.
The executor fixes the level at .95. The PLRD adapter supplies a reproducible
per-replication sample-split seed and the SPEC row's `plrd_diff_curvatures` choice;
it does not change spline or support settings.

`run_stress()` returns `raw`, `spec`, and `metadata`. `raw` has exactly one row
per attempted scenario/replication/method, with estimates, bounds, truth, timing,
a `clustered` flag,
warnings/messages/errors, and status (`ok`, `generation_error`, `fit_error`,
`invalid_result`). List-columns contain sample diagnostics, compact DGP metadata,
and method diagnostics. Support counts/distances and cutoff mass are recorded;
sample diagnostics include total and side-specific cluster counts. Method
diagnostics state whether inference is cluster-robust and include
selected-window support when available and PLRD's
weight concentration, SE, bias bound, and curvature decision.

RNG uses L'Ecuyer scenario streams and replication substreams. Data generation
is independent of method order or selection. Each method starts from the same
saved post-generation RNG state; the caller's RNG state is restored. Retain
the saved SPEC and manifest to replay a run across catalogue revisions.

`summarize_stress()` returns one row per scenario:

- `plrd_coverage` and `llr_coverage`: fractions of each method's successful
  returned intervals covering the true treatment effect.
- `mse_ratio`: mean squared estimation error for PLRD divided by that for LLR,
  evaluated on the same replications where both methods succeeded. A value below
  one favors PLRD. This is an MSE ratio, without square roots.
- `attempted`, `plrd_successful`, `llr_successful`, and `paired_n` make failure
  denominators explicit. The ratio is `NA` when no paired results exist or the
  paired LLR MSE is zero. Missing fits are retained in `raw`.
- `clustered` identifies clustered samples. `plrd_cluster_robust` reports whether
  all successful PLRD fits record cluster-robust inference. It is `NA` when no
  PLRD fit succeeds or the diagnostics do not establish the inference mode.

Valid unbounded intervals count as returned intervals; malformed results remain
visible as failures. Warnings alone do not discard a fit. Small pilot runs are
not evidence of nominal coverage.

Dependence scenarios are separately labeled. Frölich-Huber includes only the
balanced-covariate settings, where the RD jump equals the direct effect.

## Validation

```sh
Rscript tests/stress-test/check.R
```

The deterministic checks exercise every SPEC row at a bounded valid sample size,
exact PLRD pure-noise draws, analytic targets, ten-location support, cutoff atoms,
variance normalization at ratio 10, cluster-label validation and end-to-end
alignment, exact PLRD cluster-argument forwarding, the 200-replication default,
per-scenario curvature-choice routing, RNG replay, oracle separation,
and failure and summary accounting.
The core checks use mock adapters and require no optional packages. When rdrobust
is installed, an additional regression compares clustered LLR directly with its
cluster-robust conventional CI, checks factor cluster labels, and verifies that
unclustered LLR is unchanged.
Real-method pilot runs are separate; no test asserts stochastic coverage.
