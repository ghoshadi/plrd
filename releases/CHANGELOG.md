# Changelog
All notable changes to `plrd` are documented in this file. Versions follow
[semantic versioning](https://semver.org/).

## [0.1.0] - 2026-12-20
Changes relative to 0.0.1.

### Added
- Inference with clustered data through the new `clusters` and `rho` arguments.
- `print()` reports the sample size and the number of observations in the
  window, on each side of the threshold.
- The returned object includes the window (`window`, `n.window`), the p-values
  of the curvature pre-tests (`pretest.pvalue`, `spline.pvalue`) and `sigma.sq`.

### Changed
- The default window is the rdrobust bandwidth instead of the whole range of
  the running variable.
- The curvature bound and the noise variance are estimated within the window.
- A new pre-test decides whether the curvatures differ on the two sides of the
  threshold, unless `diff.curvatures` is supplied: a cubic test on the window,
  followed by a spline test if the cubic test does not reject. The default
  significance level changed from 0.001 to 0.01.
- The standard error is computed from out-of-fold residuals.
- Updated results of the simulations, WGAN experiments and real-data examples.
- If the cubic fit for the curvature bound fails on the default window, the
  whole range of the running variable is used, with a warning.

### Fixed
- The quadratic program for the weights is better scaled, which avoids the
  solver's "constraints are inconsistent" failures. If the solver still fails or
  stalls, it is attempted again in rescaled variables.
