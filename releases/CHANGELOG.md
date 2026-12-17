# Changelog
All notable changes to `plrd` are documented in this file. Versions follow
[semantic versioning](https://semver.org/).

## [0.1.0] - 2026-12-17
Changes relative to 0.0.1.

### Added
- Inference with clustered data through the new `clusters` and `rho` arguments.
- A `coef()` method for `plrd` objects.
- New plot types (`"weights"` and `"combined"`), a curve-smoothness option and
  an optional annotation of the estimate in `plot()`, which now returns the
  plotted coordinates.

### Changed
- The default window is the rdrobust bandwidth instead of the whole range of
  the running variable.
- The curvature bound and the noise variance are estimated within the window.
- Whether the curvatures differ on the two sides of the threshold is decided
  by a data-driven pre-test unless `diff.curvatures` is supplied. The default
  significance level of this test is 0.01.
- The standard error is computed from out-of-fold residuals.
- Updated results of the simulations, WGAN experiments and real-data examples.

### Removed
- `get.Lipschitz.constant()`, `get.plusminus()` and `plrd.optim()` are no
  longer exported.

### Fixed
- Bugs in `IK_bandwidth()`.
