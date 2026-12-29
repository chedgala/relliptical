# News for package relliptical

### relliptical 1.5.0 (2026-12-29)

* **Dependency cleanup (CRAN restoration):** Removed archived `FuzzyNumbers.Ext.2` (replaced with a pure-R decreasing-function validator supporting singular-at-zero DGFs), removed `matrixcalc` (replaced with a base-R symmetry and Cholesky positive-definiteness check), removed unused `methods` import, and moved `Ryacas` from `Imports` to `Suggests`. Added a `testthat` edition 3 suite.
* **Restored `dist = "Laplace"`:** Restored truncated multivariate Laplace support in both `rtelliptical()` and `mvtelliptical()` (which had been inadvertently omitted in 1.4.0).
* **Major C++ performance optimization:** Refactored `src/Functions.cpp` into modular files (`relliptical_internal.h`, `rng_samplers.cpp`, `moments_univariate.cpp`, `moments_multivariate.cpp`). Replaced the $O(p^3)$ per-sweep slice-Gibbs step with a zero-allocation $O(p^2)$ incremental update (with $O(p)$ identity and $O(1)$ univariate fast paths), switched to direct `R::unif_rand()`/`R::exp_rand()`, removed unused OpenMP flags from `Makevars*`, replaced Slash Brent inversion with an exact 3-region Data-Augmentation Gibbs sampler, replaced Contaminated Normal inversion with log-space convex Newton-Raphson, added a C++ bracketed Brent root-finder (`randomG_numeric()`) for custom `gFun`/`expr` without symbolic inverses, and replaced matrix allocations in `*moment()` with Welford online streaming accumulators.
* **Numerical stability & bug fixes:**
  * Fixed overflow/underflow risks in slice radii, `tgamma()` ratios (`lgamma()` used throughout), `CNmoment()` density weights (log-space logistic update), `Slashmoment()` conditional scale ratio (exact recurrence in log space), and univariate Normal/Student-t/Pearson VII/CN deep tails (continued-fraction Mills ratio and `log1mexp` tail probabilities).
  * Fixed missing `length(lower) == length(mu)` check in `mvtelliptical()`, `gFun(0) = Inf` / `gFun(quant) = 0` validation edge cases, and `lag * n` 32-bit overflow risk in nested sampling loops.
  * Mode-centered safe MCMC initialization and periodic residual refresh every 1024 sweeps.
  * Standardized R >= 4.2 scalar boolean checks (`&&`/`||`, `anyNA()`, `is.finite()`).
  * Guarded optional plotting packages (`ggplot2`, `ggExtra`, `gridExtra`) in examples and fixed the `valeriano2023moments` BibTeX key.

### relliptical 1.4.0 (2026-04)

* The dependency on the `Ryacas0` package was removed.

### relliptical 1.3.0 (2024-02-10)

* Functions `rtelliptical` and `mvtelliptical` were updated to support the truncated multivariate Laplace distribution.

### relliptical 1.2.0 (2022-05-25)

* Some packages were removed from suggests (DESCRIPTION file).

### relliptical 0.9.0 (2021-11-27)

* Functions `rtelliptical` and `mvtelliptical` were improved for the truncated multivariate Slash distribution.

### relliptical 0.1.0 (2021-09-15)

* Initial release.
