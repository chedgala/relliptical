## Resubmission

`relliptical` 1.5.0 restores CRAN eligibility after the package was archived
on 2026-07-10 due to its dependency on archived package `FuzzyNumbers.Ext.2`.

* Removed `FuzzyNumbers.Ext.2`, `matrixcalc`, and unused `methods` from
  `Imports` (replaced with pure-R implementations).
* Moved `Ryacas` to `Suggests` with a C++ bracketed Brent root-finder fallback.
* Restored `dist = "Laplace"` support in `rtelliptical()` and `mvtelliptical()`.
* Refactored and optimized the C++ simulation and moment engines with streaming
  Welford accumulators, log-space numerical stability fixes, and a `testthat`
  edition 3 test suite (`MomTrunc` added to `Suggests` for cross-check tests).

## R CMD check results

### Win-Builder (`R-devel`)

`R Under development (unstable) (2026-12-27 r91164 ucrt)`, Windows Server 2022
x64, GCC 14.3.0 (`-std=gnu++20 -pedantic -O2 -Wall`), checked
`2026-12-29 14:37:13 UTC`:

0 errors | 0 warnings | 1 note

* `checking CRAN incoming feasibility ... NOTE`:
  * `New submission` / `Package was archived on CRAN` (restores eligibility
    after removing `FuzzyNumbers.Ext.2`).
  * Possibly misspelled words in `DESCRIPTION`: `Galarza`, `Lachos`, `Matos`,
    `Valeriano` (all are author surnames cited in `DESCRIPTION`).

### Local (`R-release`)

`R CMD check --as-cran --run-donttest` on Windows 11 x64 (R 4.5.0, Rtools45 /
GCC 14.3.0, `_R_CHECK_FORCE_SUGGESTS_=false` because optional `ggExtra` and
`Ryacas` were not installed locally):

0 errors | 0 warnings | 3 notes

* `New submission` / `Package was archived on CRAN`.
* `Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being installed.`
* `Skipping checking math rendering: package 'V8' unavailable.`
