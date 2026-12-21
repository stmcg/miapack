# miapack 0.3.0 (2026-12-21)

* Added the `mia_aipw` function which implements an augmented inverse probability weighted (AIPW) type estimator
* Added Wald confidence intervals for the AIPW approach to `get_CI`
* Fixed the printing of normal bootstrap confidence intervals

# miapack 0.2.0 (2026-08-20)

* Renamed the `mia` function to `mia_nice`
* Added the `mia_ice` function which implements an iterative conditional expectation (ICE) type estimator
* Changed default method in `get_CI` to the percentile method
* Fixed a bug in `get_CI` regarding the acceleration parameter in the BCa interval
* Added reference
* Added a `NEWS.md` file to track changes to the package.

# miapack 0.1.0 (2026-02-25)

* First version released on GitHub (https://github.com/stmcg/miapack) and CRAN
