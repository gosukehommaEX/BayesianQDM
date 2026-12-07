## Submission

This is a minor release, version 1.2.0. It adds the computation of the
operating characteristics without simulation for one continuous endpoint
and a time-to-event endpoint, a control variate for the simulation of two
continuous endpoints, exact marginal probabilities and raking for two
binary endpoints, the computation of the predictive probabilities of a
time-to-event endpoint by numerical integration, and the Monte Carlo
standard errors of simulated probabilities. The new computations are
chosen with new arguments; with the default arguments, the functions of
version 1.1.0 give the same results. The changes are listed in NEWS.md.

## Test environments

* Local: Windows 11, R 4.6.1
* win-builder: R-devel (2026-11-17 r90926)
* GitHub Actions: ubuntu-latest (R-devel, R-release and R-oldrel-1),
  windows-latest (R-release) and macos-latest (R-release)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.

## Notes

* The heavy computations (numerical integration, the numerical inversion of
  characteristic functions and Monte Carlo loops) are written in C++ with
  Rcpp.
* The examples, tests and vignettes use small numbers of simulated studies
  and Monte Carlo draws; the tests take about one and a half minutes in
  R CMD check on win-builder. Slower tests that compare the results with
  independent references are skipped on CRAN (skip_on_cran()) and run in
  the checks on GitHub Actions.
