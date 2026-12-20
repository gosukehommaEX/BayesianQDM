# BayesianQDM 1.2.0

* With the default arguments, the results are those of version 1.1.0; the
  new computations below are chosen with the arguments `approach` and
  `method`.
* The operating characteristics of a design with one continuous endpoint can
  be computed without simulation: `design_continuous()` and
  `qdm_computation()` have a new argument `approach`, `"simulation"` (the
  default, as in version 1.1.0) or `"exact"`. With `"exact"`, each criterion
  is met when the difference between the locations of the distributions of
  the two group means exceeds a quantile of the distribution of the
  difference of the two t variables, so the probabilities are integrated
  over the sample means and standard deviations by Gauss-Hermite quadrature,
  with the treatment mean in closed form or by root finding (in C++).
  `qdm_oc()`, `qdm_compare()`, `qdm_calibrate()` and `qdm_find_n()` then
  give probabilities that are exact up to a small numerical error and do not
  depend on `nsim` or `seed`, so the thresholds and the sample size that
  they choose do not depend on the simulation either. `"exact"` cannot be
  combined with `method = "MC"`, except for a fixed control.
* `format()`, `print()` and `show_report()` of a continuous design state how
  the operating characteristics are computed, and `show_code()` writes
  `approach` when it is not the default.
* The operating characteristics of a time-to-event design with a posterior
  criterion can be computed without simulation as well: `design_tte()` has
  the argument `approach` (also set by `qdm_computation()`), `"simulation"`
  (the default, as in version 1.1.0) or `"exact"`. The observed time of a
  subject has a closed-form distribution for the enrollment, dropout and
  analysis time of `conduct_tte()`; given the numbers of events, each
  criterion is met when the total observed time of the treatment group lies
  beyond a bound (a Gamma or F quantile, or a root found with
  `psurvdiff()`), and the probabilities are computed from the characteristic
  functions of the total observed times by numerical inversion (in C++),
  with an analysis at an event integrated over the time of that event. All
  forms of the control group, both effect measures and analyses at a time or
  at an event are covered. Predictive criteria are simulated unless their
  predictive probabilities are computed by numerical integration (see
  below).
* `format()`, `print()` and `show_report()` of a time-to-event design with
  a conduct state how the operating characteristics are computed.
* For the milestone survival with a concurrent control group,
  `approach = "exact"` computes the operating characteristics without
  simulation as well, but the computation takes some seconds per scenario
  and pair of thresholds for 20 subjects per group and much longer with an
  analysis at an event. Given the numbers of events, each criterion is met
  on one side of a curve in the total observed times of the two groups (a
  line when the threshold is 0): the curve is found by root finding with
  `psurvdiff()` and interpolated by Chebyshev polynomials, and the total
  observed time of the control group is integrated against its density (from
  its characteristic function) by adaptive Gauss-Kronrod quadrature. The
  probabilities agree with an independent computation (to 1e-8 with an
  analysis after the enrollment and 1e-7 with one during it) and with
  simulation.
* For the hazard ratio with a concurrent control group, many pairs of
  thresholds evaluated together, as by `qdm_calibrate()`, are computed in
  the same way: the distribution of the total observed time of the
  treatment group and the density of that of the control group are
  tabulated once for all pairs, and only the integral over the control
  group is repeated for each pair (from 10 pairs, and from 50 pairs with an
  analysis at an event). For 30 subjects per group this is several times
  faster than computing each pair separately; the probabilities agree with
  those of one pair at a time to about 1e-11.
* The operating characteristics of a design with two continuous endpoints
  can be simulated with a control variate: `design_continuous2()` and
  `qdm_computation()` have a new argument `approach`, `"simulation"` (the
  default, as in version 1.1.0) or `"control_variate"`. With
  `"control_variate"`, the decision of each simulated study is also made
  with the posterior scale matrices fixed at their expected values under
  the scenario. The probabilities of the regions then depend only on the
  difference between the locations of the distributions of the two group
  means, which is normal, so the probabilities of these decisions are
  computed without simulation: the probabilities of the regions are
  tabulated on a 65 x 65 grid of the standardized difference and
  interpolated bilinearly, and the probabilities that the interpolated
  values meet the criteria are integrated over the normal distribution (in
  C++). `qdm_oc()`, `qdm_compare()`, `qdm_calibrate()` and `qdm_find_n()`
  give these probabilities plus the mean differences between the decisions
  of the simulated studies and those of the control variate, with the
  standard errors of the mean differences in the attribute `se`. In the
  settings of Tables 4 and S3 of Yamaguchi et al. (submitted), the variance
  per simulated study was 2 to over 100 times smaller than that of the
  simulation alone (median 4 to 43 across the decisions and rules), so the
  same accuracy needs far fewer simulated studies. With the same `seed`,
  the simulated studies are those of `"simulation"`. `format()`,
  `print()` and `show_report()` state the approach, and `show_code()`
  writes it when it is not the default.
* When the operating characteristics are simulated, `qdm_oc()`,
  `qdm_compare()`, `qdm_calibrate()` and `qdm_find_n()` give the Monte
  Carlo standard errors `sqrt(p (1 - p) / nsim)` of the probabilities in
  the attribute `se` (and the number of simulated studies in the attribute
  `nsim`), and `print()` and `show_report()` state the largest one. The
  columns of the results are unchanged. For two binary endpoints with a
  posterior criterion, the probabilities of the regions are Monte Carlo
  estimates whose error is not part of the standard error (no standard
  error is given with enumerated outcomes), as `print()` notes.
* For two binary endpoints with `method = "raking"` (see the next item),
  posterior probabilities of events on one endpoint, which are all the
  probabilities of the criteria with `rule = "and"` or `rule = "or"` (and
  unions of regions such as `1:3` with `rule = "joint"`), are computed
  exactly from the Beta marginal distributions of the Dirichlet posterior
  distributions with `pbetadiff()`, instead of from `nMC` Monte Carlo draws.
  With enumerated outcomes, the operating characteristics of these designs
  are then exact, so they no longer depend on `nMC` or `seed`, and they
  differ from those of version 1.1.0 by less than its Monte Carlo error. The
  probabilities of the nine regions that `qdm_decide()` reports remain Monte
  Carlo estimates (raked to these exact probabilities; see the next item).
* For two binary endpoints, `design_binary2()` and `qdm_computation()` have
  a new argument `method`. `"MC"` (the default) keeps the proportions of the
  draws of version 1.1.0. With `"raking"`, the other posterior probabilities
  of unions of regions (`rule = "joint"`) are Monte Carlo estimates raked to
  the exact probabilities of the events on each endpoint. Half a draw times
  the product of the exact probabilities of the categories of the two
  endpoints is added to the count of each of the nine regions, and the
  counts are scaled in turn over the regions of each category of endpoint 1
  and of endpoint 2 (iterative proportional fitting, in C++) until their
  sums equal the exact probabilities. The draws are the same as before; near
  the thresholds of case study 1 of Yamaguchi et al. (submitted), the error
  of the estimates is about a third of that of the proportions of the draws,
  so the same accuracy needs about one sixth to one twelfth of the draws.
  The probabilities of the nine regions that `qdm_decide()` reports then
  agree with the exact probabilities of events on one endpoint. `format()`,
  `print()` and `show_report()` state the method.
* `qdm_calibrate()` has a new argument `refine`. With `refine = TRUE`, each
  threshold chosen from `grid` is refined by bisection between it and the
  candidate before it, to within 1e-8, so that it is the smallest threshold
  whose probability is at most the target. This needs probabilities
  computed without simulation for one continuous endpoint or a
  time-to-event endpoint (`approach = "exact"`), which change continuously
  with the threshold; `curve` stays on the grid.
* The posterior predictive probabilities of a time-to-event design can be
  computed without simulation: `design_tte()` and `qdm_computation()` have
  a new argument `method`, `"MC"` (the default, as in version 1.1.0;
  simulation of `nMC` future studies) or `"NI"` (numerical integration).
  Given the hazards, the probability that the estimate of the effect in the
  future study exceeds `theta_null` is computed by the engine of
  `approach = "exact"` (the criterion on the plug-in estimates is a
  posterior criterion with the posterior mean in place of the quantile),
  tabulated on an adaptive grid of the log hazards, interpolated by cubic
  splines and integrated over the posterior distributions of the hazards
  (in C++). With a concurrent control group, the estimates of the two
  groups of the future study are independent under the posterior
  predictive distribution when it is analyzed at a calendar time, so the
  predictive probability is a one-dimensional integral of their
  distribution functions. The probabilities agree with closed forms
  (complete follow-up) to about 1e-8 and with an independent computation
  to about 3e-7, are the limit of the Monte Carlo estimates as `nMC` goes
  to infinity, and are computed for all simulated studies at once. With a
  control group in the future study (concurrent, external or hypothetical
  control), `method = "NI"` needs an analysis of the future study at a
  calendar time.
* With `method = "NI"` and a fixed, external or hypothetical control, the
  operating characteristics of a predictive criterion can also be computed
  without simulation (`approach = "exact"`): given the number of events of
  the treatment group, the predictive probability is monotone in its total
  observed time, so each criterion is met beyond a bound found by root
  finding, and the probabilities are computed as for a posterior criterion.
  For the example of the time-to-event vignette (30 subjects and 60 future
  subjects), six scenarios take a few seconds.
* `format()`, `print()` and `show_report()` of a time-to-event design with
  a predictive criterion state `method`, and `show_code()` writes it when it
  is not the default.
* The engine of `approach = "exact"` for a time-to-event endpoint is more
  robust at small hazards: with dropout, the observed time of a subject is
  followed until the dropout hazard of the last piece makes the rest
  negligible (an analysis at an event with a small event hazard could stop
  the series too early), and the support of each subject starts where its
  sub-densities start. The results of the tests and of the independent
  references are unchanged.
* `criterion_posterior()` and `criterion_predictive()` have a new argument
  `interval` to state the criteria by credible intervals of the treatment
  effect (prediction intervals of the future effect for a predictive
  criterion): `NULL` (the default, the criteria stated by probabilities as
  before), `"one-sided"` or `"two-sided"` (equal-tailed). `gamma_go` and
  `gamma_nogo` are then the levels of the intervals of the Go and NoGo
  criteria: Go if the lower limit of the interval of level `gamma_go` is at
  least the target value, NoGo if the upper limit of the interval of level
  `gamma_nogo` is at most the minimum acceptable value (the other limits for
  `direction = "less"`). These criteria are the posterior (predictive)
  probability criteria with the thresholds `gamma_go` and `gamma_nogo` for
  one-sided intervals, and `(1 + gamma_go) / 2` and `(1 + gamma_nogo) / 2`
  for two-sided intervals, so the levels are converted to these thresholds
  and the decisions, the operating characteristics, `qdm_boundary()`,
  `qdm_calibrate()` and `qdm_find_n()` are those of the equivalent
  probability criteria. For two endpoints, the intervals are those of the
  marginal distributions, so `interval` needs `rule = "and"` or `"or"`.
  Highest posterior density intervals are not available, as they are not
  equivalent to probability thresholds.
* For a criterion stated by intervals, `qdm_decide()` also gives the limits
  of the intervals (`limit_go` and `limit_nogo`), found by root finding on
  the probabilities of the decision with its random numbers, so that a
  criterion is met if and only if its limit is beyond its threshold.
  `print()`, `format()`, `plot()`, `as.data.frame()`, `show_report()` and
  `show_code()` state the criteria by the intervals and give the equivalent
  probabilities. `qdm_calibrate()` chooses the thresholds as probability
  thresholds (the levels of one-sided intervals); a chosen threshold of at
  most 0.5 has no two-sided interval, so the calibrated design is then
  stated by one-sided intervals, with a warning.
* `plot()` of operating characteristics has a new argument `type` to choose
  the plot: `NULL` (the default: the curves of one endpoint and the heat
  maps per decision of two endpoints, as before), `"curves"`, `"heatmap"`,
  `"overlay"` (the same as `overlay = TRUE`, which is kept) or `"bars"`.
  With `type = "bars"`, each scenario has a panel with a bar for the
  probability of each decision, written at the end of the bar unless
  `cell_values = FALSE`; for two endpoints, the panels are arranged by the
  effects on endpoint 1 in the columns and on endpoint 2 in the rows, as in
  the heat maps, and for one endpoint in increasing order of the effect.
  With the new arguments `percent = TRUE` and `horizontal = FALSE`, the
  bars show percentages and are drawn vertically. `overlay = TRUE` and
  `cell_values = FALSE` with the curves of one endpoint give new error
  messages that name the types of plot.

# BayesianQDM 1.1.0

* A design can be built step by step, for example with the native pipe
  `|>` of R. `qdm_endpoint()` starts a design specification for an
  endpoint, and `qdm_sample_size()`, `qdm_prior()`, `qdm_criterion()`,
  `qdm_external()`, `qdm_control()`, `qdm_tte()` and `qdm_computation()` set
  the arguments of the `design_*()` function of the endpoint. `qdm_build()`
  creates the design with that function, so the design and the error
  messages are the same as when the function is called directly.
  `qdm_decide()`, `qdm_oc()`, `qdm_compare()`, `qdm_calibrate()`,
  `qdm_find_n()`, `qdm_boundary()` and `qdm_scenarios()` accept a
  specification in place of a design and build it, and `show_report()` and
  `show_code()` accept it as well. Apart from the default `grid` of
  `qdm_calibrate()` and the legends of the plots of its results (see
  below), the functions of version 1.0.1 give the same results.
* `show_report()` writes a design or a design specification, or a result of
  `qdm_oc()`, `qdm_calibrate()`, `qdm_find_n()`, `qdm_boundary()` or
  `qdm_decide()`, as a report in HTML or plain text: the study design, the
  statistical model and the prior distributions, the decision criteria with
  their formulas in LaTeX, the computation of the probabilities and the
  result, as a draft of the corresponding sections of a study protocol. It
  can end a pipe.
* The design steps also accept a design created by a `design_*()`
  function: it is converted to the specification that builds it, so that
  one part of a design can be changed, for example
  `design_binary(...) |> qdm_sample_size(n_t = 20, n_c = 20)`. `qdm_build()`
  returns a design given to it unchanged.
* `qdm_scenarios()` creates the data frame of scenarios with the columns
  that a design needs, from the values of the columns or from the treatment
  effects (`theta`); `theta = "thresholds"` gives the scenarios of no
  effect, the minimum acceptable value and the target value.
* `qdm_compare()` computes the operating characteristics of several designs
  under the same scenarios in one table, with `print()` and `plot()`
  methods.
* `qdm_find_n()` finds the smallest candidate sample size for which the
  probabilities of meeting the Go criterion under one scenario and the NoGo
  criterion under another are at most given targets, with the thresholds
  fixed (the counterpart of `qdm_calibrate()`). Because the probabilities
  of a binary endpoint are not monotone in the sample size, it also gives
  the smallest candidate from which all larger candidates meet the targets.
  The result has `format()`, `print()`, `plot()` and `as.data.frame()`
  methods and is reported by `show_report()`.
* `plot()` of a result of `qdm_decide()` shows the posterior density of the
  treatment effect with the Go and NoGo regions (one endpoint, posterior
  criterion), the predictive probabilities with their thresholds (one
  endpoint, predictive criterion), or the probabilities of the regions of
  two endpoints.
* `as.data.frame()` converts a result of `qdm_decide()`, `qdm_calibrate()`
  or `qdm_find_n()` to a data frame with one row, so that results can be
  combined with `rbind()`.
* The legends of the plots of the results of `qdm_calibrate()` and
  `qdm_find_n()` read "False Go (Go criterion met when Go would be wrong)"
  and "False NoGo (NoGo criterion met when NoGo would be wrong)" instead of
  naming the arguments `scenario_go` and `scenario_nogo`, the scenarios
  under which a Go and a NoGo decision would be wrong. The reports of
  `show_report()` label the two scenarios "Go would be wrong" and "NoGo
  would be wrong".
* `show_code()` writes the R code that creates a design, as a pipe of the
  design steps or as a call of the `design_*()` function, and
  `show_report(code = TRUE)` adds it to the end of a report.
* The default `grid` of `qdm_calibrate()` is `(1:99) / 100`, so that the
  chosen thresholds are the numbers written with two decimals (for example
  0.7, where `seq(0.01, 0.99, by = 0.01)` gave 0.7000000000000001), as
  `show_code()` writes them.
* The validation also computes Supplemental Tables 3 and 4 of Kang et al.
  (2026), which compare sample sizes, with `qdm_compare()`.
* New vignettes: `vignette("pipe")` shows designs and analyses built with
  the pipe and the reports of `show_report()`, and `vignette("planning")`
  shows the scenarios, the comparison of designs, the search for the sample
  size, tables of results, the plot of a decision and the R code of a
  design.
* The package depends on R (>= 4.1.0), the first version with the native
  pipe, which the examples and the vignettes use.

# BayesianQDM 1.0.1

* The C++ code for two continuous endpoints no longer calls `std::sort()` on
  a fixed-size array, for which GCC 16 gave a compiler warning
  (`-Warray-bounds`) during installation. The results are unchanged.

# BayesianQDM 1.0.0

This version is a redesign of the package and is not backward compatible with
version 0.1.0. A study is described by small specification objects (priors,
data, external data, hypothetical controls and decision criteria) that are
combined into a design, and three functions work with any design:
`qdm_decide()`, `qdm_oc()` and `qdm_calibrate()`. `qdm_boundary()` shows the
observed data that lead to each decision. Formulas and numerical
methods that were wrong in version 0.1.0 have been corrected (see below), so
some results differ from those of version 0.1.0. `vignette("migration")`
shows how to translate code written for version 0.1.0.

## Correspondence with version 0.1.0

| Version 0.1.0 | Version 1.0.0 |
|---|---|
| `pbayespostpred1bin()`, `pbayespostpred1cont()`, `pbayespostpred2bin()`, `pbayespostpred2cont()` | `qdm_decide()` with a design and observed data |
| `pbayesdecisionprob1bin()`, `pbayesdecisionprob1cont()`, `pbayesdecisionprob2bin()`, `pbayesdecisionprob2cont()` | `qdm_oc()` |
| `getgamma1bin()`, `getgamma1cont()`, `getgamma2bin()`, `getgamma2cont()` | `qdm_calibrate()` |
| Arguments `prob`, `design`, `prior`, `CalcMethod`, `theta_*`, `gamma_*`, `a_*`, `b_*`, `kappa0_*` and similar | Arguments of `criterion_*()`, `prior_*()` and `design_*()` |
| Arguments `ne_*`, `ye_*`, `alpha0e_*`, `bar_ye_*`, `se_*` | `borrow(data_*(...), a0)` |
| Arguments `z`, `z00` to `z11`, `mu0_c`, `r` | `hypothetical()` |
| `ptdiff_NI()`, `ptdiff_MC()`, `ptdiff_MM()` | `ptdiff()` with `method = "NI"`, `"MC"` or `"MM"` |
| `pbetadiff()`, `pbetabinomdiff()` | Same names, with the arguments ordered by group |
| `getjointbin()` | `cellprob_binary2()` |
| `allmultinom()` | Internal function |
| `rdirichlet()` | Same name |
| `print()` and `plot()` methods for eight classes | Methods for `qdm_decision`, `qdm_oc`, `qdm_calibration`, `qdm_boundary`, `qdm_design` and the specification objects |

## Documentation, validation and computation

* Seven vignettes: an overview, one for each type of endpoint, and a guide
  to migrating from version 0.1.0.
* `inst/validation/` contains scripts that compare the package with
  published and submitted results (Kang et al., 2026; Huang, Talukder, Han
  and Kuan, 2019; Huang et al., submitted; Yamaguchi, Homma, Takeda and
  Maruo, submitted; Yamaguchi et al., submitted), and
  `inst/validation/results/summary.md` reports the comparisons, with a
  registered reason for every difference beyond rounding, including the
  results that are not reproduced.
* The numerical integration and the Monte Carlo loops are written in C++
  with Rcpp.

## Specification functions

* Priors: `prior_beta()`, `prior_dirichlet()`, `prior_nix()`, `prior_niw()`,
  `prior_gamma()` and `prior_vague()`.
* Data summaries: `data_binary()`, `data_continuous()`, `data_binary2()`,
  `data_continuous2()` and `data_tte()`.
* Conduct of a study with a time-to-event endpoint (enrollment, dropout and
  time of the analysis): `conduct_tte()`.
* External data with a power prior weight from 0 to 1: `borrow()`.
* Hypothetical control for uncontrolled studies: `hypothetical()`.
* Decision criteria: `criterion_posterior()` and `criterion_predictive()`.
  For all endpoints, the Go criterion is that the probability of the Go
  region is at least `gamma_go` and the NoGo criterion is that the
  probability of the NoGo region is at least `gamma_nogo`.
* `criterion_posterior()` and `criterion_predictive()` have the argument
  `direction`. With `direction = "greater"` (the default), larger effects
  are favorable, as in version 0.1.0. With `direction = "less"`, smaller
  effects are favorable, for example for the rate of an adverse event or a
  hazard ratio: the Go region is that the effect is below `theta_tv` (or,
  for the predictive criterion, that the future effect is below
  `theta_null`), the NoGo region is that it is at least `theta_mav` (at
  least `theta_null` for the predictive criterion), and
  `theta_tv` must be smaller than `theta_mav`. For two endpoints, the
  direction can be set for each endpoint, for example an efficacy endpoint
  and a safety endpoint.
* `qdm_regions()` shows the numbering of the regions for two endpoints.

## Designs and operations: one binary endpoint

* `design_binary()` specifies a study with one binary endpoint: sample sizes,
  Beta priors, external data for either group (`borrow()`), and a concurrent,
  external-only (`n_c = 0` with `external_c`) or hypothetical (`n_c = 0` with
  `hypothetical_c`) control group.
* `qdm_decide()` computes the probabilities of the Go and NoGo regions for
  observed data and returns the decision: Go, NoGo, Gray, or Miss (both
  criteria met).
* `qdm_oc()` computes the probabilities of the four decisions under
  scenarios for the true response rates by exact enumeration of the
  outcomes. Miss decisions are reported in their own column with a warning;
  the arguments `error_if_Miss` and `Gray_inc_Miss` of version 0.1.0 are
  removed.
* `qdm_calibrate()` chooses `gamma_go` and `gamma_nogo` as the smallest grid
  values for which the probabilities that the Go criterion is met under one
  scenario and that the NoGo criterion is met under another are at most
  their targets (version 0.1.0 required them to be less than the targets),
  and returns the design with these thresholds and its decision
  probabilities.
* `print()` methods for designs, decisions, operating characteristics and
  calibrations, and `plot()` methods (ggplot2) for operating characteristics
  and calibrations. Without a concurrent control group, the thresholds in
  the plot of operating characteristics are shifted by the mean of the
  distribution of the control group.
* Probabilities are no longer set to 0 below `.Machine$double.eps^0.25`. A
  probability that is below a threshold by less than 1e-10 is treated as
  equal to the threshold, so that exact ties are not decided by rounding
  errors.

## Designs and operations: one continuous endpoint

* `design_continuous()` specifies a study with one normally distributed
  endpoint: sample sizes, Normal-Inverse-chi-squared (`prior_nix()`) or vague
  (`prior_vague()`) priors, external data for either group (`borrow()`), a
  concurrent, external-only or hypothetical control group, and the method
  used to compute the probabilities (`"NI"`, `"MM"` or `"MC"`).
* External data enter through the conjugate representation of the power
  prior. With the vague prior, the posterior distribution of the mean has
  `a0 * n_e + n - 1` degrees of freedom, and the posterior scale uses the
  same denominator (version 0.1.0 used `a0 * n_e + n`, so the posterior did
  not reduce to the one without external data as `a0` tends to 0).
* The posterior predictive distribution of the mean of `m` future subjects
  is `t(nu_n, mu_n, sigma_n^2 * (1 / kappa_n + 1 / m))`. Version 0.1.0 used
  the squared scale `sigma_n^2 * (1 + 1 / kappa_n) / m`, which treats the `m`
  future subjects as independent draws from the predictive distribution of
  one subject and understates the uncertainty for `m` of 2 or more.
* A hypothetical control (`hypothetical(mean = mu0c, r = r)`) gives the
  control mean the distribution `t(nu_nt, mu0c, r * sigma_nt^2 / kappa_nt)`
  (Kang et al., 2026, Section 4.2.4). For the predictive criterion its
  squared scale is `r * sigma_nt^2 * (1 / kappa_nt + 1 / m_c)`.
* `qdm_oc()` and `qdm_calibrate()` simulate the sample means and standard
  deviations of `nsim` studies, with the same random numbers for all
  scenarios. With `method = "MC"`, the probabilities of the Go and NoGo
  regions are estimated from the same draws, so that they add up to 1 for
  the predictive criterion.
* `qdm_decide()` has a `seed` argument for designs with `method = "MC"`.

## Designs and operations: two binary endpoints

* `design_binary2()` specifies a study with two binary endpoints: sample
  sizes, Dirichlet priors for the probabilities of the four combinations of
  responses (`prior_dirichlet()`), external data for either group
  (`borrow(data_binary2(...), a0)`), a concurrent, external-only or
  hypothetical control group, the number of Monte Carlo draws `nMC`, and
  whether the operating characteristics are computed by enumerating all
  outcomes (`enumerate = TRUE`, the default) or by simulation.
* For two endpoints, `criterion_posterior()` and `criterion_predictive()`
  have the argument `rule`. With `rule = "joint"` (the default), the
  criteria are on the probabilities of unions of regions (`go_regions` and
  `nogo_regions`, numbered as in `qdm_regions()`). With `rule = "and"` or
  `rule = "or"`, the criteria are on each endpoint separately (the
  probability that the effect exceeds its TV, or is at most its MAV), with
  one threshold for both endpoints or one per endpoint.
* The posterior predictive probabilities of the regions are computed
  exactly from the joint distribution of the numbers of future responders
  on the two endpoints (Dirichlet-multinomial distribution) instead of by
  Monte Carlo simulation. A future effect equal to the null value is not
  counted as larger; version 0.1.0 compared differences of rounded
  proportions, so some exact ties were counted as larger.
* The posterior probabilities of the regions are estimated with `nMC`
  draws (default 10000) from the Dirichlet posterior distributions, computed
  in C++. The probabilities of all regions, and of the Go and NoGo regions,
  are estimated from the same draws, and `qdm_decide()` reports all of them.
  `qdm_decide()`, `qdm_oc()` and `qdm_calibrate()` take `seed` for these
  draws.
* `qdm_oc()` takes scenarios with the columns `pi_t1`, `pi_t2`, `rho_t`,
  `pi_c1`, `pi_c2` and `rho_c`. With enumeration, the region probabilities
  are computed once for every pair of treatment and control outcomes, with
  the same Monte Carlo draws for all pairs, and weighted by the multinomial
  probabilities under each scenario. With simulation, all scenarios use the
  same uniform random numbers. Enumeration is limited to 1e7 pairs of
  outcomes (for example, 24 subjects in each group). A scenario whose
  correlation is outside the feasible range for its response rates is not
  evaluable: its probabilities are `NA` with a warning (version 0.1.0
  stopped with an error in its Monte Carlo path). `qdm_calibrate()` requires
  feasible scenarios.
* `plot()` of operating characteristics for two endpoints draws a heat map
  of the probability of each decision over the effects on the two endpoints
  and marks scenarios that are not evaluable with "NE".

## Designs and operations: two continuous endpoints

* `design_continuous2()` specifies a study with two continuous endpoints:
  sample sizes, Normal-Inverse-Wishart (`prior_niw()`) or vague
  (`prior_vague()`) priors, external data for either group
  (`borrow(data_continuous2(...), a0)`), a concurrent, external-only or
  hypothetical (`hypothetical(mean = c(m1, m2), r = r)`) control group, the
  decision criterion for two endpoints (with `rule` as for two binary
  endpoints), and the method used to compute the probabilities (`"MM"` or
  `"MC"`).
* The posterior parameters are updated with the external data (power prior)
  and then with the current data; the vague prior corresponds to
  `kappa0 = 0`, `nu0 = -1` and `Lambda0 = 0`.
* The posterior predictive distribution of the mean of `m` future subjects
  has the scale matrix `(1 / kappa_n + 1 / m) * Lambda_n / (nu_n - 1)`.
  Version 0.1.0 used `(1 + kappa_n) / kappa_n * Lambda_n / (nu_n - 1) / m`,
  which treats the `m` future subjects as independent draws from the
  predictive distribution of one subject.
* With `method = "MM"`, the moment-matching approximation of the difference
  of two bivariate t distributions is used, and its rectangle probabilities
  are computed by numerical integration in C++ for real degrees of freedom
  (version 0.1.0 rounded the degrees of freedom to an integer for
  `mvtnorm::pmvt()`). With `method = "MC"`, the probabilities of all
  regions are estimated from the same draws, and every simulated study uses
  its own draws (version 0.1.0 used the same draws for all simulated
  studies, so the Monte Carlo error did not average out).
* `qdm_oc()` takes scenarios with the columns `mu_t1`, `mu_t2`, `sd_t1`,
  `sd_t2`, `rho_t`, `mu_c1`, `mu_c2`, `sd_c1`, `sd_c2` and `rho_c`, and
  simulates the sample means and the sums of squares and cross-products
  (Bartlett decomposition of the Wishart distribution) of `nsim` studies
  with the same random numbers for all scenarios.

## Fixed control

* All design functions have the argument `fixed_c` for a single-arm study
  compared with a known value of the control parameter (a response rate, a
  mean, a milestone survival probability, or a median survival time for
  the hazard ratio; one value per endpoint for two endpoints). It requires
  `n_c = 0` and `prior_c = NULL`. The effect is the treatment parameter
  minus the fixed value (for the hazard ratio, the treatment hazard divided
  by the control hazard `log(2) / fixed_c`), so the probabilities depend
  only on the posterior distribution of the treatment group: Beta
  probabilities (one binary endpoint), t probabilities (one continuous
  endpoint), probabilities of the bivariate t distribution by numerical
  integration for any degrees of freedom (two continuous endpoints), Monte
  Carlo draws from the Dirichlet posterior (posterior probabilities for two
  binary endpoints), Gamma probabilities (posterior probabilities for a
  time-to-event endpoint), and exact predictive probabilities for binary
  endpoints, in which a future proportion equal to the fixed value plus the
  null value is not counted as larger. The argument `method` is not used
  for continuous endpoints.
* Without a concurrent control group, the thresholds in the plot of
  operating characteristics are shifted by the fixed value.

## Designs and operations: one time-to-event endpoint

* `design_tte()` specifies a study with one time-to-event endpoint evaluated
  by the survival probability at a milestone time or by the hazard ratio
  (see below): exponential event times with Gamma priors on the hazards
  (`prior_gamma()`), data summarized by the number of events and the total
  observed time (`data_tte()`), external data for either group through a
  power prior, and a concurrent, external-only, hypothetical or fixed
  control group. With the milestone survival, the effect is the difference
  of the milestone survival probabilities.
* Posterior probabilities are computed by numerical integration over the
  control hazard (`psurvdiff()`), or exactly for a fixed control.
  Posterior predictive probabilities are estimated by simulating `nMC`
  future studies conducted as specified by `conduct_future`, with hazards
  drawn from the posterior distributions; the milestone survival of each
  group in the future study is estimated at the posterior mean of the
  hazard given the future data and the prior of the group.
* `qdm_oc()` and `qdm_calibrate()` simulate `nsim` studies with piecewise
  uniform enrollment, piecewise exponential dropout and an analysis at a
  calendar time or at a given number of events among all subjects of the
  study (`conduct_tte()`), under scenarios given by the median survival
  times (`median_t`, `median_c`), with the same random numbers for all
  scenarios.
* With `effect = "hazard_ratio"`, the effect is the hazard ratio
  `lambda_t / lambda_c` (Huang, Talukder, Han and Kuan, 2019), usually with
  `direction = "less"` in the criterion. The posterior distribution of the
  hazard ratio is a scaled F distribution, so posterior probabilities are
  exact (`phazardratio()`); a fixed control is given by its median survival
  time. Posterior predictive probabilities compare the ratio of the
  estimated hazards of the future study with `theta_null`.
* `inst/validation/` reproduces the probabilities of a Go decision in
  Table 1 of Huang et al. (2019) (a randomized study analyzed at a given
  number of events) with the hazard ratio and the posterior criterion.

## Decision boundaries

* `qdm_boundary()` returns the intervals of an observed quantity that lead
  to Go, NoGo, Gray and Miss decisions, for each value of a second quantity:
  the number of treatment responders for each number of control responders
  (one binary endpoint with a concurrent control group) or for each sample
  size (without one), the observed treatment mean for each standard
  deviation or sample size (one continuous endpoint), the observed
  treatment mean of endpoint 2 for each observed mean of endpoint 1 (two
  continuous endpoints), and the number of events for each total observed
  time (time-to-event endpoint). The intervals are also given as observed
  response rates or milestone survival probabilities and as observed
  treatment effects (differences from the control group or the fixed
  control value, or observed hazard ratios). Two binary endpoints are not
  supported.
* For observed means, the ends of the intervals are located by bisection
  between the values of a grid, so they are exact up to the accuracy of the
  probabilities, provided that a criterion changes at most once between
  neighboring grid values and not beyond the grid. Decisions that change
  twice, as with conjugate priors far from the observed data, give several
  intervals.
* The `print()` method shows the intervals as tables with one row per
  condition and one column per decision, for example the numbers of
  responders out of 20 that lead to Go (`10-20`), the corresponding observed
  response rates (`50.0% to 100.0%`) and the observed differences from a
  fixed control rate of 0.2 (`0.3 to 0.8`). The `plot()` method draws the
  regions of the decisions with the boundary values written on them
  (`labels`, `label_size`), and for one binary endpoint with a concurrent
  control group a secondary axis with the observed response rate of the
  treatment group.

## Plots

* The `plot()` methods for operating characteristics, calibrations and
  decision boundaries return ggplot2 objects, which can be changed further
  by adding ggplot2 functions such as `labs()` and `theme()`. In all three
  plots, arguments set the colors of the decisions (`col_go`, `col_nogo`,
  `col_gray` and `col_miss`, green, red, gray and orange by default; the
  calibration plot uses `col_go` and `col_nogo`), the base font size
  (`base_size`, 11 by default instead of 28 in version 0.1.0) and the
  position of the legend (`legend_position`). The plots of operating
  characteristics and calibrations also take the width of the lines
  (`linewidth`), and the plots of operating characteristics and decision
  boundaries the size of the text drawn in the plot (`label_size`); the
  plot of operating characteristics also takes the size of the points
  (`point_size`).
  Other arguments are ignored with a warning.
* The heat maps of two endpoints shade each panel from white (probability 0)
  to the color of its decision (probability 1); their colors are set by the
  color arguments. They have no legend, since each cell shows its
  probability (unless `cell_values = FALSE`). Scenarios that are not
  evaluable are white and marked "NE".
* `plot()` of operating characteristics for two endpoints has the argument
  `overlay`, which replaces `which = "overlay"` of version 0.1.0. With
  `overlay = TRUE`, a single heat map shows in each cell the decision with
  the highest probability, shaded in five steps of that probability, with
  legends for the decisions and the steps (Yamaguchi et al., submitted,
  Figure 2). `cell_values = FALSE` leaves out the probabilities written in
  the cells of either heat map.

## Distribution functions

* `pbetadiff()` has the argument order `(q, a_t, b_t, a_c, b_c)`. The range
  of integration is restricted to the support and split at quantiles of both
  Beta distributions, so concentrated distributions are integrated
  accurately. When a shape parameter of the control group is below 1, the
  integral near the unbounded end of its density is computed after a change
  of variables that removes the singularity. The computation is done in C++.
* `pbetabinomdiff()` has the argument order
  `(q, m_t, a_t, b_t, m_c, a_c, b_c)` and computes the probability mass
  functions on the log scale, so large numbers of future subjects no longer
  cause overflow. Values of `q` far outside [-1, 1] are handled exactly.
* `ptdiff()` replaces `ptdiff_NI()`, `ptdiff_MC()` and `ptdiff_MM()`. The
  numerical integration now covers the whole real line (version 0.1.0
  truncated the range, with errors of up to about 3e-4 for small degrees of
  freedom). It integrates over the group with the smaller scale, splits the
  range around the peak of the density and the change of the other factor,
  and integrates the parts far from the origin on a logarithmic scale, so
  that scale ratios from 1e-9 to 1e3 and degrees of freedom from 0.5 to
  `Inf` are handled.
* `rdirichlet()` always returns a matrix.
* `cellprob_binary2()` replaces `getjointbin()`.
* `psurvdiff()` computes the distribution function of the difference of two
  milestone survival probabilities with Gamma distributed exponential
  hazards, by adaptive quadrature in C++ over the hazard of one group, with
  the range split at quantiles of both hazards and a change of variables
  near 0 when a shape parameter is below 1. Each tail is computed directly,
  so both are accurate near 0.
* `phazardratio()` computes the distribution function of the ratio of two
  Gamma distributed hazards from the F distribution.

# BayesianQDM 0.1.0

## Resubmission

* Expanded the MCMC acronym to "Markov chain Monte Carlo (MCMC)" in DESCRIPTION.
* Added a reference to Kang, Yamaguchi, and Han (2026) in DESCRIPTION.
* Replaced `\dontrun{}` with `\donttest{}` in examples for `getgamma2bin()` and
  `getgamma2cont()`.

## Initial Release

Initial release providing a comprehensive Bayesian quantitative decision-making
framework for clinical trials with single and two-endpoint analyses for binary
and continuous outcomes.

### Decision Probability Functions

* `pbayesdecisionprob1bin()` - Go/NoGo/Gray decision probabilities for a single
  binary endpoint
* `pbayesdecisionprob1cont()` - Go/NoGo/Gray decision probabilities for a single
  continuous endpoint
* `pbayesdecisionprob2bin()` - Go/NoGo/Gray decision probabilities for two binary
  endpoints
* `pbayesdecisionprob2cont()` - Go/NoGo/Gray decision probabilities for two
  continuous endpoints

### S3 Methods for Decision Probability Classes

* `print.pbayesdecisionprob1bin()` - Print method for `pbayesdecisionprob1bin` objects
* `print.pbayesdecisionprob1cont()` - Print method for `pbayesdecisionprob1cont` objects
* `print.pbayesdecisionprob2bin()` - Print method for `pbayesdecisionprob2bin` objects
* `print.pbayesdecisionprob2cont()` - Print method for `pbayesdecisionprob2cont` objects
* `plot.pbayesdecisionprob1bin()` - Plot method for `pbayesdecisionprob1bin` objects;
  displays Go/NoGo/Gray decision probabilities as a line plot across treatment scenarios
* `plot.pbayesdecisionprob1cont()` - Plot method for `pbayesdecisionprob1cont` objects;
  displays Go/NoGo/Gray decision probabilities as a line plot across treatment scenarios
* `plot.pbayesdecisionprob2bin()` - Plot method for `pbayesdecisionprob2bin` objects;
  displays Go/NoGo/Gray decision probabilities as a tile or scatter plot over a
  two-dimensional treatment scenario grid
* `plot.pbayesdecisionprob2cont()` - Plot method for `pbayesdecisionprob2cont` objects;
  displays Go/NoGo/Gray decision probabilities as a tile or scatter plot over a
  two-dimensional treatment scenario grid

### S3 Methods for Optimal Threshold Search Classes

* `plot.getgamma1bin()` - Plot method for `getgamma1bin` objects; displays
  calibration curves of marginal Go and NoGo probabilities against the threshold
  grid for a single binary endpoint
* `plot.getgamma1cont()` - Plot method for `getgamma1cont` objects; displays
  calibration curves of marginal Go and NoGo probabilities against the threshold
  grid for a single continuous endpoint
* `plot.getgamma2bin()` - Plot method for `getgamma2bin` objects; displays
  calibration curves of marginal Go and NoGo probabilities against the threshold
  grid for two binary endpoints
* `plot.getgamma2cont()` - Plot method for `getgamma2cont` objects; displays
  calibration curves of marginal Go and NoGo probabilities against the threshold
  grid for two continuous endpoints

### Posterior and Predictive Probability Functions

* `pbayespostpred1bin()` - Posterior or predictive probability for a single binary
  endpoint
* `pbayespostpred1cont()` - Posterior or predictive probability for a single
  continuous endpoint
* `pbayespostpred2bin()` - Joint region probabilities for two binary endpoints
* `pbayespostpred2cont()` - Joint region probabilities for two continuous endpoints

### Optimal Threshold Search Functions

* `getgamma1bin()` - Find optimal Go/NoGo thresholds for a single binary endpoint
  by grid search over candidate gamma values
* `getgamma1cont()` - Find optimal Go/NoGo thresholds for a single continuous
  endpoint by grid search over candidate gamma values
* `getgamma2bin()` - Find optimal Go/NoGo thresholds for two binary endpoints by
  grid search over candidate gamma value pairs
* `getgamma2cont()` - Find optimal Go/NoGo thresholds for two continuous endpoints
  by grid search over candidate gamma value pairs

### Distribution Functions for Continuous Endpoints

* `ptdiff_NI()` - CDF for the difference of two t-distributions via numerical
  integration
* `ptdiff_MC()` - CDF for the difference of two t-distributions via Monte Carlo
  simulation
* `ptdiff_MM()` - CDF for the difference of two t-distributions via
  Moment-Matching approximation

### Distribution Functions for Binary Endpoints

* `pbetadiff()` - CDF for the difference of two independent Beta distributions
* `pbetabinomdiff()` - Beta-binomial posterior predictive probability

### Sampling Functions

* `rdirichlet()` - Random sampler for the Dirichlet distribution

### Utility Functions

* `getjointbin()` - Joint binary probability from marginals and a correlation
  parameter
* `allmultinom()` - Enumerate all multinomial outcome combinations

### Study Designs

* Controlled design
* Uncontrolled design (hypothetical control)
* External design with power priors

### Prior Distributions

* Binary endpoints: Beta and Dirichlet conjugate priors
* Single continuous endpoints: Normal-Inverse-Chi-squared conjugate prior and
  vague (Jeffreys) prior
* Two continuous endpoints: Normal-Inverse-Wishart conjugate prior and vague prior

### Calculation Methods for Continuous Endpoints

* NI (Numerical Integration): exact computation via adaptive quadrature
* MC (Monte Carlo): simulation-based estimation
* MM (Moment-Matching): closed-form approximation; fully vectorised and
  recommended for large-scale simulation studies
