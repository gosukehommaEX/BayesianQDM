# References: Python_reference/ref_interval_limits.py (mpmath quantiles of
# the distributions of the effects; ref_interval_limits.out). The limits are
# found by root finding to about 1e-8 times the width of the search range.
test_that("decision_limits() matches the references for one endpoint", {
  unif <- prior_beta(1, 1)
  # Difference of Beta(10, 4) and Beta(5, 9): medians and 0.8 quantile
  des <- design_binary(12, 12, unif, unif,
                       criterion_posterior(0.2, 0.1, 0.5, 0.8,
                                           interval = "one-sided"))
  res <- qdm_decide(des, data_binary(12, 9), data_binary(12, 4))
  expect_abs_close(res$limit_go, 0.3649669833893491, 1e-6)
  expect_abs_close(res$limit_nogo, 0.50461738533322041, 1e-6)
  # Fixed control: Beta(13, 9) minus 0.2, one-sided levels 0.8 or two-sided
  # level 0.6
  for (interval in c("one-sided", "two-sided")) {
    level <- if (interval == "one-sided") 0.8 else 0.6
    des <- design_binary(20, 0, unif,
                         criterion = criterion_posterior(
                           0.2, 0.05, level, level, interval = interval
                         ), fixed_c = 0.2)
    res <- qdm_decide(des, data_binary(20, 12))
    expect_abs_close(res$limit_go, 0.3032651946839156, 1e-6)
    expect_abs_close(res$limit_nogo, 0.48006006213191992, 1e-6)
  }
  # Difference of two t variables (numerical integration)
  vague <- prior_vague()
  des <- design_continuous(12, 12, vague, vague,
                           criterion_posterior(30, 15, 0.6, 0.7,
                                               interval = "one-sided"),
                           method = "NI")
  res <- qdm_decide(des, data_continuous(12, 18, 25),
                    data_continuous(12, -12, 25))
  expect_abs_close(res$limit_go, 27.260923551440947, 1e-5)
  expect_abs_close(res$limit_nogo, 35.685790424350806, 1e-5)
  # Hazard ratio (direction = "less"): the upper limit for Go, the lower
  # limit for NoGo
  res <- qdm_decide(with_interval(ref_design_hr("H1")), ref_data_hr$t,
                    ref_data_hr$c)
  expect_abs_close(res$limit_go, 0.58815295000631292, 1e-6)
  expect_abs_close(res$limit_nogo, 0.44146669481502106, 1e-6)
  expect_identical(res$decision, "Go")
  # Predictive criterion with a discrete future effect: the points at which
  # the distribution function reaches 0.1 and 0.7
  res <- qdm_decide(with_interval(ref_design("D5")), data_binary(10, 8),
                    data_binary(10, 3))
  expect_abs_close(res$limit_go, 2 / 15, 1e-6)
  expect_abs_close(res$limit_nogo, 0.55, 1e-6)
})

test_that("decision_limits() matches the references for two endpoints", {
  # Marginal Beta distributions of the Dirichlet posteriors (computed
  # exactly with method = "raking")
  dq <- prior_dirichlet(rep(0.25, 4))
  des <- design_binary2(4, 4, dq, dq,
                        criterion_posterior(c(0.15, 0.15), c(0.1, 0.1),
                                            gamma_go = c(0.5, 0.4),
                                            gamma_nogo = c(0.6, 0.5),
                                            rule = "and",
                                            interval = "one-sided"),
                        method = "raking")
  res <- qdm_decide(des, data_binary2(c(0, 1, 2, 1)),
                    data_binary2(c(2, 1, 1, 0)), seed = 1)
  expect_abs_close(res$limit_go, c(0.42161802354164594, 0.2808734038456243),
                   1e-6)
  expect_abs_close(res$limit_nogo,
                   c(0.49085314057035388, 0.20812781737297984), 1e-6)
  # Marginal t distributions with a fixed control
  des <- design_continuous2(10, 0, prior_vague(),
                            criterion = criterion_posterior(
                              c(10, 2), c(5, 1), gamma_go = c(0.6, 0.7),
                              gamma_nogo = c(0.8, 0.6), rule = "and",
                              interval = "one-sided"
                            ), fixed_c = c(-10, -1))
  res <- qdm_decide(des, data_continuous2(10, c(5, 2),
                                          matrix(c(6400, 190, 190, 36), 2L)))
  expect_abs_close(res$limit_go, c(7.97191947513974, 1.9013294941600656),
                   1e-5)
  expect_abs_close(res$limit_nogo, c(38.85140863456876, 3.5271060393645195),
                   1e-5)
  expect_identical(res$met_go, FALSE)
})

test_that("a limit is beyond its threshold exactly when the criterion is met", {
  des <- with_interval(ref_design("D1"))
  for (y_t in c(0, 3, 5, 7, 9, 12)) {
    for (y_c in c(0, 4, 8)) {
      res <- qdm_decide(des, data_binary(12, y_t), data_binary(12, y_c))
      info <- sprintf("y_t = %d, y_c = %d", y_t, y_c)
      expect_identical(res$met_go, res$limit_go >= 0.2, info = info)
      expect_identical(res$met_nogo, res$limit_nogo <= 0.1, info = info)
    }
  }
  des <- with_interval(ref_design_hr("H1"))
  for (events in c(5, 12, 25)) {
    res <- qdm_decide(des, data_tte(events, 200), ref_data_hr$c)
    expect_identical(res$met_go, res$limit_go <= 0.7)
    expect_identical(res$met_nogo, res$limit_nogo >= 1)
  }
})

test_that("decision_limits() uses the random numbers of the decision", {
  des <- ref_design_cont("C1", method = "MC", nMC = 2000L)
  d_t <- data_continuous(12, 18, 25)
  d_c <- data_continuous(12, -12, 25)
  res <- qdm_decide(with_interval(des), d_t, d_c, seed = 3)
  ref <- qdm_decide(des, d_t, d_c, seed = 3)
  expect_identical(res$prob_go, ref$prob_go)
  expect_identical(res$decision, ref$decision)
  # Monte Carlo probabilities at the limits, with the same random numbers
  at <- function(q) {
    d <- des
    d$criterion$theta_tv <- q
    d$criterion$theta_mav <- q
    qdm_decide(d, d_t, d_c, seed = 3)
  }
  expect_true(at(res$limit_go - 1e-4)$prob_go >= 0.6)
  expect_true(at(res$limit_go + 1e-4)$prob_go < 0.6)
  # Without a seed, the limits are still those of the probabilities of the
  # decision
  set.seed(4)
  res <- qdm_decide(with_interval(des), d_t, d_c)
  expect_identical(res$met_go, res$limit_go >= 30)
  expect_identical(res$met_nogo, res$limit_nogo <= 15)
})

test_that("criteria stated by intervals keep the decisions and the OC", {
  des <- ref_design("D1")
  oc <- qdm_oc(des, scen_c)
  oc_int <- qdm_oc(with_interval(des), scen_c)
  for (k in c("Go", "NoGo", "Gray", "Miss")) {
    expect_identical(oc_int[[k]], oc[[k]], label = k)
  }
  two <- design_binary(12, 12, prior_beta(1, 1), prior_beta(1, 1),
                       criterion_posterior(0.2, 0.1, 0.6, 0.6,
                                           interval = "two-sided"))
  one <- design_binary(12, 12, prior_beta(1, 1), prior_beta(1, 1),
                       crit_post(0.8, 0.8))
  oc_two <- qdm_oc(two, scen_c)
  oc_one <- qdm_oc(one, scen_c)
  for (k in c("Go", "NoGo", "Gray", "Miss")) {
    expect_identical(oc_two[[k]], oc_one[[k]], label = k)
  }
  res <- qdm_decide(two, data_binary(12, 9), data_binary(12, 4))
  ref <- qdm_decide(one, data_binary(12, 9), data_binary(12, 4))
  expect_identical(res$decision, ref$decision)
  expect_identical(res$prob_go, ref$prob_go)
  expect_null(ref$limit_go)
})
