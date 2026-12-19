test_that("interval_labels() names the limits and the thresholds", {
  lab <- interval_labels(criterion_posterior(0.2, 0.1, 0.5, 0.8,
                                             interval = "one-sided"))
  expect_identical(lab, list(
    go = "lower limit of the one-sided 50% credible interval of theta",
    nogo = "upper limit of the one-sided 80% credible interval of theta",
    go_bound = ">= 0.2", nogo_bound = "<= 0.1"
  ))
  lab <- interval_labels(criterion_posterior(-0.1, 0, 0.6, 0.9,
                                             direction = "less",
                                             interval = "two-sided"))
  expect_identical(lab$go, paste("upper limit of the two-sided 60% credible",
                                 "interval of theta"))
  expect_identical(lab$nogo, paste("lower limit of the two-sided 90% credible",
                                   "interval of theta"))
  expect_identical(c(lab$go_bound, lab$nogo_bound), c("<= -0.1", ">= 0"))
})

test_that("interval_labels() names predictive and two-endpoint limits", {
  lab <- interval_labels(criterion_predictive(c(0, 0.1), m_t = 10,
                                              gamma_go = 0.6,
                                              gamma_nogo = c(0.7, 0.8),
                                              rule = "and",
                                              direction = c("greater",
                                                            "less"),
                                              interval = "one-sided"))
  expect_identical(lab$go, c(
    "lower limit of the one-sided 60% prediction interval of future theta1",
    "upper limit of the one-sided 60% prediction interval of future theta2"
  ))
  expect_identical(lab$nogo, c(
    "upper limit of the one-sided 70% prediction interval of future theta1",
    "lower limit of the one-sided 80% prediction interval of future theta2"
  ))
  expect_identical(lab$go_bound, c(">= 0", "<= 0.1"))
  expect_identical(lab$nogo_bound, c("<= 0", ">= 0.1"))
})
