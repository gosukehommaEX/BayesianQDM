test_that("report_limits() writes the limits for a report", {
  lim <- report_limits(criterion_posterior(0.2, 0.1, 0.6, 0.9,
                                           interval = "two-sided"))
  expect_identical(lim, list(
    go = "the lower limit of the two-sided 60% credible interval of $\\theta$",
    nogo = paste("the upper limit of the two-sided 90% credible interval of",
                 "$\\theta$"),
    go_word = "at least", nogo_word = "at most",
    go_op = "\\ge", nogo_op = "\\le", go_not = "<", nogo_not = ">",
    go_value = "0.2", nogo_value = "0.1"
  ))
})

test_that("report_limits() reverses the limits for smaller effects", {
  lim <- report_limits(criterion_predictive(c(0, 0.05), m_t = 10,
                                            gamma_go = 0.7, gamma_nogo = 0.6,
                                            rule = "or",
                                            direction = c("less", "greater"),
                                            interval = "one-sided"))
  expect_identical(lim$go, c(
    paste("the upper limit of the one-sided 70% prediction interval of",
          "$\\tilde\\theta_1$"),
    paste("the lower limit of the one-sided 70% prediction interval of",
          "$\\tilde\\theta_2$")
  ))
  expect_identical(lim$go_word, c("at most", "at least"))
  expect_identical(lim$nogo_op, c("\\ge", "\\le"))
  expect_identical(lim$go_not, c(">", "<"))
  expect_identical(lim$nogo_value, c("0", "0.05"))
})
