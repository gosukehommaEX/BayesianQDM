test_that("format.qdm_decision() reports probabilities and criteria", {
  res <- qdm_decide(ref_design("D1"), data_binary(12, 9), data_binary(12, 4))
  expect_identical(
    format(res),
    c("Decision: Go",
      "  Go:   P(theta > 0.2 | data) = 0.8207 (threshold 0.5, met)",
      "  NoGo: P(theta <= 0.1 | data) = 0.07293 (threshold 0.8, not met)",
      "Posterior distributions",
      "  Treatment: Beta(a = 10, b = 4)",
      "  Control:   Beta(a = 5, b = 9)")
  )
})

test_that("format.qdm_decision() describes predictive criteria", {
  res <- qdm_decide(ref_design("D5"), data_binary(10, 4), data_binary(10, 4))
  out <- format(res, digits = 3)
  expect_identical(out[1], "Decision: Gray")
  expect_identical(out[2], paste("  Go:   P(future theta > 0.05 | data) =",
                                 "0.406 (threshold 0.9, not met)"))
})

test_that("format.qdm_decision() describes continuous decisions", {
  d <- ref_data_cont$C1
  res <- qdm_decide(ref_design_cont("C1"), d$t, d$c)
  expect_identical(
    format(res),
    c("Decision: Gray",
      "  Go:   P(theta > 30 | data) = 0.5 (threshold 0.6, not met)",
      "  NoGo: P(theta <= 15 | data) = 0.08784 (threshold 0.7, not met)",
      "Posterior distributions",
      "  Treatment: mean ~ t(df = 11, location = 18, scale = 7.217)",
      "  Control:   mean ~ t(df = 11, location = -12, scale = 7.217)")
  )
})

test_that("format.qdm_decision() describes two binary endpoints", {
  d_t <- data_binary2(c(2, 1, 3, 4))
  d_c <- data_binary2(c(4, 2, 3, 1))
  res <- qdm_decide(ref_design_bin2("B1"), d_t, d_c)
  out <- format(res, digits = 3)
  expect_identical(out[1:3],
                   c("Decision: Go",
                     "  Go:   P(regions {1} | data) = 0.422 (threshold 0.4, met)",
                     paste("  NoGo: P(regions {4} | data) = 0.131",
                           "(threshold 0.3, not met)")))
  expect_identical(out[4], paste("Region probabilities: R1 = 0.422,",
                                 "R2 = 0.222, R3 = 0.225, R4 = 0.131"))
  expect_identical(out[6], paste("  Treatment: Dirichlet(alpha = (2.25,",
                                 "1.25, 3.25, 4.25))"))
  res2 <- qdm_decide(ref_design_bin2("B2"), d_t, d_c)
  out2 <- format(res2, digits = 3)
  expect_identical(out2[2:4],
                   c("  Go:   met (rule \"and\")",
                     paste("    P(future theta1 > 0.1 | data) = 0.643",
                           "(threshold 0.6, met)"),
                     paste("    P(future theta2 > 0 | data) = 0.647",
                           "(threshold 0.5, met)")))
  expect_identical(out2[5], "  NoGo: not met (rule \"and\")")
})

test_that("format.qdm_decision() describes two continuous endpoints", {
  # Region probabilities of design K4: Python_reference/ref_continuous2_qdm.py
  # (moment matching), P(R1) + P(R2) = 0.5799 and P(R9) = 0.0753
  d <- ref_data_cont2$K4
  out <- format(qdm_decide(ref_design_cont2("K4"), d$t), digits = 3)
  expect_identical(out[1:3],
                   c("Decision: Go",
                     paste("  Go:   P(regions {1, 2} | data) = 0.58",
                           "(threshold 0.4, met)"),
                     paste("  NoGo: P(regions {9} | data) = 0.0753",
                           "(threshold 0.3, not met)")))
  expect_match(out[4], "^Region probabilities: R1 = 0.475, R2 = 0.104, ")
  expect_match(out[7], paste("  Control:   mean ~ t(df = 13, location =",
                             "(-10, -1), scale = ("), fixed = TRUE)
})

test_that("format.qdm_decision() describes a fixed control", {
  res <- qdm_decide(ref_design("D8"), data_binary(20, 11))
  expect_identical(
    format(res),
    c("Decision: Go",
      "  Go:   P(theta > 0.2 | data) = 0.9151 (threshold 0.8, met)",
      "  NoGo: P(theta <= 0.05 | data) = 0.001687 (threshold 0.8, not met)",
      "Posterior distributions",
      "  Treatment: Beta(a = 12, b = 10)",
      "  Control:   fixed value 0.2")
  )
})

test_that("format.qdm_decision() describes a time-to-event decision", {
  res <- qdm_decide(ref_design_tte("T1"), ref_data_tte$T1$t)
  expect_identical(
    format(res),
    c("Decision: Go",
      "  Go:   P(theta > 0.15 | data) = 0.6863 (threshold 0.6, met)",
      "  NoGo: P(theta <= 0 | data) = 0.001061 (threshold 0.8, not met)",
      "Posterior distributions",
      "  Treatment: hazard ~ Gamma(shape = 6.1, rate = 151)",
      "  Control:   fixed value 0.72")
  )
})

test_that("format.qdm_decision() states the limits of the intervals", {
  # Limits: Python_reference/ref_interval_limits.py (0.36497 and 0.50462)
  res <- qdm_decide(with_interval(ref_design("D1")), data_binary(12, 9),
                    data_binary(12, 4))
  expect_identical(format(res), c(
    "Decision: Go",
    paste("  Go:   lower limit of the one-sided 50% credible interval of",
          "theta = 0.365 (>= 0.2, met)"),
    paste("  NoGo: upper limit of the one-sided 80% credible interval of",
          "theta = 0.5046 (<= 0.1, not met)"),
    "Equivalent probabilities",
    "  Go:   P(theta > 0.2 | data) = 0.8207 (threshold 0.5, met)",
    "  NoGo: P(theta <= 0.1 | data) = 0.07293 (threshold 0.8, not met)",
    "Posterior distributions",
    "  Treatment: Beta(a = 10, b = 4)",
    "  Control:   Beta(a = 5, b = 9)"
  ))
  # Hazard ratio (direction = "less"): 0.58815 and 0.44147
  res <- qdm_decide(with_interval(ref_design_hr("H1")), ref_data_hr$t,
                    ref_data_hr$c)
  expect_identical(format(res)[2:3], c(
    paste("  Go:   upper limit of the one-sided 60% credible interval of",
          "theta = 0.5882 (<= 0.7, met)"),
    paste("  NoGo: lower limit of the one-sided 70% credible interval of",
          "theta = 0.4415 (>= 1, not met)")
  ))
})

test_that("format.qdm_decision() states the limits of each endpoint", {
  dq <- prior_dirichlet(rep(0.25, 4))
  des <- design_binary2(4, 4, dq, dq,
                        criterion_posterior(c(0.15, 0.15), c(0.1, 0.1),
                                            gamma_go = c(0.5, 0.4),
                                            gamma_nogo = c(0.6, 0.5),
                                            rule = "and",
                                            interval = "two-sided"),
                        method = "raking")
  res <- qdm_decide(des, data_binary2(c(0, 1, 2, 1)),
                    data_binary2(c(2, 1, 1, 0)), seed = 1)
  out <- format(res)
  expect_identical(out[1:4], c(
    "Decision: Gray",
    "  Go:   not met (rule \"and\")",
    paste("    lower limit of the two-sided 50% credible interval of",
          "theta1 = 0.2257 (>= 0.15, met)"),
    paste("    lower limit of the two-sided 40% credible interval of",
          "theta2 = 0.0563 (>= 0.15, not met)")
  ))
  expect_identical(out[8:10], c(
    "Equivalent probabilities",
    "  Go:   not met (rule \"and\")",
    "    P(theta1 > 0.15 | data) = 0.8227 (threshold 0.75, met)"
  ))
})
