test_that("print.qdm_oc() prints the method and the table", {
  oc <- qdm_oc(ref_design("D1"), scen_c[2:3, ])
  expect_output(res <- withVisible(print(oc)),
                paste0("Operating characteristics \\(exact enumeration of ",
                       "the outcomes\\)\n pi_t pi_c"))
  expect_false(res$visible)
  expect_identical(res$value, oc)
  expect_output(print(oc, digits = 2), "0.15")
})

test_that("print.qdm_oc() works after the attributes are dropped", {
  oc <- qdm_oc(ref_design("D1"), scen_c)
  attr(oc, "method") <- NULL
  out <- capture.output(print(oc))
  expect_match(out[1], "pi_t")
})

test_that("print.qdm_oc() gives the largest Monte Carlo standard error", {
  oc <- qdm_oc(ref_design_cont("C1", "MM", approach = "simulation"),
               scen_cont_c, nsim = 400L, seed = 1)
  out <- capture.output(print(oc))
  p <- as.matrix(oc[, c("Go", "NoGo", "Gray", "Miss")])
  expect_identical(out[2L], sprintf(
    "Monte Carlo standard error: at most %s (nsim = 400)",
    formatC(max(sqrt(p * (1 - p) / 400)), format = "f", digits = 4L)
  ))
  expect_match(out[3L], "mu_t")
  # Two binary endpoints with a posterior criterion on unions of regions
  # that are not events on one endpoint, enumerated outcomes
  des2 <- design_binary2(4, 4, dir_q(), dir_q(),
                         criterion_posterior(c(0.15, 0.15), c(0.1, 0.1),
                                             gamma_go = 0.7, gamma_nogo = 0.7,
                                             go_regions = 1:2,
                                             nogo_regions = 8:9),
                         nMC = 200L)
  oc2 <- suppressWarnings(qdm_oc(des2, scen_bin2[1L, ], seed = 1))
  out2 <- capture.output(print(oc2))
  expect_identical(out2[2L], paste(
    "The probabilities of the Go and NoGo regions are Monte Carlo estimates",
    "(nMC = 200); their error is not binomial, and no standard error is",
    "given."
  ))
})
