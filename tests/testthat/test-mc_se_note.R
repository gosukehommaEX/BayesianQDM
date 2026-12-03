test_that("mc_se_note() gives the line and sentence of the standard error", {
  se <- matrix(c(0.001, 0.0049, NA, 0), 2)
  expect_identical(mc_se_note(list(), se, 10000L),
                   "Monte Carlo standard error: at most 0.0049 (nsim = 10000)")
  expect_identical(
    mc_se_note(list(ref_design("D1")), se, 10000L, report = TRUE),
    paste("The probabilities are estimated from 10000 simulated studies",
          "per scenario; their Monte Carlo standard errors are at most",
          "0.0049.")
  )
  expect_identical(mc_se_note(list(), NULL, NULL), character(0))
  expect_identical(mc_se_note(list(), matrix(NA_real_, 2, 2), 100L),
                   character(0))
})

test_that("mc_se_note() notes the Monte Carlo regions of two binary endpoints", {
  # Design B5: the Go region 1 is not an event on one endpoint
  des <- ref_design_bin2("B5", nMC = 200L)
  expect_identical(
    mc_se_note(list(des), NULL, NULL),
    sprintf(paste("The probabilities of the Go and NoGo regions are Monte",
                  "Carlo estimates (nMC = %d); their error is not binomial,",
                  "and no standard error is given."), des$nMC)
  )
  out <- mc_se_note(list(des, des), matrix(0.002, 1, 4), 500L)
  expect_length(out, 2L)
  expect_identical(out[2L], sprintf(paste(
    "The probabilities of the Go and NoGo regions are Monte Carlo",
    "estimates (nMC = %d); their error is not part of the standard error."
  ), des$nMC))
  # Events on one endpoint (design B4, rule = "and") are computed exactly
  expect_identical(mc_se_note(list(ref_design_bin2("B4")), NULL, NULL),
                   character(0))
})
