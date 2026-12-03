test_that("method_label() describes the methods", {
  expect_identical(method_label("NI", 100L), "numerical integration")
  expect_identical(method_label("MM", 100L), "moment-matching approximation")
  expect_identical(method_label("MC", 2000L),
                   "Monte Carlo simulation (nMC = 2000)")
  expect_identical(method_label("raking", 500L),
                   paste("Monte Carlo simulation (nMC = 500) raked to the",
                         "exact marginal probabilities"))
})

test_that("method_label() describes the exact computation for a fixed control", {
  expect_identical(method_label("MC", 100L, fixed = TRUE),
                   "exact computation (fixed control)")
})
