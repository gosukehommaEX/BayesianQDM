test_that("interval_gamma() converts two-sided levels only", {
  expect_identical(interval_gamma(c(0.5, 0.8), NULL), c(0.5, 0.8))
  expect_identical(interval_gamma(c(0.5, 0.8), "one-sided"), c(0.5, 0.8))
  expect_identical(interval_gamma(c(0.6, 0.9), "two-sided"), c(0.8, 0.95))
  expect_identical(interval_gamma(0.5, "two-sided"), 0.75)
})
