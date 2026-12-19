test_that("interval_level() inverts interval_gamma()", {
  expect_identical(interval_level(c(0.5, 0.8), NULL), c(0.5, 0.8))
  expect_identical(interval_level(c(0.5, 0.8), "one-sided"), c(0.5, 0.8))
  levels <- c(0.05, 0.1, 0.33, 0.6, 0.8, 0.9, 0.95, 0.99)
  expect_identical(interval_level(interval_gamma(levels, "two-sided"),
                                  "two-sided"), levels)
  # A threshold of at most 0.5 has no two-sided level
  expect_identical(interval_level(c(0.3, 0.5, 0.7), "two-sided"),
                   c(NA, NA, 0.4))
})
