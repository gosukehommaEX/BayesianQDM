test_that("diff_se() gives the standard errors of mean differences", {
  d <- matrix(c(1, 0, -1, 0, 1, 1, 0, 0, 0), 3L)
  # Column 1: mean 0, mean square 2/3; column 2: mean 2/3, mean square 2/3
  expect_equal(diff_se(d, 1 / 3, 3L), c(sqrt(2 / 9), sqrt(2 / 27), 0))
  # Rounding below zero gives 0
  d2 <- matrix(rep(1 / 3, 3L), 3L)
  expect_identical(diff_se(d2, 1 / 3, 3L), 0)
})
