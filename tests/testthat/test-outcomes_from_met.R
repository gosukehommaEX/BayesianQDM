test_that("outcomes_from_met() gives the four decisions", {
  out <- outcomes_from_met(c(0.3, 0.6), c(0.5, 0.5), c(0, 0.2))
  expect_identical(colnames(out), c("Go", "NoGo", "Gray", "Miss"))
  expect_equal(unname(out[1, ]), c(0.3, 0.5, 0.2, 0))
  expect_equal(unname(out[2, ]), c(0.4, 0.3, 0.1, 0.2))
  expect_equal(unname(rowSums(out)), c(1, 1))
  # Rounding errors do not give values outside [0, 1]
  r <- outcomes_from_met(1, 1e-17, 1e-16)
  expect_true(all(r >= 0 & r <= 1))
})

test_that("outcomes_from_met() sets negligible probabilities of Miss to 0", {
  out <- outcomes_from_met(c(0.3, 0.3), c(0.5, 0.5), c(1.6e-17, 2e-10))
  expect_identical(unname(out[1, ]), c(0.3, 0.5, 1 - 0.3 - 0.5, 0))
  expect_equal(unname(out[2, "Miss"]), 2e-10)
  expect_equal(unname(out[2, "Go"]), 0.3 - 2e-10)
})
