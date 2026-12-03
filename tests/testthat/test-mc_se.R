test_that("mc_se() gives sqrt(p (1 - p) / nsim)", {
  p <- matrix(c(0.5, 0.1, NA, 0, 1, 0.25), 2,
              dimnames = list(NULL, c("Go", "NoGo", "Gray")))
  se <- mc_se(p, 400L)
  expect_identical(dim(se), dim(p))
  expect_identical(dimnames(se), dimnames(p))
  # sqrt(0.25 / 400) = 0.025, sqrt(0.09 / 400) = 0.015
  expect_equal(se[, "Go"], c(0.025, 0.015))
  expect_true(is.na(se[1L, "NoGo"]))
  expect_identical(unname(se[2L, "NoGo"]), 0)
  expect_identical(unname(se[1L, "Gray"]), 0)
  expect_equal(unname(se[2L, "Gray"]), sqrt(0.1875) / 20)
  expect_null(mc_se(p, NULL))
})
