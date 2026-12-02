test_that("chisq_nodes() gives chi-square quantiles at normal probabilities", {
  # With 2 degrees of freedom the quantile is -2 log(1 - p); the tail of the
  # normal probability is used on the log scale
  z <- c(-15, -3, 0, 3, 15)
  ref <- ifelse(z <= 0, -2 * log1p(-stats::pnorm(z)),
                -2 * stats::pnorm(z, lower.tail = FALSE, log.p = TRUE))
  expect_equal(chisq_nodes(z, 2), ref, tolerance = 1e-12)
  expect_equal(chisq_nodes(z[2:4], 11),
               stats::qchisq(stats::pnorm(z[2:4]), 11), tolerance = 1e-12)
  expect_true(all(diff(chisq_nodes(z, 5)) > 0))
  expect_identical(chisq_nodes(numeric(0), 3), numeric(0))
})
