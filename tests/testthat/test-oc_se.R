test_that("oc_se() gives binomial standard errors without a control variate", {
  probs <- cbind(Go = c(0.2, 0.5), NoGo = c(0.3, 0.1), Gray = c(0.5, 0.4),
                 Miss = c(0, 0))
  expect_equal(oc_se(list(nsim = 400L), 0.5, 0.3, "joint", probs),
               mc_se(probs, 400L))
  expect_null(oc_se(list(), 0.5, 0.3, "joint", probs))
})

test_that("oc_se() gives the standard errors of the mean differences", {
  skip_on_cran()
  set.seed(5)
  s <- oc_sample_continuous2(cv_design_cont2("K2"), scen_cont2("K2"), 1000L)
  probs <- oc_from_sample(s, 0.296, 0.244, "joint")
  se <- oc_se(s, 0.296, 0.244, "joint", probs)
  expect_identical(dimnames(se), dimnames(probs))
  d <- cv_differences(s, 0.296, 0.244, "joint")
  expect_equal(se[, "NoGo"],
               sqrt((colMeans(d$NoGo ^ 2) - colMeans(d$NoGo) ^ 2) / 1000))
  # Smaller than the binomial standard errors of the simulation alone
  bin <- mc_se(probs, 1000L)
  inner <- probs[, 1:3] > 0.05 & probs[, 1:3] < 0.95
  expect_true(all(se[, 1:3][inner] < bin[, 1:3][inner]))
})
