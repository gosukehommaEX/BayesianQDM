test_that("met_prob() gives the proportions of the simulated studies", {
  set.seed(1)
  s <- oc_sample_continuous2(ref_design_cont2("K1"), scen_cont2("K1"), 200L)
  r <- met_prob(s, 0.5, "go", "joint")
  expect_equal(r$prob, colMeans(s$p_go >= 0.5 - 1e-10))
  expect_equal(r$se, sqrt(r$prob * (1 - r$prob) / 200))
  r2 <- met_prob(s, 0.3, "nogo", "joint")
  expect_equal(r2$prob, colMeans(s$p_nogo >= 0.3 - 1e-10))
})

test_that("met_prob() adds the mean differences to the control variate", {
  skip_on_cran()
  # The probabilities minus the mean differences are the references of the
  # control variate
  set.seed(2)
  s <- oc_sample_continuous2(cv_design_cont2("K1"), scen_cont2("K1"), 500L)
  for (which in c("go", "nogo")) {
    gamma <- if (which == "go") 0.5 else 0.3
    p <- if (which == "go") s$p_go else s$p_nogo
    p0 <- if (which == "go") s$cv$p_go else s$cv$p_nogo
    d <- (p >= gamma - 1e-10) - (p0 >= gamma - 1e-10)
    r <- met_prob(s, gamma, which, "joint")
    col <- if (which == "go") 1L else 2L
    expect_lt(max(abs(r$prob - colMeans(d) - ref_e0_cont2$K1[, col])), 1e-8)
    expect_equal(r$se, sqrt((colMeans(d ^ 2) - colMeans(d) ^ 2) / 500))
  }
})
