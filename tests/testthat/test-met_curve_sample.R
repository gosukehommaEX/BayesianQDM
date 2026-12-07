test_that("met_curve_sample() gives met_curve() without a control variate", {
  set.seed(3)
  s <- oc_sample_continuous2(ref_design_cont2("K5"), scen_cont2("K5"), 100L)
  grid <- c(0.2, 0.5, 0.8)
  r <- met_curve_sample(s, 2L, grid, "nogo", "and")
  expect_equal(r$prob, met_curve(sample_column(s$p_nogo, 2L, TRUE),
                                 rep(1 / 100, 100), grid, "and"))
  expect_equal(r$se, sqrt(r$prob * (1 - r$prob) / 100))
})

test_that("met_curve_sample() agrees with met_prob() with a control variate", {
  skip_on_cran()
  set.seed(4)
  for (name in c("K1", "K5")) {
    s <- oc_sample_continuous2(cv_design_cont2(name), scen_cont2(name), 300L)
    rule <- if (name == "K5") "and" else "joint"
    grid <- c(0.1, 0.35, 0.6, 0.9)
    for (which in c("go", "nogo")) {
      r <- met_curve_sample(s, 3L, grid, which, rule)
      k <- if (rule == "joint") 1L else 2L
      for (i in seq_along(grid)) {
        m <- met_prob(s, rep(grid[i], k), which, rule)
        expect_equal(r$prob[i], m$prob[3L], tolerance = 1e-12)
        expect_equal(r$se[i], m$se[3L], tolerance = 1e-12)
      }
    }
  }
})
