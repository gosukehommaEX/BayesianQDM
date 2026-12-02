test_that("oc_exact_continuous() uses two dimensions with vague priors", {
  e <- oc_exact_continuous(ref_design_cont("C1"), scen_cont_c)
  expect_identical(names(e), c("exact", "per_scenario", "method"))
  expect_true(e$per_scenario)
  expect_identical(e$method,
                   paste("numerical integration over the sample means and",
                         "standard deviations; probabilities by numerical",
                         "integration"))
  x <- e$exact
  expect_identical(x$control, 0L)
  expect_identical(x$method, 0L)
  expect_equal(x$arm_t, c(0, 1, 0, 0, 0, 1 / (11 * 12), 11, 12))
  expect_equal(x$arm_c, x$arm_t)
  expect_identical(c(length(x$x_t), length(x$x_c), length(x$z_y)),
                   c(48L, 48L, 0L))
  expect_equal(x$x_c, x$x_t)
  expect_equal(sum(x$w_t), 1)
  expect_identical(c(x$q_go, x$q_nogo), c(30, 15))
  expect_identical(x$mu_t, scen_cont_c$mu_t)
})

test_that("oc_exact_continuous() integrates over three dimensions otherwise", {
  x <- oc_exact_continuous(ref_design_cont("C2", "MM"), scen_cont_c)$exact
  expect_identical(x$method, 1L)
  expect_identical(c(length(x$x_t), length(x$x_c), length(x$z_y)),
                   c(32L, 32L, 32L))
  expect_gt(x$arm_t[4], 0)
  # The quadrature nodes can be changed
  x9 <- oc_exact_continuous(ref_design_cont("C9"), scen_cont_c,
                            nodes = c(10L, 12L, 14L))$exact
  expect_identical(c(length(x9$x_t), length(x9$x_c), length(x9$z_y)),
                   c(14L, 14L, 14L))
  expect_identical(x9$arm_t[4], 0)
  expect_gt(x9$arm_c[4], 0)
})

test_that("oc_exact_continuous() describes each form of the control", {
  # Hypothetical control: location -10, squared scale 1.5 times that of the
  # treatment mean (1 / (nu kappa) = 1 / (11 * 12) per unit sum of squares)
  x3 <- oc_exact_continuous(ref_design_cont("C3"), scen_cont_u)$exact
  expect_identical(x3$control, 2L)
  expect_equal(x3$arm_c, c(-10, 1.5 / (11 * 12), 11))
  expect_identical(c(length(x3$x_t), length(x3$x_c), length(x3$z_y)),
                   c(64L, 0L, 0L))
  expect_identical(x3$mu_c, c(0, 0, 0))
  # External control data only (vague prior, 30 subjects, a0 = 0.4): mean
  # -12, sum of squares 0.4 * 29 * 400 with 11 degrees of freedom
  x4 <- oc_exact_continuous(ref_design_cont("C4"), scen_cont_u)$exact
  expect_identical(x4$control, 1L)
  expect_equal(x4$arm_c, c(-12, sqrt(0.4 * 29 * 400 / 11 / 12), 11))
  # Predictive criterion with a hypothetical control: m_c = 20 future
  # control subjects
  x6 <- oc_exact_continuous(ref_design_cont("C6"), scen_cont_u)$exact
  expect_equal(x6$arm_c, c(0, 2 * (1 / 15 + 1 / 20) / 14, 14))
  expect_equal(x6$arm_t[6], (1 / 15 + 1 / 30) / 14)
  # Fixed control
  e7 <- oc_exact_continuous(ref_design_cont("C7"), scen_cont_u)
  expect_identical(e7$exact$control, 3L)
  expect_identical(e7$exact$arm_c, -10)
  expect_match(e7$method, "probabilities by exact computation \\(fixed")
})

test_that("oc_exact_continuous() reflects smaller-is-better endpoints", {
  des <- design_continuous(12, 12, prior_vague(), prior_vague(),
                           criterion_posterior(theta_tv = -30,
                                               theta_mav = -15,
                                               gamma_go = 0.6,
                                               gamma_nogo = 0.7,
                                               direction = "less"))
  x <- oc_exact_continuous(des, scen_cont_c)$exact
  expect_identical(c(x$q_go, x$q_nogo), c(30, 15))
  expect_identical(x$mu_t, -scen_cont_c$mu_t)
  expect_identical(x$mu_c, -scen_cont_c$mu_c)
  x7 <- oc_exact_continuous(
    design_continuous(12, 0, prior_vague(),
                      criterion = criterion_posterior(-30, -15, 0.6, 0.7,
                                                      direction = "less"),
                      fixed_c = 10),
    scen_cont_u
  )$exact
  expect_identical(x7$arm_c, -10)
})
