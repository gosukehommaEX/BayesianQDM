# References: Python_reference/ref_cv_continuous2.py (expectations by
# Gauss-Hermite quadrature over the sample mean with the closed-form
# posterior of ref_continuous2_qdm.py, checked by simulation)
cv_group_of <- function(des, sc, j, arm) {
  v <- function(x) {
    c(sc[[paste0(x, arm, "1")]][j], sc[[paste0(x, arm, "2")]][j])
  }
  if (arm == "t") {
    return(cv_group_continuous2(des$prior_t, des$n_t, des$external_t,
                                v("mu_"), v("sd_"), sc$rho_t[j]))
  }
  cv_group_continuous2(des$prior_c, des$n_c, des$external_c, v("mu_"),
                       v("sd_"), sc$rho_c[j])
}

test_that("cv_group_continuous2() gives the expectations with a vague prior", {
  # Design K1, scenario 2: E[Lambda_n] = (n - 1) Sigma
  des <- ref_design_cont2("K1")
  g <- cv_group_of(des, scen_cont2("K1"), 2L, "t")
  expect_equal(g$loc_mean, c(0, 1))
  expect_equal(g$loc_cov, cov2(70, 6, 0.4) / 12, tolerance = 1e-14)
  expect_identical(g$kappa, 12)
  expect_identical(g$nu, 11)
  expect_equal(unname(g$Lambda[1L, ]), c(53900, 1848, 396), tolerance = 1e-14)
  expect_identical(colnames(g$Lambda), c("L11", "L12", "L22"))
})

test_that("cv_group_continuous2() matches the references with NIW priors", {
  # Design K2, scenario 3
  des <- ref_design_cont2("K2")
  sc <- scen_cont2("K2")
  gt <- cv_group_of(des, sc, 3L, "t")
  gc <- cv_group_of(des, sc, 3L, "c")
  expect_equal(gt$loc_mean - gc$loc_mean,
               c(19.9667774086379, 2.99667774086379), tolerance = 1e-13)
  expect_equal((gt$loc_cov + gc$loc_cov)[c(1, 3, 4)],
               c(324.499729583559, 22.2514100285869, 2.38407964592002),
               tolerance = 1e-13)
  expect_equal(unname(gt$Lambda[1L, ]),
               c(148526.245847176, 9761.11295681063, 1080.21926910299),
               tolerance = 1e-13)
  expect_equal(unname(gc$Lambda[1L, ]),
               c(148516.279069767, 9760.11627906977, 1080.1196013289),
               tolerance = 1e-13)
  expect_equal(c(gt$kappa, gt$nu), c(30.1, 34), tolerance = 1e-14)
  # Design K3, scenario 2: NIW priors and external data for both groups
  des <- ref_design_cont2("K3")
  sc <- scen_cont2("K3")
  gt <- cv_group_of(des, sc, 2L, "t")
  gc <- cv_group_of(des, sc, 2L, "c")
  expect_equal(gt$loc_mean - gc$loc_mean,
               c(2.49990062111801, 2.12851552795031), tolerance = 1e-13)
  expect_equal((gt$loc_cov + gc$loc_cov)[c(1, 3, 4)],
               c(1.89991863339628, 0.34198535401133, 0.68397070802266),
               tolerance = 1e-13)
  expect_equal(unname(gt$Lambda[1L, ]),
               c(393.866485068323, 62.145062757764, 142.573762086957),
               tolerance = 1e-13)
  expect_equal(unname(gc$Lambda[1L, ]),
               c(492.474626865672, 67.5134328358209, 187.626865671642),
               tolerance = 1e-13)
})
