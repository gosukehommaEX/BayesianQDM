# Studies whose location difference is at the grid nodes (33, 33),
# (20, 45) and (50, 10) of the scenario of ref_grid_cont2 (see
# test-cv_grid_continuous2.R): the probabilities of the control variate are
# the grid values there
cv_node_sample <- function(name, ref) {
  des <- cv_ref_design(name)
  sets <- region_sets(des$criterion)
  z <- seq(-7, 7, length.out = 65)
  zz <- cbind(z[c(33, 20, 50)], z[c(33, 45, 10)])
  cc <- matrix(ref$C[c(1, 2, 2, 3)], 2L)
  loc <- sweep(zz %*% chol(cc), 2L, ref$m, "+")
  if (des$control != "concurrent") {
    loc <- sweep(loc, 2L, ref$loc_c, "+")
  }
  cv_sample_continuous2(des, cv_ref_scen(name)[ref$scenario, ],
                        c(sets$go, sets$nogo), list(loc),
                        length(sets$go))
}

test_that("cv_sample_continuous2() interpolates at the location differences", {
  for (name in c("K1", "K4", "K5", "KF2")) {
    ref <- ref_grid_cont2[[name]]
    s <- cv_node_sample(name, ref)
    p <- if (is.list(s$p_go)) c(s$p_go, s$p_nogo) else list(s$p_go, s$p_nogo)
    got <- unlist(lapply(p, function(x) x[, 1L]))
    expect_lt(max(abs(got - ref$grid)), 1e-8)
    expect_length(s$grids, 1L)
  }
})

test_that("cv_sample_continuous2() agrees with the integral of its grid", {
  skip_on_cran()
  # The proportions of the simulated studies whose control variate meets
  # the criteria estimate the probabilities of cv_prob_continuous2()
  for (name in c("K2", "K5", "KF1")) {
    des <- cv_design_cont2(name)
    sc <- scen_cont2(if (name == "KF1") "K4" else name)
    set.seed(11)
    s <- oc_sample_continuous2(des, sc, 2000L)
    crit <- des$criterion
    go <- colMeans(meets_criterion(s$cv$p_go, crit$gamma_go, crit$rule))
    nogo <- colMeans(meets_criterion(s$cv$p_nogo, crit$gamma_nogo, crit$rule))
    ref <- ref_e0_cont2[[name]]
    tol <- 4.5 * sqrt(ref[, 1:2] * (1 - ref[, 1:2]) / 2000) + 1e-6
    expect_true(all(abs(cbind(go, nogo) - ref[, 1:2]) <= tol), info = name)
  }
})
