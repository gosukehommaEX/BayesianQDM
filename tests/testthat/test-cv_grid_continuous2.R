# References: ref_grid_cont2 (helper-designs-continuous2.R)

test_that("cv_grid_continuous2() matches the references", {
  skip_on_cran()
  idx <- cbind(c(33, 20, 50), c(33, 45, 10))
  for (name in names(ref_grid_cont2)) {
    ref <- ref_grid_cont2[[name]]
    des <- cv_ref_design(name)
    sets <- region_sets(des$criterion)
    g <- cv_grid_continuous2(des, cv_ref_scen(name)[ref$scenario, ],
                             c(sets$go, sets$nogo))
    expect_lt(max(abs(g$m - ref$m)), 1e-9 * max(1, abs(ref$m)))
    cc <- g$L %*% t(g$L)
    expect_lt(max(abs(cc[c(1, 3, 4)] - ref$C)), 1e-12 * max(abs(ref$C)))
    expect_equal(g$L[1L, 2L], 0)
    expect_equal(g$loc_c, ref$loc_c)
    expect_identical(g$nodes, 65L)
    expect_identical(g$zmax, 7)
    expect_identical(dim(g$grid), c(65L, 65L, length(sets$go) * 2L))
    got <- unlist(lapply(seq_len(dim(g$grid)[3L]), function(f) {
      g$grid[, , f][idx]
    }))
    expect_lt(max(abs(got - ref$grid)), 1e-8)
  }
})

test_that("cv_grid_continuous2() simulates with few degrees of freedom", {
  # 4 subjects per group with vague priors: 2 degrees of freedom, so moment
  # matching cannot be used
  v <- prior_vague()
  des <- design_continuous2(4, 4, v, v, crit_cont2(), method = "MC",
                            nMC = 500L)
  sets <- region_sets(des$criterion)
  sc <- scen_cont2("K1")[2, ]
  set.seed(1)
  g1 <- cv_grid_continuous2(des, sc, c(sets$go, sets$nogo))
  set.seed(2)
  g2 <- cv_grid_continuous2(des, sc, c(sets$go, sets$nogo))
  expect_false(identical(g1$grid, g2$grid))
  expect_lt(max(abs(g1$grid - g2$grid)), 0.2)
  expect_lt(mean(abs(g1$grid - g2$grid)), 0.02)
  expect_true(all(g1$grid >= 0 & g1$grid <= 1))
})
