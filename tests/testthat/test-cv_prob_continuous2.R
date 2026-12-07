# A grid of 65 x 65 nodes from -7 to 7 holding the functions given in
# turn, as an element 'cv' of a sample
cv_plane_grid <- function(...) {
  z <- seq(-7, 7, length.out = 65)
  fs <- list(...)
  g <- array(0, c(65L, 65L, length(fs)))
  for (k in seq_along(fs)) {
    g[, , k] <- outer(z, z, fs[[k]])
  }
  list(grids = list(list(grid = g, nodes = 65L, zmax = 7)))
}

test_that("cv_prob_continuous2() integrates linear functions exactly", {
  # Go: 0.4 + 0.2 z1 + 0.1 z2 >= 0.3; NoGo: 0.5 - 0.2 z1 - 0.1 z2 >= 0.45.
  # With x = (2 z1 + z2) / sqrt(5) standard normal, Go is
  # x >= -0.1 / s and NoGo x <= 0.05 / s, s = sqrt(0.05).
  cv <- cv_plane_grid(function(a, b) 0.4 + 0.2 * a + 0.1 * b,
                      function(a, b) 0.5 - 0.2 * a - 0.1 * b)
  s <- sqrt(0.05)
  got <- cv_prob_continuous2(cv, 1L, 0.3, 0.45, "joint")
  expect_identical(colnames(got), c("go", "nogo", "both"))
  expect_equal(unname(got[1L, ]),
               c(pnorm(0.1 / s), pnorm(0.05 / s),
                 pnorm(0.05 / s) - pnorm(-0.1 / s)), tolerance = 1e-8)
  # Several pairs of thresholds at once
  got2 <- cv_prob_continuous2(cv, 1L, c(0.3, 0.6), c(0.45, 0.2), "joint")
  expect_equal(got2[, "go"], pnorm((0.4 - c(0.3, 0.6)) / s),
               tolerance = 1e-8)
  expect_equal(got2[, "nogo"], pnorm((0.5 - c(0.45, 0.2)) / s),
               tolerance = 1e-8)
})

test_that("cv_prob_continuous2() combines two functions with and and or", {
  # Go: z1 >= 0.5 (endpoint 1), z2 <= 0.5 (endpoint 2); NoGo: z1 <= 2/3,
  # z2 >= 0.4
  cv <- cv_plane_grid(function(a, b) 0.5 + 0.1 * a + 0 * b,
                      function(a, b) 0.4 - 0.2 * b + 0 * a,
                      function(a, b) 0.3 - 0.15 * a + 0 * b,
                      function(a, b) 0.6 + 0.05 * b + 0 * a)
  g1 <- 1 - pnorm(0.5)
  g2 <- pnorm(0.5)
  n1 <- pnorm(2 / 3)
  n2 <- 1 - pnorm(0.4)
  got <- cv_prob_continuous2(cv, 1L, c(0.55, 0.3), c(0.2, 0.62), "and")
  expect_equal(unname(got[1L, ]),
               c(g1 * g2, n1 * n2,
                 (pnorm(2 / 3) - pnorm(0.5)) * (pnorm(0.5) - pnorm(0.4))),
               tolerance = 1e-8)
  got <- cv_prob_continuous2(cv, 1L, c(0.55, 0.3), c(0.2, 0.62), "or")
  p_go <- 1 - (1 - g1) * (1 - g2)
  p_nogo <- 1 - (1 - n1) * (1 - n2)
  # Neither is met only if z1 < 0.5 and z1 > 2/3, which is impossible
  expect_equal(unname(got[1L, ]), c(p_go, p_nogo, p_go + p_nogo - 1),
               tolerance = 1e-8)
})

check_e0_cont2 <- function(names) {
  for (name in names) {
    got <- cv_e0(cv_ref_design(name), cv_ref_scen(name))
    expect_lt(max(abs(got - ref_e0_cont2[[name]])), 1e-8)
  }
}

test_that("cv_prob_continuous2() matches the references of K1 to K3", {
  skip_on_cran()
  check_e0_cont2(c("K1", "K2", "K3"))
})

test_that("cv_prob_continuous2() matches the references of K4 to K5or", {
  skip_on_cran()
  check_e0_cont2(c("K4", "K5", "K5or"))
})

test_that("cv_prob_continuous2() matches the references of K6 to KF2", {
  skip_on_cran()
  check_e0_cont2(c("K6", "KF1", "KF2"))
})
