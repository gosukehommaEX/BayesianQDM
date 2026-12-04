test_that("cv_interp() interpolates bilinearly", {
  z <- seq(-7, 7, length.out = 65)
  f <- function(a, b) 0.3 + 0.02 * a - 0.01 * b + 0.001 * a * b
  g <- outer(z, z, f)
  # A bilinear function is reproduced exactly
  pts <- cbind(c(0.1, -3.33, 6.9, z[10], 7), c(-2.2, 5.05, -6.95, z[40], -7))
  expect_equal(cv_interp(g, 7, pts), f(pts[, 1], pts[, 2]), tolerance = 1e-12)
  # The first element of z runs along the rows of the grid
  g2 <- outer(z, z, function(a, b) pnorm(a) * (1 + b ^ 2))
  idx <- cbind(c(1, 33, 65, 20), c(65, 2, 1, 45))
  expect_equal(cv_interp(g2, 7, cbind(z[idx[, 1]], z[idx[, 2]])), g2[idx],
               tolerance = 1e-12)
})

test_that("cv_interp() takes the values of the nearest grid point outside", {
  z <- seq(-7, 7, length.out = 65)
  f <- function(a, b) 0.5 + 0.03 * a + 0.02 * b
  g <- outer(z, z, f)
  out <- cbind(c(-9, 8, 2, 100), c(1, -50, 7.5, 100))
  clamp <- function(x) pmin(pmax(x, -7), 7)
  expect_equal(cv_interp(g, 7, out), f(clamp(out[, 1]), clamp(out[, 2])),
               tolerance = 1e-12)
})
