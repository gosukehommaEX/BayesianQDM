#' Bilinear interpolation on the grid of the control variate
#'
#' Interpolates a probability tabulated on the grid of
#' \code{cv_grid_continuous2()} at standardized location differences, with
#' the values of the nearest grid point outside the grid (the function whose
#' expected criteria \code{cpp_cv_prob_continuous2()} computes).
#'
#' @param g Matrix \code{nodes} x \code{nodes} of the probability.
#' @param zmax Range of the grid.
#' @param z Matrix with two columns of standardized location differences.
#'
#' @return A numeric vector with one value per row of \code{z}.
#' @noRd
cv_interp <- function(g, zmax, z) {
  k <- nrow(g)
  h <- 2 * zmax / (k - 1)
  u <- pmin(pmax((z[, 1L] + zmax) / h, 0), k - 1)
  v <- pmin(pmax((z[, 2L] + zmax) / h, 0), k - 1)
  i <- pmin(floor(u), k - 2)
  j <- pmin(floor(v), k - 2)
  s <- u - i
  t <- v - j
  (1 - s) * (1 - t) * g[cbind(i + 1, j + 1)] +
    s * (1 - t) * g[cbind(i + 2, j + 1)] +
    (1 - s) * t * g[cbind(i + 1, j + 2)] + s * t * g[cbind(i + 2, j + 2)]
}
