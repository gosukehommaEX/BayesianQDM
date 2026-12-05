#' Adaptive grid of the log hazard for predictive probabilities computed by
#' numerical integration
#'
#' Tabulates rows of values on a grid of \eqn{w = \log\lambda}, interpolated
#' in \eqn{w} by natural cubic splines (\code{cpp_spline_rows()}). Starting
#' from steps of at most \code{step}, the midpoint of each interval is
#' computed and added to the grid, and the two halves of an interval are
#' refined further when the splines before the addition miss the midpoint
#' row by more than \code{tol} (the largest difference over the columns) or
#' when the rows at the ends of the interval differ by more than
#' \code{max_change}; intervals shorter than 1e-6 are not refined.
#'
#' @param fun Function of a numeric vector \code{w} returning the rows (a
#'   matrix with one row per element of \code{w}, or a vector for one
#'   column).
#' @param w_lo,w_hi Ends of the grid.
#' @param tol Tolerance of the interpolation at the midpoints.
#' @param max_change Largest change of the rows between adjacent points.
#' @param step Largest step of the starting grid.
#'
#' @return A list with the grid \code{w} (increasing) and the matrix
#'   \code{y} of the rows.
#' @noRd
pred_tte_refine <- function(fun, w_lo, w_hi, tol, max_change = 0.2,
                            step = 0.5) {
  n0 <- max(5L, as.integer(ceiling((w_hi - w_lo) / step)) + 1L)
  w <- seq(w_lo, w_hi, length.out = n0)
  y <- as.matrix(fun(w))
  active <- seq_len(n0 - 1L)
  for (it in seq_len(30L)) {
    if (length(active) == 0L) {
      break
    }
    a <- w[active]
    b <- w[active + 1L]
    mid <- (a + b) / 2
    ym <- as.matrix(fun(mid))
    pred <- cpp_spline_rows(w, y, mid)
    err <- apply(abs(pred - ym), 1L, max)
    jump <- apply(abs(y[active + 1L, , drop = FALSE] -
                        y[active, , drop = FALSE]), 1L, max)
    bad <- (err > tol | jump > max_change) & (b - a > 1e-6)
    o <- order(c(w, mid))
    w <- c(w, mid)[o]
    y <- rbind(y, ym)[o, , drop = FALSE]
    # Left ends of the halves of the intervals refined further
    active <- match(c(a[bad], mid[bad]), w)
  }
  list(w = w, y = y)
}
