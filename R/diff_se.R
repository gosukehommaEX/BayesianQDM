#' Standard errors of means of simulated differences
#'
#' @param d Numeric matrix of differences (one row per simulated study and
#'   one column per scenario or threshold).
#' @param w Weights of the simulated studies (\code{1 / nsim}), recycled
#'   over the columns.
#' @param nsim Number of simulated studies.
#'
#' @return The standard errors \eqn{\sqrt{(\overline{d^2} - \bar d^2) /
#'   nsim}}, one per column.
#' @noRd
diff_se <- function(d, w, nsim) {
  sqrt(pmax(colSums(w * d ^ 2) - colSums(w * d) ^ 2, 0) / nsim)
}
