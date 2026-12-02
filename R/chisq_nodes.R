#' Chi-square quantiles at normal quadrature nodes
#'
#' For the nodes \eqn{z_i} of a Gauss-Hermite rule, the quantiles
#' \eqn{X_i = F^{-1}(\Phi(z_i))} of the chi-square distribution with
#' \code{df} degrees of freedom, so that \eqn{E[g(X)]} is approximated by
#' \eqn{\sum_i w_i g(X_i)}. The probabilities are handled on the log scale
#' (the lower tail for \eqn{z_i \le 0} and the upper tail otherwise), so
#' that the quantiles are accurate at the extreme nodes.
#'
#' @param z Numeric vector of nodes.
#' @param df Degrees of freedom (positive).
#'
#' @return A numeric vector of the length of \code{z}.
#' @noRd
chisq_nodes <- function(z, df) {
  lower <- z <= 0
  out <- numeric(length(z))
  out[lower] <- stats::qchisq(stats::pnorm(z[lower], log.p = TRUE), df,
                              log.p = TRUE)
  out[!lower] <- stats::qchisq(stats::pnorm(z[!lower], lower.tail = FALSE,
                                            log.p = TRUE), df,
                               lower.tail = FALSE, log.p = TRUE)
  out
}
