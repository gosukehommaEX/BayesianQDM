#' Gauss-Hermite quadrature for the standard normal distribution
#'
#' Nodes and weights of the \code{k}-point Gauss-Hermite rule for the weight
#' function \eqn{\phi(z)} (the standard normal density), computed by the
#' Golub-Welsch algorithm: the nodes are the eigenvalues of the symmetric
#' tridiagonal matrix with off-diagonal elements \eqn{\sqrt{1}, \ldots,
#' \sqrt{k - 1}} (the recurrence of the probabilists' Hermite polynomials),
#' and the weights are the squared first components of the normalized
#' eigenvectors. The weights add up to 1, and
#' \eqn{\sum_i w_i g(z_i) = E[g(Z)]}, \eqn{Z \sim N(0, 1)}, exactly for
#' polynomials \eqn{g} of degree up to \eqn{2k - 1}.
#'
#' @param k Number of nodes (a whole number of at least 1).
#'
#' @return A list with elements \code{z} (increasing nodes) and \code{w}
#'   (weights).
#' @noRd
gauss_hermite <- function(k) {
  if (k == 1L) {
    return(list(z = 0, w = 1))
  }
  off <- sqrt(seq_len(k - 1L))
  jac <- matrix(0, k, k)
  jac[cbind(seq_len(k - 1L), 2:k)] <- off
  jac[cbind(2:k, seq_len(k - 1L))] <- off
  e <- eigen(jac, symmetric = TRUE)
  ord <- order(e$values)
  w <- e$vectors[1L, ord] ^ 2
  list(z = e$values[ord], w = w / sum(w))
}
