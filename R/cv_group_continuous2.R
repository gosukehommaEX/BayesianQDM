#' Distribution of the location of a group for the control variate
#'
#' For a group of a design with two continuous endpoints and \code{n}
#' subjects whose responses are bivariate normal with mean \code{mu} and
#' covariance matrix \eqn{\Sigma}, the location of the posterior distribution
#' of the mean, \eqn{\mu_n = (\kappa_0 \mu_0 + n \bar y) / \kappa_n}, is
#' normal with mean \eqn{(\kappa_0 \mu_0 + n \mu) / \kappa_n} and covariance
#' matrix \eqn{(n / \kappa_n)^2 \Sigma / n}, where \eqn{(\mu_0, \kappa_0)}
#' include the external data. The expected value of the posterior scale
#' parameter \eqn{\Lambda_n = \Lambda_0 + S + (n \kappa_0 / \kappa_n)
#' (\bar y - \mu_0)(\bar y - \mu_0)^T} is
#' \eqn{\Lambda_0 + (n - 1) \Sigma + (n \kappa_0 / \kappa_n)
#' ((\mu - \mu_0)(\mu - \mu_0)^T + \Sigma / n)}.
#'
#' @param prior Prior distribution (\code{prior_niw()} or
#'   \code{prior_vague()}).
#' @param n Number of subjects.
#' @param external External data (\code{borrow()}) or \code{NULL}.
#' @param mu,sd Means and standard deviations of the two endpoints.
#' @param rho Correlation of the two endpoints.
#'
#' @return A list with elements \code{loc_mean} (vector of length 2),
#'   \code{loc_cov} (2 x 2 matrix), \code{kappa}, \code{nu} and
#'   \code{Lambda} (one-row matrix with columns \code{L11}, \code{L12},
#'   \code{L22}).
#' @noRd
cv_group_continuous2 <- function(prior, n, external, mu, sd, rho) {
  pre <- posterior_continuous2(prior, 0L, external = external)
  sigma <- matrix(c(sd[1L] ^ 2, rho * sd[1L] * sd[2L],
                    rho * sd[1L] * sd[2L], sd[2L] ^ 2), 2L, 2L)
  kappa <- pre$kappa + n
  mu0 <- as.numeric(pre$mu)
  d <- mu - mu0
  lam0 <- matrix(pre$Lambda[1L, c(1L, 2L, 2L, 3L)], 2L, 2L)
  lam <- lam0 + (n - 1) * sigma +
    n * pre$kappa / kappa * (tcrossprod(d) + sigma / n)
  list(loc_mean = (pre$kappa * mu0 + n * mu) / kappa,
       loc_cov = (n / kappa) ^ 2 * sigma / n, kappa = kappa,
       nu = pre$nu + n,
       Lambda = matrix(c(lam[1L, 1L], lam[1L, 2L], lam[2L, 2L]), 1L,
                       dimnames = list(NULL, c("L11", "L12", "L22"))))
}
