#' Constants of a group with data for the exact operating characteristics
#'
#' For a group with \eqn{n} subjects of a design with one continuous
#' endpoint, the location and squared scale of the posterior (or posterior
#' predictive) distribution of the mean as functions of the sample mean
#' \eqn{\bar y} and of the sum of squares \eqn{W = (n - 1) s^2}:
#' \eqn{l = a + b \bar y} and \eqn{f (e + W + c (\bar y - m)^2)}, with
#' \eqn{\nu} degrees of freedom. The prior and the external data give the
#' parameters \eqn{(m, \kappa_0, \nu_0, e)}, \eqn{e} being the sum of squares
#' \eqn{\nu_0 \sigma_0^2}, by the update of \code{posterior_continuous()}
#' (repeated here so that \eqn{e} is available when \eqn{\nu_0 = 0}); the
#' update with the current data then gives \eqn{\kappa = \kappa_0 + n},
#' \eqn{\nu = \nu_0 + n}, \eqn{a = \kappa_0 m / \kappa}, \eqn{b = n / \kappa}
#' and \eqn{c = n \kappa_0 / \kappa}, and \eqn{f = 1 / (\nu \kappa)}
#' (posterior) or \eqn{f = (1 / \kappa + 1 / m_f) / \nu} (posterior
#' predictive, for the mean of \eqn{m_f} future subjects). With the vague
#' prior and no external data, \eqn{a = 0}, \eqn{b = 1} and \eqn{c = e = 0}.
#'
#' @param prior An object of class \code{"qdm_prior_nix"} or
#'   \code{"qdm_prior_vague"}.
#' @param n Number of subjects (at least 2).
#' @param external An object of class \code{"qdm_borrow"} or \code{NULL}.
#' @param posterior \code{TRUE} for the posterior criterion, \code{FALSE} for
#'   the posterior predictive criterion.
#' @param m Number of future subjects (predictive criterion), or \code{NULL}.
#' @param flip \code{TRUE} if the endpoint is reflected (smaller effects
#'   favorable): the prior and external means change sign.
#'
#' @return A numeric vector with elements \code{a}, \code{b}, \code{e},
#'   \code{c}, \code{m}, \code{f}, \code{nu} and \code{n}, in this order (the
#'   order expected by \code{cpp_oc_exact_continuous()}).
#' @noRd
exact_group_continuous <- function(prior, n, external, posterior, m = NULL,
                                   flip = FALSE) {
  if (inherits(prior, "qdm_prior_vague")) {
    mu <- 0
    k0 <- 0
    nu0 <- -1
    ss <- 0
  } else {
    mu <- prior$mu0
    k0 <- prior$kappa0
    nu0 <- prior$nu0
    ss <- prior$nu0 * prior$sigma0 ^ 2
  }
  if (!is.null(external) && external$a0 > 0) {
    d <- external$data
    w <- external$a0 * d$n
    kappa_new <- k0 + w
    ss <- ss + external$a0 * (d$n - 1) * d$sd ^ 2 +
      w * k0 * (d$mean - mu) ^ 2 / kappa_new
    mu <- (k0 * mu + w * d$mean) / kappa_new
    nu0 <- nu0 + w
    k0 <- kappa_new
  }
  if (flip) {
    mu <- -mu
  }
  kappa <- k0 + n
  nu <- nu0 + n
  f <- if (posterior) 1 / (nu * kappa) else (1 / kappa + 1 / m) / nu
  c(a = k0 * mu / kappa, b = n / kappa, e = ss, c = n * k0 / kappa, m = mu,
    f = f, nu = nu, n = n)
}
