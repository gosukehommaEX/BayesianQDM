#' Grid of the control variate of two continuous endpoints
#'
#' For one scenario, the difference \eqn{l} between the locations of the
#' distributions of the treatment and control means is normal with mean
#' \eqn{m} and covariance matrix \eqn{C} (see \code{cv_group_continuous2()};
#' a control without data has a fixed location). With the scale matrices of
#' the two distributions fixed at their expected values (for a hypothetical
#' control, \code{r} times that of the treatment group; for external control
#' data, their own), the probabilities of the sets of regions are functions
#' of \eqn{l} only. They are computed by \code{region_prob_continuous2()}
#' on a grid of \code{nodes} equally spaced values from \code{-zmax} to
#' \code{zmax} of each element of \eqn{z = L^{-1}(l - m)}, where \eqn{L} is
#' the lower Cholesky factor of \eqn{C}, so that \eqn{z} is standard normal.
#' The probabilities are computed by moment matching (exactly for a fixed
#' control), or by Monte Carlo simulation with the \code{nMC} draws of the
#' design when a distribution has 4 or fewer degrees of freedom (possible
#' only with \code{method = "MC"}).
#'
#' @param design An object of class \code{"qdm_design_continuous2"}.
#' @param sc One row of the data frame of scenarios.
#' @param sets List of integer vectors of region numbers.
#' @param nodes,zmax Number and range of the grid values of each element of
#'   \eqn{z}.
#'
#' @return A list with elements \code{m}, \code{L}, \code{loc_c} (location
#'   of the control distribution added to \eqn{l} for the computation, 0
#'   for a concurrent control group), \code{nodes}, \code{zmax} and
#'   \code{grid} (array \code{nodes} x \code{nodes} x
#'   \code{length(sets)}, with the first element of \eqn{z} varying
#'   along the first dimension).
#' @noRd
cv_grid_continuous2 <- function(design, sc, sets, nodes = 65L, zmax = 7) {
  crit <- design$criterion
  dist <- function(kappa, nu, lambda, m) {
    mean_dist_continuous2(list(mu = matrix(0, 1L, 2L), kappa = kappa,
                               nu = nu, Lambda = lambda), crit$type, m)
  }
  g_t <- cv_group_continuous2(design$prior_t, design$n_t, design$external_t,
                              c(sc$mu_t1, sc$mu_t2), c(sc$sd_t1, sc$sd_t2),
                              sc$rho_t)
  dist_t <- dist(g_t$kappa, g_t$nu, g_t$Lambda, crit$m_t)
  dist_c <- NULL
  loc_c <- c(0, 0)
  cov_c <- matrix(0, 2L, 2L)
  if (design$control == "concurrent") {
    g_c <- cv_group_continuous2(design$prior_c, design$n_c,
                                design$external_c, c(sc$mu_c1, sc$mu_c2),
                                c(sc$sd_c1, sc$sd_c2), sc$rho_c)
    dist_c <- dist(g_c$kappa, g_c$nu, g_c$Lambda, crit$m_c)
    m <- g_t$loc_mean - g_c$loc_mean
    cov_c <- g_c$loc_cov
  } else {
    if (design$control == "external") {
      post_c <- posterior_continuous2(design$prior_c, 0L,
                                      external = design$external_c)
      dist_c <- mean_dist_continuous2(post_c, crit$type, crit$m_c)
      loc_c <- as.numeric(post_c$mu)
    } else if (design$control == "hypothetical") {
      dist_c <- dist(g_t$kappa, g_t$nu,
                     design$hypothetical_c$r * g_t$Lambda, crit$m_c)
      loc_c <- as.numeric(design$hypothetical_c$mean)
    } else {
      loc_c <- as.numeric(design$fixed_c)
    }
    m <- g_t$loc_mean - loc_c
  }
  L <- t(chol(g_t$loc_cov + cov_c))
  z <- seq(-zmax, zmax, length.out = nodes)
  zz <- cbind(rep(z, times = nodes), rep(z, each = nodes))
  dist_t$loc <- sweep(zz %*% t(L), 2L, m + loc_c, "+")
  if (!is.null(dist_c)) {
    dist_c$loc <- matrix(loc_c, 1L, 2L)
  }
  method <- "MM"
  if (!is.null(dist_c) && (dist_t$df <= 4 || dist_c$df <= 4)) {
    method <- "MC"
  }
  g <- region_prob_continuous2(crit, dist_t, dist_c, sets, method,
                               design$nMC, fixed = design$fixed_c)
  list(m = m, L = L, loc_c = loc_c, nodes = as.integer(nodes), zmax = zmax,
       grid = array(g, c(nodes, nodes, length(sets))))
}
