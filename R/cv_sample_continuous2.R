#' Decisions of the control variate of two continuous endpoints
#'
#' For each scenario, computes the grid of the control variate
#' (\code{cv_grid_continuous2()}) and, for each simulated study, the
#' probabilities of the sets of regions interpolated at the standardized
#' difference \eqn{z = L^{-1}(l - m)} of the locations of the distributions
#' of the treatment and control means (\code{cv_interp()}). The grids are
#' computed after all the studies are simulated, so a grid computed by Monte
#' Carlo simulation does not change the random numbers of the studies.
#'
#' @param design An object of class \code{"qdm_design_continuous2"}.
#' @param scenarios Data frame of scenarios (checked).
#' @param sets List of integer vectors of region numbers: the sets of the Go
#'   criterion and then those of the NoGo criterion.
#' @param loc List with one matrix per scenario (one row per simulated study
#'   and two columns): the location of the distribution of the treatment
#'   mean minus that of the control mean for a concurrent control group, or
#'   the location of the distribution of the treatment mean otherwise.
#' @param n_go Number of sets of the Go criterion.
#'
#' @return A list with elements \code{p_go} and \code{p_nogo} (as in
#'   \code{oc_sample_continuous2()}) and \code{grids} (one element of
#'   \code{cv_grid_continuous2()} per scenario).
#' @noRd
cv_sample_continuous2 <- function(design, scenarios, sets, loc, n_go) {
  nsim <- nrow(loc[[1L]])
  n_scen <- length(loc)
  p0 <- matrix(0, nsim * n_scen, length(sets))
  grids <- vector("list", n_scen)
  for (j in seq_len(n_scen)) {
    g <- cv_grid_continuous2(design, scenarios[j, , drop = FALSE], sets)
    d <- loc[[j]]
    if (design$control != "concurrent") {
      d <- sweep(d, 2L, g$loc_c)
    }
    z <- t(forwardsolve(g$L, t(sweep(d, 2L, g$m))))
    p0[(j - 1L) * nsim + seq_len(nsim), ] <- vapply(
      seq_along(sets), function(k) cv_interp(g$grid[, , k], g$zmax, z),
      numeric(nsim)
    )
    grids[[j]] <- g
  }
  s <- split_sets(p0, n_go, dim = c(nsim, n_scen))
  list(p_go = s$go, p_nogo = s$nogo, grids = grids)
}
