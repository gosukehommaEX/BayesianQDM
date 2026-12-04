#' Probabilities of regions for two binary endpoints
#'
#' Computes, for pairs of treatment and control Dirichlet distributions, the
#' probabilities of unions of the regions of the criterion: posterior
#' probabilities by Monte Carlo simulation with \code{nMC} draws shared by
#' all pairs (Yamaguchi et al., submitted, equation A.2), or posterior
#' predictive probabilities computed exactly (equation A.4). With
#' \code{method = "raking"}, posterior probabilities of sets that are
#' events on one endpoint (see \code{marginal_event()}) are computed
#' exactly from the Beta marginal distributions instead
#' (\code{marginal_prob_binary2()}), without Monte Carlo draws, and the
#' counts of the draws in the nine regions of each pair are raked to the
#' exact probabilities of the three bands of each endpoint
#' (\code{marginal_bands_binary2()}; see
#' \code{src/regions_binary2_post.cpp}). With \code{method = "MC"} (or
#' \code{NULL}, for designs created by version 1.1.0), all posterior
#' probabilities are proportions of the draws, as in version 1.1.0.
#'
#' For an endpoint with \code{direction = "less"}, the probabilities are
#' those of the reflected problem (see \code{reflect_criterion()}): the
#' response of that endpoint is replaced by its complement, which exchanges
#' the cells 00 and 10 with 01 and 11 (endpoint 2) or 00 and 01 with 10 and
#' 11 (endpoint 1), the fixed control rate of that endpoint becomes
#' \eqn{1 - \pi_{c0}}, and its thresholds are negated.
#'
#' @param criterion An object of class \code{"qdm_criterion"} for two
#'   endpoints.
#' @param alpha_t,alpha_c Matrices of Dirichlet parameters (one row per
#'   distribution; \code{alpha_c} is not used for a fixed control).
#' @param pair_t,pair_c Integer vectors of row indices (from 1) of the pairs
#'   (\code{pair_c} is not used for a fixed control).
#' @param sets List of integer vectors of region numbers.
#' @param nMC Number of Monte Carlo draws (posterior criteria).
#' @param fixed Fixed control response rates of the two endpoints, or
#'   \code{NULL}.
#' @param method \code{"raking"} (the default here; the designs pass their
#'   own method), \code{"MC"} or \code{NULL} (posterior criteria; see
#'   \code{design_binary2()}).
#'
#' @return A numeric matrix with one row per pair and one column per element
#'   of \code{sets}.
#' @noRd
region_prob_binary2 <- function(criterion, alpha_t, alpha_c, pair_t, pair_c,
                                sets, nMC, fixed = NULL,
                                method = "raking") {
  r <- reflect_criterion(criterion)
  if (any(r$flip)) {
    # Cells 00, 01, 10, 11 with the first (second) digit complemented
    perm <- 1:4
    if (r$flip[1L]) {
      perm <- perm[c(3L, 4L, 1L, 2L)]
    }
    if (r$flip[2L]) {
      perm <- perm[c(2L, 1L, 4L, 3L)]
    }
    alpha_t <- alpha_t[, perm, drop = FALSE]
    if (!is.null(alpha_c)) {
      alpha_c <- alpha_c[, perm, drop = FALSE]
    }
    if (!is.null(fixed)) {
      fixed[r$flip] <- 1 - fixed[r$flip]
    }
    criterion <- r$criterion
  }
  # Events on one endpoint (posterior criteria, raking): exact
  raking <- criterion$type == "posterior" && identical(method, "raking")
  exact <- rep(FALSE, length(sets))
  out <- NULL
  if (raking) {
    events <- lapply(sets, marginal_event)
    exact <- !vapply(events, is.null, logical(1))
    if (any(exact)) {
      out <- matrix(0, length(pair_t), length(sets))
      out[, exact] <- marginal_prob_binary2(events[exact], criterion,
                                            alpha_t, alpha_c, pair_t,
                                            pair_c, fixed)
      if (all(exact)) {
        return(out)
      }
    }
  }
  masks <- vapply(sets[!exact], region_mask, integer(1))
  # Exact probabilities of the bands of both endpoints for raking (without
  # rows, the counts are not raked)
  band <- list(matrix(0, 0L, 3L), matrix(0, 0L, 3L))
  row <- list(integer(0), integer(0))
  if (raking) {
    for (e in 1:2) {
      b <- marginal_bands_binary2(e, criterion, alpha_t, alpha_c, pair_t,
                                  pair_c, fixed)
      band[[e]] <- b$prob
      row[[e]] <- as.integer(b$row) - 1L
    }
  }
  value_c <- c(0, 0)
  if (!is.null(fixed)) {
    # A control matrix without rows makes the C++ code use the fixed values
    alpha_c <- matrix(0, 0L, 4L)
    pair_c <- rep(1L, length(pair_t))
    value_c <- as.numeric(fixed)
  }
  storage.mode(alpha_t) <- "double"
  storage.mode(alpha_c) <- "double"
  pair_t <- as.integer(pair_t) - 1L
  pair_c <- as.integer(pair_c) - 1L
  p <- if (criterion$type == "posterior") {
    cpp_post_regions_binary2(alpha_t, alpha_c, pair_t, pair_c,
                             as.numeric(criterion$theta_tv),
                             as.numeric(criterion$theta_mav), masks,
                             as.integer(nMC), value_c, band[[1L]],
                             band[[2L]], row[[1L]], row[[2L]])
  } else {
    cpp_pred_regions_binary2(alpha_t, alpha_c, pair_t, pair_c,
                             criterion$m_t, criterion$m_c,
                             as.numeric(criterion$theta_null), masks,
                             value_c)
  }
  if (is.null(out)) {
    return(p)
  }
  out[, !exact] <- p
  out
}
