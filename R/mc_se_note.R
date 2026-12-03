#' Notes on the Monte Carlo error of decision probabilities
#'
#' The line of \code{print()} (or the sentence of \code{show_report()})
#' with the largest Monte Carlo standard error of simulated probabilities,
#' and, for two binary endpoints with a posterior criterion, a note that
#' the probabilities of the Go and NoGo regions of each outcome are Monte
#' Carlo estimates: their error is shared by the studies with the same
#' outcome, so it is not binomial and not part of the standard error (with
#' enumerated outcomes no standard error is given).
#'
#' @param designs A list of designs (for the note on two binary endpoints).
#' @param se Standard errors (see \code{mc_se()}) or \code{NULL}.
#' @param nsim Number of simulated studies, or \code{NULL}.
#' @param report \code{TRUE} for the sentences of \code{show_report()},
#'   \code{FALSE} for the lines of \code{print()}.
#'
#' @return A character vector with 0, 1 or 2 elements.
#' @noRd
mc_se_note <- function(designs, se, nsim, report = FALSE) {
  out <- character(0)
  simulated <- !is.null(se) && any(!is.na(se))
  if (simulated) {
    m <- formatC(max(se, na.rm = TRUE), format = "f", digits = 4L)
    out <- if (report) {
      sprintf(paste("The probabilities are estimated from %d simulated",
                    "studies per scenario; their Monte Carlo standard",
                    "errors are at most %s."), as.integer(nsim), m)
    } else {
      sprintf("Monte Carlo standard error: at most %s (nsim = %d)", m,
              as.integer(nsim))
    }
  }
  mc <- vapply(designs, function(d) {
    !is.null(d) && identical(d$endpoint, "binary2") &&
      identical(d$criterion$type, "posterior")
  }, logical(1))
  if (any(mc)) {
    n_mc <- unique(vapply(designs[mc], function(d) as.integer(d$nMC),
                          integer(1)))
    out <- c(out, sprintf(
      paste("The probabilities of the Go and NoGo regions are Monte Carlo",
            "estimates (nMC = %s); their error %s."),
      paste(n_mc, collapse = ", "),
      if (simulated) "is not part of the standard error" else
        "is not binomial, and no standard error is given"
    ))
  }
  out
}
