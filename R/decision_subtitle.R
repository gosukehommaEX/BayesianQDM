#' Probabilities of the criteria of a decision as text
#'
#' @param x An object of class \code{"qdm_decision"}.
#' @param digits Number of decimal places of the probabilities.
#'
#' @return A character string with one line for the Go criterion and one for
#'   the NoGo criterion: the probability, the threshold and whether the
#'   criterion is met, or, for a criterion stated by intervals, the limit of
#'   the interval and the value it is compared with. With a marginal rule,
#'   each criterion has one line for each endpoint, so that the lines fit in
#'   the width of a plot.
#' @noRd
decision_subtitle <- function(x, digits = 3L) {
  crit <- x$design$criterion
  labels <- event_labels(crit, digits)
  prob <- function(p) formatC(p, format = "f", digits = digits)
  met <- function(m) if (m) "met" else "not met"
  line <- function(name, lab, p, gamma, m) {
    p <- unname(p)
    if (length(p) == 1L) {
      return(sprintf("%s: %s = %s (threshold %s, %s)", name, lab, prob(p),
                     format_num(gamma, digits), met(m)))
    }
    sprintf("%s (rule \"%s\", %s): %s", name, crit$rule, met(m),
            paste(sprintf("%s = %s (threshold %s)", lab, prob(p),
                          vapply(gamma, format_num, character(1),
                                 digits = digits)), collapse = ";\n  "))
  }
  if (!is.null(crit$interval) && !is.null(x$limit_go)) {
    il <- interval_labels(crit, digits)
    num <- function(v) vapply(unname(v), format_num, character(1),
                              digits = digits)
    limit <- function(name, lab, v, bound, m) {
      if (length(v) == 1L) {
        return(sprintf("%s: %s = %s (%s, %s)", name, lab, num(v), bound,
                       met(m)))
      }
      sprintf("%s (rule \"%s\", %s): %s", name, crit$rule, met(m),
              paste(sprintf("%s = %s (%s)", lab, num(v), bound),
                    collapse = ";\n  "))
    }
    return(paste(limit("Go", il$go, x$limit_go, il$go_bound, x$met_go),
                 limit("NoGo", il$nogo, x$limit_nogo, il$nogo_bound,
                       x$met_nogo), sep = "\n"))
  }
  paste(line("Go", labels$go, x$prob_go, crit$gamma_go, x$met_go),
        line("NoGo", labels$nogo, x$prob_nogo, crit$gamma_nogo, x$met_nogo),
        sep = "\n")
}
