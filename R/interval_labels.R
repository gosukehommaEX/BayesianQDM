#' Labels of the limits of the intervals of a criterion
#'
#' @param criterion An object of class \code{"qdm_criterion"} with an element
#'   \code{interval} (see \code{\link{criterion_posterior}}).
#' @param digits Number of significant digits for numeric values.
#'
#' @return A list with character vectors \code{go} and \code{nogo}, such as
#'   "lower limit of the one-sided 80 percent credible interval of theta",
#'   written with a percent sign (the upper limit for
#'   \code{direction = "less"}, and a prediction interval of
#'   \code{"future theta"} for a predictive criterion), and
#'   \code{go_bound} and \code{nogo_bound}, such as \code{">= 0.2"}; for two
#'   endpoints, one element per endpoint.
#' @noRd
interval_labels <- function(criterion, digits = 4L) {
  num <- function(x) vapply(x, format_num, character(1), digits = digits)
  k <- length(criterion$gamma_go)
  pred <- criterion$type == "predictive"
  sym <- if (criterion$n_endpoints == 2L) c("theta1", "theta2") else "theta"
  if (pred) {
    sym <- paste("future", sym)
  }
  kind <- if (pred) "prediction" else "credible"
  less <- rep_len(criterion$direction == "less", k)
  limit <- function(upper, gamma) {
    level <- interval_level(gamma, criterion$interval)
    sprintf("%s limit of the %s %s%% %s interval of %s",
            ifelse(upper, "upper", "lower"), criterion$interval,
            num(100 * level), kind, sym)
  }
  v_go <- if (pred) criterion$theta_null else criterion$theta_tv
  v_nogo <- if (pred) criterion$theta_null else criterion$theta_mav
  list(go = limit(less, criterion$gamma_go),
       nogo = limit(!less, criterion$gamma_nogo),
       go_bound = sprintf("%s %s", ifelse(less, "<=", ">="),
                          num(rep_len(v_go, k))),
       nogo_bound = sprintf("%s %s", ifelse(less, ">=", "<="),
                            num(rep_len(v_nogo, k))))
}
