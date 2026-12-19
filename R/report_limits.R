#' Limits of the intervals of a criterion in a report
#'
#' @param criterion An object of class \code{"qdm_criterion"} with an element
#'   \code{interval} (see \code{\link{criterion_posterior}}).
#'
#' @return A list, with one element per endpoint in each component:
#'   \code{go} and \code{nogo}, the limits in words with the effect in LaTeX,
#'   such as "the lower limit of the one-sided 80 percent credible interval of
#'   \code{$\\theta$}" (written with a percent sign); \code{go_word} and
#'   \code{nogo_word}, \code{"at least"} or \code{"at most"};
#'   \code{go_op} and \code{nogo_op}, the LaTeX operators of a met criterion
#'   (\code{"\\ge"} or \code{"\\le"}) and \code{go_not} and \code{nogo_not},
#'   those of a criterion not met (\code{"<"} or \code{">"}); and
#'   \code{go_value} and \code{nogo_value}, the values compared with the
#'   limits.
#' @noRd
report_limits <- function(criterion) {
  k <- length(criterion$gamma_go)
  pred <- criterion$type == "predictive"
  th <- if (pred) "\\tilde\\theta" else "\\theta"
  sym <- if (criterion$n_endpoints == 2L) paste0(th, "_", 1:2) else th
  kind <- if (pred) "prediction" else "credible"
  less <- rep_len(criterion$direction == "less", k)
  limit <- function(upper, gamma) {
    level <- interval_level(gamma, criterion$interval)
    sprintf("the %s limit of the %s %s%% %s interval of $%s$",
            ifelse(upper, "upper", "lower"), criterion$interval,
            vapply(100 * level, report_num, character(1)), kind, sym)
  }
  value <- function(v) vapply(rep_len(v, k), report_num, character(1))
  v_go <- if (pred) criterion$theta_null else criterion$theta_tv
  v_nogo <- if (pred) criterion$theta_null else criterion$theta_mav
  list(go = limit(less, criterion$gamma_go),
       nogo = limit(!less, criterion$gamma_nogo),
       go_word = ifelse(less, "at most", "at least"),
       nogo_word = ifelse(less, "at least", "at most"),
       go_op = ifelse(less, "\\le", "\\ge"),
       nogo_op = ifelse(less, "\\ge", "\\le"),
       go_not = ifelse(less, ">", "<"), nogo_not = ifelse(less, "<", ">"),
       go_value = value(v_go), nogo_value = value(v_nogo))
}
