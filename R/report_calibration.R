#' Calibration section of a report
#'
#' @param x A result of \code{qdm_calibrate()} in which both thresholds were
#'   found.
#' @param digits Number of decimal places of the probabilities.
#'
#' @return A list of blocks.
#' @noRd
report_calibration <- function(x, digits) {
  design <- x$design
  num <- report_num
  prob <- function(p) formatC(p, format = "f", digits = digits)
  cols <- scenario_columns(design)$names
  scenario <- function(s) {
    paste(sprintf("$%s = %s$", report_symbol(cols),
                  vapply(cols, function(nm) num(s[[nm]]), character(1))),
          collapse = ", ")
  }
  grid <- x$curve$gamma
  refined <- isTRUE(x$refine)
  chosen <- sprintf(paste("The thresholds $\\gamma_{go} = %s$ and",
                          "$\\gamma_{nogo} = %s$ were chosen from %d",
                          "candidate values from %s to %s%s (%s)."),
                    num(x$gamma_go), num(x$gamma_nogo), length(grid),
                    num(min(grid)), num(max(grid)),
                    if (refined) {
                      paste(" and refined by bisection between adjacent",
                            "candidates to within 1e-8")
                    } else {
                      ""
                    },
                    x$method)
  notes <- mc_se_note(list(design), attr(x, "se"), attr(x, "nsim"),
                      report = TRUE)
  rule <- sprintf(paste(
    "$\\gamma_{go}$ is the smallest candidate for which the probability that",
    "the Go criterion is met is at most %s (it is %s) under the scenario %s,",
    "under which a Go decision would be wrong, and $\\gamma_{nogo}$ is the",
    "smallest candidate for which the probability that the NoGo criterion is",
    "met is at most %s (it is %s) under the scenario %s, under which a NoGo",
    "decision would be wrong."
  ), num(x$target_go), prob(x$prob_go), scenario(x$scenario_go),
  num(x$target_nogo), prob(x$prob_nogo), scenario(x$scenario_nogo))
  oc <- x$oc
  scen_labels <- false_decision_labels()$scenario
  oc$scenario <- ifelse(oc$scenario == "scenario_go", scen_labels[1L],
                        scen_labels[2L])
  names(oc)[names(oc) == "scenario"] <- "Scenario"
  if (refined) {
    rule <- gsub("smallest candidate", "smallest value", rule, fixed = TRUE)
  }
  list(report_block("heading", text = "Calibration of the thresholds"),
       report_block("par", text = paste(c(chosen, rule, notes),
                                        collapse = " ")),
       report_block("par", text = paste("The probabilities of the decisions",
                                        "with these thresholds are as",
                                        "follows.")),
       report_scenarios(oc, digits),
       report_block("par", text = report_legend(design)))
}
