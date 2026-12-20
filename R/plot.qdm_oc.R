#' Plot operating characteristics
#'
#' Draws the probabilities of Go, NoGo and Gray decisions (and Miss decisions
#' if they have positive probability) against the true treatment effect of
#' the scenarios. For a time-to-event endpoint evaluated by the milestone
#' survival, the effect is the difference of the milestone survival
#' probabilities \eqn{\exp(-\log(2) t_0 / m)} given by the median survival
#' times \eqn{m} of the scenarios; evaluated by the hazard ratio, it is the
#' hazard ratio \eqn{m_c / m_t} of the median survival times. For a design
#' without a concurrent control group, the horizontal axis is the true
#' response rate (binary endpoint), mean (continuous endpoint) or milestone
#' survival probability (time-to-event endpoint evaluated by the milestone
#' survival) of the treatment group, and the thresholds of the criterion are
#' shifted by the fixed control value, or otherwise by the mean (binary and
#' time-to-event) or location (continuous) of the distribution of the control
#' group; for the hazard ratio, the axis is the ratio of the treatment hazard
#' \eqn{\log(2) / m_t} to the fixed control hazard or to the mean of the
#' distribution of the control hazard, and the thresholds are not shifted. The
#' scenarios must have distinct values on the horizontal axis, so scenarios
#' with the same effect (for example, with several standard deviations or
#' control parameters) are plotted separately.
#'
#' For two endpoints, the plot has by default one heat map per decision,
#' with the true treatment effects of the two endpoints (or the true
#' parameters of the treatment group without a concurrent control group) on
#' the axes and the probability of the decision in each cell; scenarios that
#' are not evaluable are marked "NE". The scenarios must have distinct values
#' on the axes, so scenarios with several correlations (or several
#' parameters of the control group) are plotted separately. Each panel is
#' shaded from white (probability 0) to the color of its decision
#' (probability 1); the heat maps have no legend. With
#' \code{type = "overlay"} (or \code{overlay = TRUE}), a single heat map is
#' drawn instead: each cell has the color of the decision with the highest
#' probability (Go, Gray or NoGo, or Miss if it occurs; ties go to the first
#' in this order), shaded in five steps of that probability (below 0.5, 0.5
#' to 0.6, 0.6 to 0.7, 0.7 to 0.8, and 0.8 or more), with legends for the
#' decisions and the steps (shown in gray whatever the colors of the
#' decisions), as in the heat maps of Yamaguchi et al. (submitted,
#' Figure 2).
#'
#' With \code{type = "bars"}, each scenario has a panel with a horizontal
#' bar for the probability of each decision (Go, Gray and NoGo from the top,
#' and Miss if it has positive probability), in the colors of the decisions
#' and with the probability written at the end of the bar;
#' \code{percent = TRUE} gives percentages instead, and
#' \code{horizontal = FALSE} vertical bars (Go, Gray and NoGo from the
#' left). For two endpoints, the panels are arranged by the values on the
#' axes of the heat maps, endpoint 1 in the columns and endpoint 2 in the
#' rows (the largest value at the top, as in the heat maps), and scenarios
#' that are not evaluable are marked "NE"; the scenarios must have distinct
#' values, as for the heat maps. For one endpoint, the panels are arranged
#' in increasing order of the value on the horizontal axis of the curves.
#' The bar charts have no legend.
#'
#' The plot is a \code{ggplot} object, so it can be changed further by adding
#' \pkg{ggplot2} functions, for example \code{ggplot2::labs()} for the title
#' and the axis labels, \code{ggplot2::theme()} for the text and the legend,
#' and \code{ggplot2::scale_colour_manual()} or
#' \code{ggplot2::scale_linetype_manual()} for the curves of one endpoint.
#' The colors of the heat maps are set by the color arguments.
#'
#' @param x An object of class \code{"qdm_oc"}.
#' @param col_go,col_nogo,col_gray,col_miss Colors of the Go, NoGo, Gray and
#'   Miss decisions: color names or hexadecimal codes. The defaults are
#'   green, red, gray and orange. Transparency (an alpha value in the code)
#'   is not used in the heat maps.
#' @param linewidth Width of the curves, in the units of the \code{linewidth}
#'   aesthetic of \pkg{ggplot2}.
#' @param point_size Size of the points, in millimeters.
#' @param label_size Size of the text drawn in the plot, in millimeters: the
#'   labels of the thresholds, or the probabilities in the cells of the heat
#'   maps. \code{NULL} (the default) gives the size of the axis tick labels,
#'   \code{0.8 * base_size / ggplot2::.pt}.
#' @param base_size Base font size of \code{ggplot2::theme_bw()}, in points,
#'   which sets the size of the axis labels, tick labels, legend and caption.
#' @param legend_position Position of the legend: \code{"bottom"} (the
#'   default), \code{"top"}, \code{"left"}, \code{"right"} or \code{"none"}.
#'   To place the legend inside the plot, add \code{ggplot2::theme()}.
#' @param type Type of the plot: \code{NULL} (the default) for the curves of
#'   one endpoint and the heat maps per decision of two endpoints,
#'   \code{"curves"} (one endpoint), \code{"heatmap"} or \code{"overlay"}
#'   (two endpoints), or \code{"bars"} (one or two endpoints).
#' @param overlay Two endpoints only: \code{TRUE} is the same as
#'   \code{type = "overlay"} (the argument of version 1.0.0, kept for
#'   compatibility); \code{FALSE} (the default) leaves the type of the plot
#'   to \code{type}.
#' @param cell_values Heat maps and bar charts only: \code{TRUE} (the
#'   default) to write the probabilities in the cells of the heat maps (with
#'   \code{type = "overlay"}, the probability of the decision shown) or at
#'   the ends of the bars, or \code{FALSE} to leave them out. Scenarios that
#'   are not evaluable are marked "NE" in either case. The probabilities are
#'   rounded to two decimals, so a probability just below a step of the
#'   overlay (for example 0.499) is written as the value of the step (0.50)
#'   in a cell of the lower step.
#' @param percent Bar charts only: \code{TRUE} to draw the probabilities as
#'   percentages (from 0 to 100, written with one decimal), or \code{FALSE}
#'   (the default) as probabilities (from 0 to 1, written with two
#'   decimals).
#' @param horizontal Bar charts only: \code{TRUE} (the default) for
#'   horizontal bars, with the decisions on the vertical axis of each panel,
#'   or \code{FALSE} for vertical bars, with the decisions on the horizontal
#'   axis.
#' @param ... Not used; arguments given here are ignored with a warning.
#'
#' @return A \code{ggplot} object.
#'
#' @references
#' Yamaguchi, Y., Hu, H., Huang, Y., Han, C., Homma, G. and Wang, A.
#' (submitted). Bivariate Bayesian quantitative decision-making for two
#' endpoints in rare disease drug development.
#'
#' @examples
#' des <- design_binary(
#'   n_t = 12, n_c = 12,
#'   prior_t = prior_beta(0.5, 0.5), prior_c = prior_beta(0.5, 0.5),
#'   criterion = criterion_posterior(theta_tv = 0.2, theta_mav = 0.1,
#'                                   gamma_go = 0.5, gamma_nogo = 0.8)
#' )
#' oc <- qdm_oc(des, data.frame(pi_t = seq(0.2, 0.9, by = 0.05), pi_c = 0.4))
#' plot(oc)
#'
#' # Other colors, thinner lines, larger text and the legend on the right,
#' # with a title added by ggplot2
#' plot(oc, col_go = "darkgreen", col_nogo = "firebrick", linewidth = 0.6,
#'      base_size = 14, legend_position = "right") +
#'   ggplot2::labs(title = "Operating characteristics")
#'
#' # Two binary endpoints: one heat map per decision, or a single heat map
#' # of the decision with the highest probability in each cell
#' prior <- prior_dirichlet(rep(0.25, 4))
#' des2 <- design_binary2(
#'   n_t = 6, n_c = 6, prior_t = prior, prior_c = prior,
#'   criterion = criterion_posterior(theta_tv = c(0.15, 0.15),
#'                                   theta_mav = c(0.1, 0.1),
#'                                   gamma_go = 0.6, gamma_nogo = 0.6),
#'   nMC = 500
#' )
#' eff <- expand.grid(theta1 = c(0, 0.2, 0.4), theta2 = c(0, 0.2, 0.4))
#' oc2 <- qdm_oc(des2, data.frame(pi_t1 = 0.2 + eff$theta1,
#'                                pi_t2 = 0.2 + eff$theta2, rho_t = 0.3,
#'                                pi_c1 = 0.2, pi_c2 = 0.2, rho_c = 0.3),
#'               seed = 1)
#' plot(oc2)
#' plot(oc2, overlay = TRUE)
#' plot(oc2, overlay = TRUE, cell_values = FALSE)
#'
#' # Bar charts: one panel per scenario with the probabilities of the
#' # decisions
#' plot(oc2, type = "bars")
#' plot(oc2, type = "bars", percent = TRUE, horizontal = FALSE)
#' plot(oc, type = "bars")
#' @export
plot.qdm_oc <- function(x, col_go = "#658D1B", col_nogo = "#D91E49",
                        col_gray = "#939597", col_miss = "#E69F00",
                        linewidth = 1, point_size = 1.5, label_size = NULL,
                        base_size = 11, legend_position = "bottom",
                        type = NULL, overlay = FALSE, cell_values = TRUE,
                        percent = FALSE, horizontal = TRUE, ...) {
  design <- attr(x, "design")
  if (is.null(design)) {
    stop("'x' must be an unmodified result of qdm_oc().", call. = FALSE)
  }
  warn_unused_dots(list(...), "plot.qdm_oc")
  cols <- decision_colors(col_go = col_go, col_nogo = col_nogo,
                          col_gray = col_gray, col_miss = col_miss)
  style <- plot_style(linewidth = linewidth, point_size = point_size,
                      label_size = label_size, base_size = base_size,
                      legend_position = legend_position)
  check_flag(overlay, "overlay")
  check_flag(cell_values, "cell_values")
  check_flag(percent, "percent")
  check_flag(horizontal, "horizontal")
  type <- oc_plot_type(type, overlay, design$criterion$n_endpoints)
  if (type != "bars" && (percent || !horizontal)) {
    stop(paste("'percent' and 'horizontal' apply only to the bar charts",
               "(type = \"bars\")."), call. = FALSE)
  }
  if (type == "heatmap") {
    return(plot_oc_two(x, design, cols, style, cell_values))
  }
  if (type == "overlay") {
    return(plot_oc_overlay(x, design, cols, style, cell_values))
  }
  if (type == "bars") {
    return(plot_oc_bars(x, design, cols, style, cell_values, percent,
                        horizontal))
  }
  if (!cell_values) {
    stop("'cell_values' applies only to the heat maps and the bar charts.",
         call. = FALSE)
  }
  axis <- oc_axis(design, x)
  if (anyDuplicated(round(axis$x, 10)) > 0L) {
    stop(paste("The scenarios must have distinct values on the horizontal",
               "axis; plot scenarios with the same value separately."),
         call. = FALSE)
  }
  decisions <- c("Go", "NoGo", "Gray", "Miss")
  if (all(x$Miss <= 0)) {
    decisions <- decisions[1:3]
  }
  ord <- order(axis$x)
  long <- data.frame(
    x = rep(axis$x[ord], length(decisions)),
    prob = unlist(lapply(decisions, function(d) x[[d]][ord]),
                  use.names = FALSE),
    decision = factor(rep(decisions, each = nrow(x)), levels = decisions)
  )
  ltys <- c(Go = "solid", NoGo = "twodash", Gray = "dashed",
            Miss = "dotted")[decisions]
  ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$prob,
                                     colour = .data$decision,
                                     linetype = .data$decision)) +
    ggplot2::geom_vline(xintercept = axis$lines, colour = "gray40",
                        linetype = "dotted") +
    ggplot2::annotate("text", x = axis$lines, y = 1, label = axis$labels,
                      parse = TRUE, hjust = -0.15, vjust = 1,
                      colour = "gray30", size = style$label_size) +
    ggplot2::geom_line(linewidth = style$linewidth) +
    ggplot2::geom_point(size = style$point_size) +
    ggplot2::scale_colour_manual(values = cols[decisions]) +
    ggplot2::scale_linetype_manual(values = ltys) +
    ggplot2::scale_y_continuous(limits = c(0, 1),
                                breaks = seq(0, 1, by = 0.2)) +
    ggplot2::labs(x = axis$xlab, y = "Probability", colour = "Decision",
                  linetype = "Decision", caption = axis$caption) +
    style$theme +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
