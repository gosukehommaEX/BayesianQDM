# Comparison of the posterior predictive probabilities of one time-to-event
# endpoint computed by numerical integration (method = "NI" of
# design_tte()) with those estimated by simulating future studies
# (method = "MC", the default), and of the operating characteristics of a
# predictive criterion computed without simulation (approach = "exact" with
# method = "NI") with those simulated by the package. The routes share only
# the plug-in estimates of the future study: method = "NI" computes the
# probability of the future criterion given the hazards with the engine of
# the exact operating characteristics (src/oc_exact_tte.cpp) and integrates
# it over the posterior distributions (src/pred_tte_ni.cpp), while
# method = "MC" draws the hazards and the enrollment, event and dropout
# times of the future subjects (src/tte_simulation.cpp); the simulated
# operating characteristics draw the proof-of-concept studies.
#
# Designs: every form of the control group, both effect measures,
# informative and vague priors, enrollment that continues after the
# analysis, piecewise dropout hazards, analyses at a time and (without a
# control group in the future study) at an event, equal and unequal future
# groups.
#
# Verdict: PASS if the two probabilities differ by at most
# 4 sqrt(p (1 - p) / n) + 1e-4, where p is the probability computed without
# simulation and n the number of simulated future studies (nMC) or
# proof-of-concept studies (nsim), and FAIL otherwise.

pred_tte_designs <- function() {
  g <- prior_gamma(0.1, 1)
  inf <- prior_gamma(2, 20)
  # m_c is not used with a fixed control
  ms <- function(m_t, m_c = m_t) {
    criterion_predictive(theta_null = 0.05, m_t = m_t, m_c = m_c,
                         gamma_go = 0.8, gamma_nogo = 0.3)
  }
  hr <- function(m_t, m_c = m_t) {
    criterion_predictive(theta_null = 0.8, m_t = m_t, m_c = m_c,
                         gamma_go = 0.8, gamma_nogo = 0.3,
                         direction = "less")
  }
  # Enrollment with increasing rates, analysis after its end
  late <- conduct_tte(accrual_time = c(0, 5, 10, 15),
                      accrual_rate = c(0.4, 2, 4.5),
                      dropout_hazard = 0.00226, cut_time = 15.44)
  # Analysis during the enrollment, piecewise dropout hazard
  early <- conduct_tte(accrual_time = c(0, 6, 12), accrual_rate = c(1, 3),
                       dropout_time = c(0, 4),
                       dropout_hazard = c(0.02, 0.08), cut_time = 9)
  at_event <- conduct_tte(accrual_time = c(0, 12), dropout_hazard = 0.01,
                          cut_events = 20)
  no_dropout <- conduct_tte(accrual_time = c(0, 12), cut_events = 15)
  list(
    list(label = "Fixed control, milestone survival",
         args = list(n_t = 30, n_c = 0, prior_t = g, criterion = ms(60),
                     milestone = 3, conduct = late, fixed_c = 0.72)),
    list(label = "Fixed control, hazard ratio, analysis at an event",
         args = list(n_t = 30, n_c = 0, prior_t = g, criterion = hr(30),
                     effect = "hazard_ratio", conduct = at_event,
                     fixed_c = 6)),
    list(label = "Fixed control, analysis during the enrollment",
         args = list(n_t = 30, n_c = 0, prior_t = inf, criterion = ms(24),
                     milestone = 3, conduct = early, fixed_c = 0.72)),
    list(label = "Fixed control, analysis at an event, no dropout",
         args = list(n_t = 30, n_c = 0, prior_t = g, criterion = ms(20),
                     milestone = 3, conduct = no_dropout, fixed_c = 0.72)),
    list(label = "Hypothetical control, milestone survival",
         args = list(n_t = 30, n_c = 0, prior_t = g, prior_c = g,
                     criterion = ms(30, 20), milestone = 3, conduct = late,
                     hypothetical_c = hypothetical(data_tte(15, 120)))),
    list(label = "External control, hazard ratio, early analysis",
         args = list(n_t = 30, n_c = 0, prior_t = g, prior_c = g,
                     criterion = hr(20, 20), effect = "hazard_ratio",
                     conduct = early,
                     external_c = borrow(data_tte(30, 250), 0.5))),
    list(label = "Concurrent control, milestone survival",
         args = list(n_t = 30, n_c = 30, prior_t = inf, prior_c = g,
                     criterion = ms(40, 30), milestone = 3, conduct = late)),
    list(label = "Concurrent control, hazard ratio, equal future groups",
         args = list(n_t = 30, n_c = 30, prior_t = g, prior_c = g,
                     criterion = hr(20, 20), effect = "hazard_ratio",
                     conduct = early))
  )
}

validate_pred_tte <- function(n_mc = 200000L, seed = 2026L) {
  post_t <- list(shape = c(6.1, 15.1, 3.1), rate = c(71, 120, 60))
  post_conc <- list(shape = c(9.1, 12.1, 20.1), rate = c(61, 80, 100))
  rows <- list()
  for (d in pred_tte_designs()) {
    args_ni <- d$args
    args_ni$method <- "NI"
    args_mc <- d$args
    args_mc$method <- "MC"
    args_mc$nMC <- n_mc
    des_ni <- do.call(design_tte, args_ni)
    des_mc <- do.call(design_tte, args_mc)
    # Posterior distribution of the control hazard as the package computes
    # it (oc_sample_tte(), decide_tte()): from the data of a concurrent
    # control, and from the prior and the external or hypothetical data
    # otherwise (method = "MC" simulates from the distribution it is given)
    post_c <- switch(
      des_ni$control,
      concurrent = post_conc,
      fixed = NULL,
      posterior_tte(des_ni$prior_c, 0, 0, external = des_ni$external_c,
                    hypothetical = des_ni$hypothetical_c)
    )
    # P(future effect > NULL) is the probability of NoGo with
    # direction = "less" and of Go otherwise
    above <- function(des, ...) {
      p <- region_prob_tte(des, post_t, post_c)
      if (des$criterion$direction == "less") p$nogo else p$go
    }
    t0 <- proc.time()[["elapsed"]]
    ni <- above(des_ni)
    t_ni <- proc.time()[["elapsed"]] - t0
    set.seed(seed)
    mc <- above(des_mc)
    tol <- 4 * sqrt(ni * (1 - ni) / n_mc) + 1e-4
    rows <- c(rows, list(data.frame(
      design = d$label, n_mc = n_mc, shape_t = post_t$shape,
      rate_t = post_t$rate,
      shape_c = if (is.null(post_c)) NA_real_ else post_c$shape,
      rate_c = if (is.null(post_c)) NA_real_ else post_c$rate,
      ni = ni, mc = mc, abs_diff = abs(ni - mc),
      diff_tol = abs(ni - mc) / tol, seconds_ni = t_ni,
      stringsAsFactors = FALSE
    )))
  }
  res <- do.call(rbind, rows)
  res$verdict <- ifelse(res$diff_tol <= 1, "PASS", "FAIL")
  res
}

validate_pred_tte_oc <- function(nsim = 20000L, seed = 2026L) {
  cols <- c("Go", "NoGo", "Gray", "Miss")
  rows <- list()
  for (d in pred_tte_designs()) {
    if (d$args$n_c > 0) {
      next
    }
    scen <- data.frame(median_t = c(6, 8.5, 12))
    args_ex <- d$args
    args_ex$method <- "NI"
    args_ex$approach <- "exact"
    args_sim <- args_ex
    args_sim$approach <- "simulation"
    t0 <- proc.time()[["elapsed"]]
    ex <- qdm_oc(do.call(design_tte, args_ex), scen)
    t_ex <- proc.time()[["elapsed"]] - t0
    sim <- qdm_oc(do.call(design_tte, args_sim), scen, nsim = nsim,
                  seed = seed)
    p_ex <- as.matrix(ex[, cols])
    p_sim <- as.matrix(sim[, cols])
    tol <- 4 * sqrt(p_ex * (1 - p_ex) / nsim) + 1e-4
    for (i in seq_len(nrow(scen))) {
      rows <- c(rows, list(data.frame(
        design = d$label, nsim = nsim, median_t = scen$median_t[i],
        exact_Go = p_ex[i, 1], exact_NoGo = p_ex[i, 2],
        exact_Gray = p_ex[i, 3], exact_Miss = p_ex[i, 4],
        sim_Go = p_sim[i, 1], sim_NoGo = p_sim[i, 2],
        sim_Gray = p_sim[i, 3], sim_Miss = p_sim[i, 4],
        max_abs_diff = max(abs(p_ex[i, ] - p_sim[i, ])),
        max_diff_tol = max(abs(p_ex[i, ] - p_sim[i, ]) / tol[i, ]),
        seconds_exact = t_ex, stringsAsFactors = FALSE
      )))
    }
  }
  res <- do.call(rbind, rows)
  res$verdict <- ifelse(res$max_diff_tol <= 1, "PASS", "FAIL")
  res
}

# Self-check: shifting every predictive probability computed by numerical
# integration by 0.01 (the tolerance is at most 0.0046), and every exact
# probability of Go by 0.05 (and that of Gray by -0.05; the tolerance is at
# most 0.015), must give FAIL, so that the comparisons are not vacuous.
pred_tte_self_check <- function(res, res_oc) {
  tol <- 4 * sqrt(res$ni * (1 - res$ni) / res$n_mc) + 1e-4
  fail <- abs(res$ni + 0.01 - res$mc) > tol
  ex <- cbind(res_oc$exact_Go + 0.05, res_oc$exact_NoGo,
              res_oc$exact_Gray - 0.05, res_oc$exact_Miss)
  sim <- cbind(res_oc$sim_Go, res_oc$sim_NoGo, res_oc$sim_Gray,
               res_oc$sim_Miss)
  p <- cbind(res_oc$exact_Go, res_oc$exact_NoGo, res_oc$exact_Gray,
             res_oc$exact_Miss)
  tol_oc <- 4 * sqrt(p * (1 - p) / res_oc$nsim) + 1e-4
  fail_oc <- apply(abs(ex - sim) > tol_oc, 1, any)
  list(n_checked = nrow(res) + nrow(res_oc),
       n_fail = sum(fail) + sum(fail_oc), ok = all(fail) && all(fail_oc))
}
