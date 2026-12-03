# Comparison of the operating characteristics of one time-to-event endpoint
# computed without simulation (approach = "exact", the default with a
# posterior criterion except for the milestone survival with a concurrent
# control group) with those simulated by the package
# (approach = "simulation"). The two routes share only the posterior
# probabilities of the regions for given data: the exact route writes each
# criterion as a bound on the total observed time of the treatment group
# and integrates the distributions of the numbers of events and the total
# observed times (src/oc_exact_tte.cpp), while the simulation draws the
# enrollment, event and dropout times of the subjects of nsim studies
# (src/tte_simulation.cpp) and computes the probabilities of the regions of
# each study.
#
# Designs: every form of the control group (a concurrent control group,
# external control data only, a hypothetical control, a fixed control),
# both effect measures (with a concurrent control group, the milestone
# survival has a curved bound and approach = "exact" is requested), vague
# and informative priors, external data, enrollment that continues after
# the analysis, piecewise dropout hazards, analyses at a time and at an
# event (also with a probability that fewer events than the target occur),
# and thresholds with gamma_go + gamma_nogo <= 1 (Miss decisions
# possible).
#
# Verdict for each design and scenario: PASS if the exact and the simulated
# probabilities of Go, NoGo, Gray and Miss all differ by at most
# 4 sqrt(p (1 - p) / nsim) + 1e-4, where p is the exact probability, and
# FAIL otherwise.

exact_tte_designs <- function() {
  g <- prior_gamma(0.1, 1)
  ms <- criterion_posterior(theta_tv = 0.15, theta_mav = 0, gamma_go = 0.6,
                            gamma_nogo = 0.8)
  hr <- function(gamma_go = 0.6, gamma_nogo = 0.7) {
    criterion_posterior(theta_tv = 0.7, theta_mav = 1, gamma_go = gamma_go,
                        gamma_nogo = gamma_nogo, direction = "less")
  }
  # Enrollment with increasing rates, analysis after its end
  late <- conduct_tte(accrual_time = c(0, 5, 10, 15),
                      accrual_rate = c(0.4, 2, 4.5),
                      dropout_hazard = 0.00226, cut_time = 15.44)
  # Analysis during the enrollment, piecewise dropout hazard
  early <- conduct_tte(accrual_time = c(0, 6, 12), accrual_rate = c(1, 3),
                       dropout_time = c(0, 4),
                       dropout_hazard = c(0.02, 0.08), cut_time = 9)
  # Analyses at an event
  at_event <- function(k) {
    conduct_tte(accrual_time = c(0, 12), dropout_hazard = 0.01,
                cut_events = k)
  }
  # Large dropout hazard: fewer events than the target are likely
  few <- conduct_tte(accrual_time = c(0, 6, 12), accrual_rate = c(1, 3),
                     dropout_time = c(0, 4), dropout_hazard = c(0.02, 0.3),
                     cut_events = 18)
  list(
    list(label = "Fixed control, milestone survival",
         args = list(n_t = 30, n_c = 0, prior_t = g, criterion = ms,
                     milestone = 3, conduct = late, fixed_c = 0.72)),
    list(label = "Fixed control, hazard ratio, analysis at an event",
         args = list(n_t = 30, n_c = 0, prior_t = g, criterion = hr(),
                     effect = "hazard_ratio", conduct = at_event(20),
                     fixed_c = 6)),
    list(label = "Hypothetical control, milestone survival",
         args = list(n_t = 30, n_c = 0, prior_t = g, prior_c = g,
                     criterion = ms, milestone = 3, conduct = late,
                     hypothetical_c = hypothetical(data_tte(8, 60)))),
    list(label = paste("External control data only, milestone survival,",
                       "external treatment data, analysis during the",
                       "enrollment"),
         args = list(n_t = 30, n_c = 0, prior_t = g, prior_c = g,
                     criterion = ms, milestone = 3, conduct = early,
                     external_t = borrow(data_tte(4, 30), 0.5),
                     external_c = borrow(data_tte(20, 100), 0.5))),
    list(label = paste("External control data only, hazard ratio,",
                       "informative prior"),
         args = list(n_t = 20, n_c = 0, prior_t = prior_gamma(4, 40),
                     prior_c = g, criterion = hr(), effect = "hazard_ratio",
                     conduct = early,
                     external_c = borrow(data_tte(30, 250), 0.5))),
    list(label = "Concurrent control, hazard ratio",
         args = list(n_t = 30, n_c = 30, prior_t = g, prior_c = g,
                     criterion = hr(), effect = "hazard_ratio",
                     conduct = late)),
    list(label = "Concurrent control, hazard ratio, gamma_go + gamma_nogo < 1",
         args = list(n_t = 30, n_c = 30, prior_t = g, prior_c = g,
                     criterion = hr(0.3, 0.4), effect = "hazard_ratio",
                     conduct = late)),
    list(label = "Concurrent control, hazard ratio, analysis at an event",
         args = list(n_t = 30, n_c = 20, prior_t = g, prior_c = g,
                     criterion = hr(), effect = "hazard_ratio",
                     conduct = at_event(40))),
    list(label = paste("Concurrent control, hazard ratio, analysis at an",
                       "event that may not occur"),
         args = list(n_t = 10, n_c = 10, prior_t = g, prior_c = g,
                     criterion = hr(), effect = "hazard_ratio",
                     conduct = few)),
    list(label = "Concurrent control, milestone survival",
         args = list(n_t = 20, n_c = 20, prior_t = g, prior_c = g,
                     criterion = ms, milestone = 3, conduct = late)),
    list(label = paste("Concurrent control, milestone survival, MAV 0.05,",
                       "gamma_go + gamma_nogo < 1, analysis during the",
                       "enrollment"),
         args = list(n_t = 10, n_c = 10, prior_t = g, prior_c = g,
                     criterion = criterion_posterior(
                       theta_tv = 0.15, theta_mav = 0.05, gamma_go = 0.4,
                       gamma_nogo = 0.5
                     ),
                     milestone = 3, conduct = early))
  )
}

validate_exact_tte <- function(nsim = 20000L, seed = 2026L) {
  cols <- c("Go", "NoGo", "Gray", "Miss")
  rows <- list()
  for (d in exact_tte_designs()) {
    concurrent <- d$args$n_c > 0
    scen <- if (concurrent) {
      data.frame(median_t = c(6, 8.5, 12), median_c = 6)
    } else {
      data.frame(median_t = c(6, 8.5, 12))
    }
    args_ex <- d$args
    args_ex$approach <- "exact"
    args_sim <- d$args
    args_sim$approach <- "simulation"
    des <- do.call(design_tte, args_ex)
    des_sim <- do.call(design_tte, args_sim)
    ex <- suppressWarnings(qdm_oc(des, scen))
    sim <- suppressWarnings(qdm_oc(des_sim, scen, nsim = nsim, seed = seed))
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
        stringsAsFactors = FALSE
      )))
    }
  }
  res <- do.call(rbind, rows)
  res$verdict <- ifelse(res$max_diff_tol <= 1, "PASS", "FAIL")
  res
}

# Self-check: shifting every exact probability of Go by 0.05 (and that of
# Gray by -0.05) must give FAIL, so that the comparison is not vacuous (the
# tolerance is at most 0.015).
exact_tte_self_check <- function(res) {
  ex <- cbind(res$exact_Go + 0.05, res$exact_NoGo, res$exact_Gray - 0.05,
              res$exact_Miss)
  sim <- cbind(res$sim_Go, res$sim_NoGo, res$sim_Gray, res$sim_Miss)
  p <- cbind(res$exact_Go, res$exact_NoGo, res$exact_Gray, res$exact_Miss)
  tol <- 4 * sqrt(p * (1 - p) / res$nsim) + 1e-4
  fail <- apply(abs(ex - sim) > tol, 1, any)
  list(n_checked = nrow(res), n_fail = sum(fail), ok = all(fail))
}
