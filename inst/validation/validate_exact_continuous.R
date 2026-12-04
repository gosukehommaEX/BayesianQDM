# Comparison of the operating characteristics of one continuous endpoint
# computed without simulation (approach = "exact") with those simulated by
# the package (approach = "simulation", the default). The two routes share
# only the probabilities of the regions for given data: the exact route
# writes each criterion as a threshold on the observed means and integrates
# the normal and chi-square distributions of the sufficient statistics by
# quadrature (src/oc_exact_continuous.cpp), while the simulation draws the
# sufficient statistics of nsim studies and computes the probabilities of
# the regions of each study.
#
# Designs: every form of the control group (concurrent, external data only,
# hypothetical, fixed), vague and informative priors, external data, the
# posterior and the posterior predictive criteria, thresholds with
# gamma_go + gamma_nogo <= 1 (Miss decisions possible) and an endpoint on
# which smaller effects are favorable, each with method "NI" and "MM"
# (except the fixed control, which does not use the method).
#
# Verdict for each design, method and scenario: PASS if the exact and the
# simulated probabilities of Go, NoGo, Gray and Miss all differ by at most
# 4 sqrt(p (1 - p) / nsim) + 1e-4, where p is the exact probability, and
# FAIL otherwise. The number of simulated studies is smaller with method
# "NI" (and the fixed control), whose probabilities for each study need
# numerical integration, than with method "MM".

exact_continuous_designs <- function() {
  vague <- prior_vague()
  crit <- criterion_posterior(theta_tv = 30, theta_mav = 15, gamma_go = 0.6,
                              gamma_nogo = 0.7)
  pred <- criterion_predictive(theta_null = 10, m_t = 40, m_c = 30,
                               gamma_go = 0.8, gamma_nogo = 0.7)
  ext_t <- borrow(data_continuous(6, 20, 30), 0.5)
  ext_c <- borrow(data_continuous(30, -12, 20), 0.4)
  hyp <- hypothetical(mean = -10, r = 1.5)
  list(
    list(label = "Concurrent control, vague priors",
         args = list(n_t = 12, n_c = 12, prior_t = vague, prior_c = vague,
                     criterion = crit)),
    list(label = "Concurrent control, gamma_go + gamma_nogo < 1",
         args = list(n_t = 12, n_c = 12, prior_t = vague, prior_c = vague,
                     criterion = criterion_posterior(30, 15, 0.3, 0.4))),
    list(label = "Concurrent control, predictive criterion",
         args = list(n_t = 12, n_c = 12, prior_t = vague, prior_c = vague,
                     criterion = pred)),
    list(label = "Concurrent control, external control data",
         args = list(n_t = 12, n_c = 12, prior_t = vague, prior_c = vague,
                     criterion = crit, external_c = ext_c)),
    list(label = "Concurrent control, informative priors, external data",
         args = list(n_t = 10, n_c = 8, prior_t = prior_nix(5, 2, 4, 20),
                     prior_c = prior_nix(-5, 1, 3, 25), criterion = crit,
                     external_t = ext_t, external_c = ext_c)),
    list(label = "Concurrent control, smaller effects favorable",
         args = list(n_t = 12, n_c = 12, prior_t = prior_nix(-5, 2, 4, 20),
                     prior_c = vague,
                     criterion = criterion_posterior(-30, -15, 0.6, 0.7,
                                                     direction = "less"),
                     external_c = borrow(data_continuous(30, 12, 20), 0.4)),
         sign = -1),
    list(label = "External control data only, informative prior",
         args = list(n_t = 12, n_c = 0, prior_t = prior_nix(0, 1, 2, 25),
                     prior_c = vague, criterion = crit, external_c = ext_c)),
    list(label = "External control data only, predictive criterion",
         args = list(n_t = 12, n_c = 0, prior_t = vague, prior_c = vague,
                     criterion = pred, external_c = ext_c)),
    list(label = "Hypothetical control, vague prior",
         args = list(n_t = 12, n_c = 0, prior_t = vague, criterion = crit,
                     hypothetical_c = hyp)),
    list(label = "Hypothetical control, informative prior",
         args = list(n_t = 12, n_c = 0, prior_t = prior_nix(5, 2, 4, 20),
                     criterion = crit, hypothetical_c = hyp)),
    list(label = "Fixed control, vague prior",
         args = list(n_t = 12, n_c = 0, prior_t = vague, criterion = crit,
                     fixed_c = -10), fixed = TRUE),
    list(label = "Fixed control, external treatment data",
         args = list(n_t = 12, n_c = 0, prior_t = vague, criterion = crit,
                     external_t = ext_t, fixed_c = -10), fixed = TRUE)
  )
}

validate_exact_continuous <- function(nsim = c(NI = 20000L, MM = 100000L),
                                      seed = 2026L) {
  cols <- c("Go", "NoGo", "Gray", "Miss")
  rows <- list()
  for (d in exact_continuous_designs()) {
    sgn <- if (is.null(d$sign)) 1 else d$sign
    concurrent <- d$args$n_c > 0
    scen <- if (concurrent) {
      data.frame(mu_t = sgn * c(0, 20, 40), sd_t = 25, mu_c = 0, sd_c = 25)
    } else {
      data.frame(mu_t = sgn * c(0, 20, 40), sd_t = 20)
    }
    methods <- if (isTRUE(d$fixed)) "NI" else c("NI", "MM")
    for (m in methods) {
      des <- do.call(design_continuous,
                     c(d$args, list(method = m, approach = "exact")))
      des_sim <- do.call(design_continuous,
                         c(d$args, list(method = m,
                                        approach = "simulation")))
      ex <- suppressWarnings(qdm_oc(des, scen))
      n_sim <- nsim[[m]]
      sim <- suppressWarnings(qdm_oc(des_sim, scen, nsim = n_sim,
                                     seed = seed))
      p_ex <- as.matrix(ex[, cols])
      p_sim <- as.matrix(sim[, cols])
      tol <- 4 * sqrt(p_ex * (1 - p_ex) / n_sim) + 1e-4
      for (i in seq_len(nrow(scen))) {
        rows <- c(rows, list(data.frame(
          design = d$label, method = m, nsim = n_sim, mu_t = scen$mu_t[i],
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
  }
  res <- do.call(rbind, rows)
  res$verdict <- ifelse(res$max_diff_tol <= 1, "PASS", "FAIL")
  res
}

# Self-check: shifting every exact probability of Go by 0.05 (and that of
# Gray by -0.05) must give FAIL, so that the comparison is not vacuous (the
# tolerance is at most 0.015).
exact_continuous_self_check <- function(res) {
  ex <- cbind(res$exact_Go + 0.05, res$exact_NoGo, res$exact_Gray - 0.05,
              res$exact_Miss)
  sim <- cbind(res$sim_Go, res$sim_NoGo, res$sim_Gray, res$sim_Miss)
  p <- cbind(res$exact_Go, res$exact_NoGo, res$exact_Gray, res$exact_Miss)
  tol <- 4 * sqrt(p * (1 - p) / res$nsim) + 1e-4
  fail <- apply(abs(ex - sim) > tol, 1, any)
  list(n_checked = nrow(res), n_fail = sum(fail), ok = all(fail))
}
