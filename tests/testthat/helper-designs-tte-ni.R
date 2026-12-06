# Designs with a predictive criterion whose posterior predictive
# probabilities are computed by numerical integration (method = "NI" of
# design_tte()). References: Python_reference/ref_pred_tte.py
# (ref_pred_tte.out; the values below are checked against it by
# Dev/check_ref_pred_tte.py):
# - part A: complete follow-up (closed forms with beta prime
#   distributions), including the exact operating characteristics of XT3
#   and XP1 (and of XH, a hypothetical control, which is checked by
#   Python_reference/cpp_harness/check_pred_tte.py: its tables over the
#   whole range of the hazard take more than 10 seconds with the debug
#   build of devtools::load_all());
# - parts B and C: enrollment, dropout and an analysis at a time
#   (conduct_example): the probability of the future criterion given the
#   hazards computed on grids of the observed times (the method of
#   ref_exact_tte_qdm.py), integrated over the posterior distributions by
#   generalized Gauss-Laguerre rules (N1, E1, C1, C2; the package agrees
#   to about 1e-8);
# - part D: the exact operating characteristics of X4 (conduct_example in
#   both studies), with the predictive probability computed from the same
#   grids (coarser: the package agrees to about 3e-7);
# - part E: a simulation of 1e8 future studies of C4, whose future study is
#   analyzed during the enrollment (conduct_early; standard error 5e-5, the
#   package agrees to about 2e-5; the method of part C is about 1e-3 off
#   for this design).
# The other references are the closed forms of helper-designs-tte.R (T3,
# T4, P1, P2) and the simulation of future studies of the package
# (method = "MC"), which is independent of the numerical integration.

# Complete follow-up with an analysis at time 1000: for the hazards of the
# tests, the same probabilities as conduct_complete (the probability that a
# subject has no event by the analysis is below 1e-20), computed faster at
# the small hazards of the exact operating characteristics, whose grid of
# the hazard goes down to 1e-10 / (m * cut_time)
conduct_long <- conduct_tte(accrual_time = c(0, 1), cut_time = 1000)

# Analysis at time 4, during the enrollment (12 time units): no subject of a
# group of the future study is enrolled with probability (5 / 6)^m, where
# the estimate of the hazard is the prior mean (a point mass)
conduct_early <- conduct_tte(accrual_time = c(0, 6, 12), accrual_rate = c(1, 3),
                             cut_time = 4)

# m_c is not used with a fixed control
crit_ni <- function(theta = 0.05, m_c = 10L, direction = "greater") {
  criterion_predictive(theta, m_t = 10, m_c = m_c, gamma_go = 0.8,
                       gamma_nogo = 0.3, direction = direction)
}

ref_design_ni <- function(name, approach = "simulation") {
  g <- prior_gamma(0.1, 1)
  switch(
    name,
    # Fixed control 0.55, future study with enrollment and dropout analyzed
    # at time 15.44
    N1 = design_tte(30, 0, g, criterion = crit_ni(), milestone = 3,
                    conduct = conduct_example, fixed_c = 0.55,
                    method = "NI"),
    # Fixed control median 6, hazard ratio, future study analyzed at its
    # 5th event
    N2 = design_tte(30, 0, g, criterion = crit_ni(0.8, direction = "less"),
                    effect = "hazard_ratio", conduct = conduct_example,
                    conduct_future = conduct_r4, fixed_c = 6,
                    method = "NI"),
    # Hypothetical control (8 events in 60 time units)
    E1 = design_tte(30, 0, g, g, crit_ni(m_c = 8L), milestone = 3,
                    conduct = conduct_example,
                    hypothetical_c = hypothetical(data_tte(8, 60)),
                    method = "NI"),
    # Concurrent control, milestone survival
    C1 = design_tte(20, 20, g, g, crit_ni(m_c = 8L), milestone = 3,
                    conduct = conduct_example, method = "NI"),
    # Concurrent control, hazard ratio
    C2 = design_tte(30, 30, g, g, crit_ni(0.8, 8L, "less"),
                    effect = "hazard_ratio", conduct = conduct_example,
                    method = "NI"),
    # C1 with the future study analyzed during the enrollment
    C4 = design_tte(20, 20, g, g, crit_ni(m_c = 8L), milestone = 3,
                    conduct = conduct_example, conduct_future = conduct_early,
                    method = "NI"),
    # T4 with 10 future control subjects: one table for both groups
    C3 = design_tte(20, 20, g, g, crit_ni(m_c = 10L), milestone = 3,
                    conduct = conduct_complete, method = "NI"),
    # Exact operating characteristics with complete follow-up of both
    # studies: T3 and P1 with 10 subjects
    XT3 = design_tte(10, 0, g, criterion = crit_ni(), milestone = 3,
                     conduct = conduct_long, fixed_c = 0.55, method = "NI",
                     approach = approach),
    XP1 = design_tte(10, 0, g, criterion = crit_ni(0.8, direction = "less"),
                     effect = "hazard_ratio", conduct = conduct_long,
                     fixed_c = 6, method = "NI", approach = approach),
    # Fixed control, both studies conducted with conduct_example
    X4 = design_tte(8, 0, g, criterion = crit_ni(), milestone = 3,
                    conduct = conduct_example, fixed_c = 0.55,
                    method = "NI", approach = approach)
  )
}

# Posterior distributions of the hazards: prior Gamma(0.1, 1) with the data
# of T4 (t, c) or of the hazard ratio designs (t_hr, c_hr)
post_ni <- list(t = list(shape = 6.1, rate = 71),
                c = list(shape = 9.1, rate = 61),
                t_hr = list(shape = 12.1, rate = 201),
                c_hr = list(shape = 20.1, rate = 181),
                h = list(shape = 8.1, rate = 61))

# P(future effect > NULL) of the designs with the posterior distributions
# t and c (N1, E1, C1, C3, C4) or t_hr and c_hr (C2)
ref_above_ni <- c(N1 = 0.885603451116, E1 = 0.587855818148,
                  C1 = 0.64308784777, C2 = 0.333276694069,
                  C3 = 0.693707545837, C4 = 0.46283693)

# Exact operating characteristics: one row per scenario (median_t 6 and
# 12) and one column per pair of thresholds, (0.8, 0.3) and (0.6, 0.6)
ref_exact_ni <- list(
  XT3 = list(
    go = matrix(c(0.476632388574, 0.970784241007,
                  0.774508619979, 0.994613643788), 2),
    nogo = matrix(c(0.348713593669, 0.0121074234096,
                    0.0808563359486, 0.0010429866298), 2)
  ),
  XP1 = list(
    go = matrix(c(0.0124197787248, 0.561604476905,
                  0.106765323369, 0.827635185278), 2),
    nogo = matrix(c(0.954665917023, 0.277586878691,
                    0.676224547315, 0.0579362397926), 2)
  ),
  X4 = list(
    go = matrix(c(0.431359957104, 0.824024466121,
                  0.72260738079, 0.954624729714), 2),
    nogo = matrix(c(0.40588717117, 0.0896821021836,
                    0.106557657695, 0.00989241807536), 2)
  )
)
