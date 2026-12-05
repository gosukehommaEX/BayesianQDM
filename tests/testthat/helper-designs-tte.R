# Designs shared by the tests of the time-to-event endpoint. They are the
# designs T1 to T6 of Python_reference/ref_fixed_tte_qdm.py, whose results
# (Gamma distribution functions, an independent numerical integration of
# the distribution of the difference of milestone survival probabilities,
# beta prime distributions of the total observed time with complete
# follow-up) are used as references. 'approach' is passed to design_tte()
# by tte_approach() (NULL: the approach of the tests of the computations).
crit_tte <- function(gamma_go = 0.6, gamma_nogo = 0.8, tv = 0.15, mav = 0) {
  criterion_posterior(theta_tv = tv, theta_mav = mav, gamma_go = gamma_go,
                      gamma_nogo = gamma_nogo)
}

# design_tte() with 'approach', or, when it is NULL, with the approach of
# the tests of the computations: "exact" with a posterior criterion,
# except for the milestone survival with a concurrent control group, and
# "simulation" otherwise (the default of design_tte(), "simulation", is
# tested in test-design_tte.R and test-design_approach.R)
tte_approach <- function(approach, ...) {
  if (is.null(approach)) {
    des <- design_tte(...)
    exact <- des$criterion$type == "posterior" &&
      !(des$control == "concurrent" && des$effect == "milestone")
    approach <- if (exact) "exact" else "simulation"
  }
  design_tte(..., approach = approach)
}

# Complete follow-up: enrollment within one time unit, no dropout and an
# analysis long after the last event, so every subject has an event and the
# total observed time of n subjects is Gamma(n, hazard)
conduct_complete <- conduct_tte(accrual_time = c(0, 1), cut_time = 1e6)
# Enrollment with increasing rates over 15 time units, a small dropout hazard
# and an analysis at time 15.44
conduct_example <- conduct_tte(accrual_time = c(0, 5, 10, 15),
                               accrual_rate = c(0.4, 2, 4.5),
                               dropout_hazard = 0.00226, cut_time = 15.44)

ref_design_tte <- function(name, nMC = 10000L, approach = NULL,
                           method = "MC") {
  g <- prior_gamma(0.1, 1)
  # design_tte() with the approach of the reference design
  tte_design <- function(...) tte_approach(approach, ...)
  switch(
    name,
    # Fixed control, posterior criterion
    T1 = tte_design(30, 0, g, criterion = crit_tte(), milestone = 3,
                    conduct = conduct_complete, fixed_c = 0.72),
    # Concurrent control, posterior criterion
    T2 = tte_design(20, 20, g, g, crit_tte(), milestone = 3,
                    conduct = conduct_example),
    # Fixed control, predictive criterion, complete follow-up of the future
    # study
    T3 = tte_design(30, 0, g,
                    criterion = criterion_predictive(0.05, m_t = 10,
                                                     gamma_go = 0.8,
                                                     gamma_nogo = 0.3),
                    milestone = 3, conduct = conduct_complete,
                    fixed_c = 0.55, nMC = nMC, method = method),
    # Concurrent control, predictive criterion
    T4 = tte_design(20, 20, g, g,
                    criterion_predictive(0.05, m_t = 10, m_c = 8,
                                         gamma_go = 0.8, gamma_nogo = 0.3),
                    milestone = 3, conduct = conduct_complete, nMC = nMC,
                    method = method),
    # Hypothetical control
    T5 = tte_design(30, 0, g, g, crit_tte(), milestone = 3,
                    conduct = conduct_example,
                    hypothetical_c = hypothetical(data_tte(8, 60))),
    # External control only, external treatment data
    T6 = tte_design(30, 0, g, g, crit_tte(), milestone = 3,
                    conduct = conduct_example,
                    external_t = borrow(data_tte(4, 30), 0.5),
                    external_c = borrow(data_tte(20, 100), 0.5))
  )
}

# Observed data of the reference cases
ref_data_tte <- list(
  T1 = list(t = data_tte(6, 150), c = NULL),
  T2 = list(t = data_tte(5, 40), c = data_tte(9, 35)),
  T3 = list(t = data_tte(6, 70), c = NULL),
  T4 = list(t = data_tte(6, 70), c = data_tte(9, 60)),
  T5 = list(t = data_tte(6, 150), c = NULL),
  T6 = list(t = data_tte(6, 150), c = NULL)
)

# Reference probabilities of the Go and NoGo regions
ref_prob_tte <- list(
  T1 = c(go = 0.686259165773, nogo = 0.00106102273767),
  T2 = c(go = 0.665455253873, nogo = 0.0899531660407),
  T3 = c(go = 0.917785289262, nogo = 1 - 0.917785289262),
  T4 = c(go = 0.69356649484, nogo = 1 - 0.69356649484),
  T5 = c(go = 0.713482708146, nogo = 0.0137418340154),
  T6 = c(go = 0.920053158435, nogo = 0.00182044277956)
)

# Designs with the hazard ratio (direction = "less"), whose references are
# computed by Python_reference/ref_hazard_ratio.py (integration over the
# control hazard, exact operating characteristics with complete follow-up,
# beta distributions of the future total observed time).
crit_hr <- function(gamma_go = 0.6, gamma_nogo = 0.7, tv = 0.7, mav = 1) {
  criterion_posterior(theta_tv = tv, theta_mav = mav, gamma_go = gamma_go,
                      gamma_nogo = gamma_nogo, direction = "less")
}

ref_design_hr <- function(name, nMC = 10000L, approach = NULL,
                          method = "MC") {
  g <- prior_gamma(0.1, 1)
  # design_tte() with the approach of the reference design
  tte_design <- function(...) tte_approach(approach, ...)
  pred <- function(m_c = 10L) {
    criterion_predictive(0.8, m_t = 10, m_c = m_c, gamma_go = 0.8,
                         gamma_nogo = 0.3, direction = "less")
  }
  switch(
    name,
    # Concurrent control, complete follow-up
    H1 = tte_design(30, 30, g, g, crit_hr(), effect = "hazard_ratio",
                    conduct = conduct_complete),
    # Fixed control median survival time 6
    H2 = tte_design(30, 0, g, criterion = crit_hr(), effect = "hazard_ratio",
                    conduct = conduct_complete, fixed_c = 6),
    # Hypothetical control
    H3 = tte_design(30, 0, g, g, crit_hr(), effect = "hazard_ratio",
                    conduct = conduct_example,
                    hypothetical_c = hypothetical(data_tte(15, 100))),
    # External control only, external treatment data
    H4 = tte_design(30, 0, g, g, crit_hr(), effect = "hazard_ratio",
                    conduct = conduct_example,
                    external_t = borrow(data_tte(6, 80), 0.5),
                    external_c = borrow(data_tte(30, 250), 0.5)),
    # Predictive criterion, fixed control, complete follow-up of the future
    # study
    P1 = tte_design(30, 0, g, criterion = pred(), effect = "hazard_ratio",
                    conduct = conduct_complete, fixed_c = 6, nMC = nMC,
                    method = method),
    # Predictive criterion, concurrent control
    P2 = tte_design(30, 30, g, g, pred(8L), effect = "hazard_ratio",
                    conduct = conduct_complete, nMC = nMC, method = method)
  )
}

ref_data_hr <- list(t = data_tte(12, 200), c = data_tte(20, 180))

# Reference probabilities of the Go and NoGo regions
ref_prob_hr <- list(
  H1 = c(go = 0.7684632159696, nogo = 0.04182312222888),
  H2 = c(go = 0.8796664434856, nogo = 0.004229518766598),
  H3 = c(go = 0.9250389365495, nogo = 0.009394232547511),
  H4 = c(go = 0.7863715579954, nogo = 0.03986519327619),
  P1 = c(go = 0.833021537865, nogo = 1 - 0.833021537865),
  P2 = c(go = 0.751839324506, nogo = 1 - 0.751839324506)
)

# Designs with enrollment during the study, dropout and analyses at a time
# or at an event, whose operating characteristics computed without
# simulation are compared with Python_reference/ref_exact_tte_qdm.py, an
# independent computation on grids of the observed times of the subjects
# (convolutions by FFT and Richardson extrapolation;
# ref_exact_tte_qdm.out). The references are accurate to about 1e-9 for
# the analyses at a time (R1 to R3, R6) and to about 1e-7 for those at an
# event (R4, R5), which also integrate over the time of the analysis. For
# the milestone survival with a concurrent control group (R7, R8), the
# bound of the Go criterion is computed at every grid point of the control
# total time by its own quadrature and regula falsi; R8, with an analysis
# during the enrollment, is accurate to about 3e-8.
conduct_r2 <- conduct_tte(accrual_time = c(0, 6, 12), accrual_rate = c(1, 3),
                          dropout_time = c(0, 4),
                          dropout_hazard = c(0.02, 0.08), cut_time = 9)
conduct_r3 <- conduct_tte(accrual_time = c(0, 8), dropout_hazard = 0.03,
                          cut_time = 14)
conduct_r4 <- conduct_tte(accrual_time = c(0, 8), dropout_hazard = 0.05,
                          cut_events = 5)
conduct_r7 <- conduct_tte(accrual_time = c(0, 8), cut_time = 14)
conduct_r5 <- conduct_tte(accrual_time = c(0, 5, 10, 15),
                          accrual_rate = c(0.4, 2, 4.5),
                          dropout_hazard = 0.00226, cut_events = 4)

ref_design_exact_tte <- function(name, gamma_go = 0.6, gamma_nogo = NULL,
                                 approach = NULL) {
  g <- prior_gamma(0.1, 1)
  # design_tte() with the approach of the reference design
  tte_design <- function(...) tte_approach(approach, ...)
  ms <- crit_tte(gamma_go, if (is.null(gamma_nogo)) 0.8 else gamma_nogo)
  hr <- crit_hr(gamma_go, if (is.null(gamma_nogo)) 0.7 else gamma_nogo)
  switch(
    name,
    # Fixed control, milestone survival, analysis at a time
    R1 = tte_design(8, 0, g, criterion = ms, milestone = 3,
                    conduct = conduct_example, fixed_c = 0.72),
    # External control data only, hazard ratio, analysis during the
    # enrollment, piecewise dropout hazard
    R2 = tte_design(6, 0, g, g, hr, effect = "hazard_ratio",
                    conduct = conduct_r2,
                    external_c = borrow(data_tte(20, 150), 0.5)),
    # Concurrent control, hazard ratio
    R3 = tte_design(5, 4, g, g, hr, effect = "hazard_ratio",
                    conduct = conduct_r3),
    # Concurrent control, hazard ratio, analysis at the 5th event
    R4 = tte_design(4, 4, g, g, hr, effect = "hazard_ratio",
                    conduct = conduct_r4),
    # Fixed control, milestone survival, analysis at the 4th event
    R5 = tte_design(8, 0, g, criterion = ms, milestone = 3,
                    conduct = conduct_r5, fixed_c = 0.72),
    # External control data only, milestone survival (bound found by root
    # finding), analysis during the enrollment, piecewise dropout hazard
    R6 = tte_design(6, 0, g, g, ms, milestone = 3, conduct = conduct_r2,
                    external_c = borrow(data_tte(20, 100), 0.5)),
    # Concurrent control, milestone survival (the bound of the Go
    # criterion is a curve), analysis after the enrollment, no dropout
    R7 = tte_design(3, 3, g, g, ms, milestone = 3, conduct = conduct_r7),
    # Concurrent control, milestone survival, analysis during the
    # enrollment, piecewise dropout hazard
    R8 = tte_design(4, 3, g, g, ms, milestone = 3, conduct = conduct_r2)
  )
}

# Probabilities of meeting the Go criterion, the NoGo criterion and both:
# one row per scenario and one column per pair of thresholds (written by
# a script from ref_exact_tte_qdm.out)
ref_exact_tte <- list(
  R1 = list(
    scenarios = data.frame(median_t = c(6, 12)),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.8, 0.4), tol = 1e-8,
    go = matrix(c(0.104431913552, 0.412708218681, 0.269956135234,
                  0.682434840898), 2),
    nogo = matrix(c(0.179474473365, 0.0211692558863, 0.555538314069,
                    0.166526208761), 2),
    both = matrix(c(0, 0, 1.34242323414e-06, 1.08221936057e-06), 2)
  ),
  R2 = list(
    scenarios = data.frame(median_t = c(6, 12)),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.7, 0.4), tol = 1e-8,
    go = matrix(c(0.458098160891, 0.698764878814, 0.736741368008,
                  0.900399809969), 2),
    nogo = matrix(c(0.160652767446, 0.0509232089865, 0.414248634132,
                    0.197233904965), 2),
    both = matrix(c(0, 0, 0.15099000214, 0.0976337149337), 2)
  ),
  R3 = list(
    scenarios = data.frame(median_t = c(6, 10), median_c = 6),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.7, 0.4), tol = 1e-8,
    go = matrix(c(0.266689723786, 0.481095919066, 0.53583802276,
                  0.744750463411), 2),
    nogo = matrix(c(0.324998186541, 0.163535928346, 0.602457459741,
                    0.388589670014), 2),
    both = matrix(c(0, 0, 0.138295482501, 0.133340133425), 2)
  ),
  R4 = list(
    scenarios = data.frame(median_t = c(6, 10), median_c = 6),
    gamma_go = 0.6, gamma_nogo = 0.7, tol = 3e-7,
    go = matrix(c(0.2706705119, 0.469412131039), 2),
    nogo = matrix(c(0.305297676617, 0.153029323443), 2),
    both = matrix(c(0, 0), 2)
  ),
  R5 = list(
    scenarios = data.frame(median_t = c(6, 12)),
    gamma_go = 0.6, gamma_nogo = 0.8, tol = 3e-7,
    go = matrix(c(0.00693706281599, 0.229138816792), 2),
    nogo = matrix(c(0.219185617282, 0.0333360572151), 2),
    both = matrix(c(0, 0), 2)
  ),
  R6 = list(
    scenarios = data.frame(median_t = c(6, 12)),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.8, 0.4), tol = 1e-8,
    go = matrix(c(0.524682931043, 0.756252655483, 0.803845160441,
                  0.933557647221), 2),
    nogo = matrix(c(0.0374943747458, 0.0083664622632, 0.260934020194,
                    0.102748236351), 2),
    both = matrix(c(0, 0, 0.0648306328833, 0.0363175414337), 2)
  ),
  R7 = list(
    scenarios = data.frame(median_t = c(9, 6), median_c = 6),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.8, 0.4), tol = 1e-8,
    go = matrix(c(0.277011610402, 0.182625477106, 0.543008801706,
                  0.418366557869), 2),
    nogo = matrix(c(0.136528163846, 0.231208755233, 0.450069719078,
                    0.598846104783), 2),
    both = matrix(c(5.76998916443e-19, 2.35902711347e-17, 0.0218943299525,
                    0.0316697846521), 2)
  ),
  R8 = list(
    scenarios = data.frame(median_t = c(12, 6), median_c = 6),
    gamma_go = c(0.6, 0.3), gamma_nogo = c(0.8, 0.4), tol = 1e-7,
    go = matrix(c(0.279465852765, 0.215409989718, 0.383760846377,
                  0.338987023583), 2),
    nogo = matrix(c(0.190437289412, 0.313135234783, 0.630637639374,
                    0.697350137173), 2),
    both = matrix(c(1.28109799734e-18, 1.28107960905e-18, 0.0252340474826,
                    0.0414254540329), 2)
  )
)
