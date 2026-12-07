# Operating characteristics of a time-to-event design computed without
# simulation. References:
# - complete follow-up (every subject has an event): the total observed time
#   of n subjects is Gamma(n, hazard), so that the probabilities with a fixed
#   control are Gamma probabilities, computed below;
# - design H1: Python_reference/ref_hazard_ratio.py (exact operating
#   characteristics with complete follow-up);
# - designs R1 to R8 of helper-designs-tte.R (ref_exact_tte):
#   Python_reference/ref_exact_tte_qdm.py, an independent computation on
#   grids of the observed times of the subjects (for the milestone survival
#   with a concurrent control group, R7 and R8, with the bound computed at
#   every grid point by its own quadrature and regula falsi);
# - the simulation of the package (approach = "simulation").

test_that("oc_exact_tte() collects the constants of the computation", {
  des <- ref_design_exact_tte("R2")
  x <- oc_exact_tte(des, data.frame(median_t = c(6, 12)))
  expect_true(x$per_scenario)
  expect_identical(x$method,
                   paste("numerical integration over the numbers of events",
                         "and the total observed times; probabilities by",
                         "exact computation (F distribution)"))
  e <- x$exact
  expect_identical(e$type, "tte")
  expect_identical(c(e$n_t, e$n_c, e$control, e$effect), c(6L, 0L, 1L, 1L))
  expect_true(e$less)
  expect_identical(c(e$t0, e$fixed), c(1, 0))
  # Prior Gamma(0.1, 1) plus half of 20 events in 150 time units
  expect_equal(c(e$a_t0, e$b_t0, e$a_c0, e$b_c0), c(0.1, 1, 10.1, 76))
  expect_equal(c(e$q_go, e$q_nogo), c(0.7, 1))
  expect_equal(e$lam_t, log(2) / c(6, 12))
  expect_identical(e$lam_c, c(1, 1))
  expect_identical(e$acc_time, c(0, 6, 12))
  # Relative rates 1 and 3 over two intervals of 6 time units
  expect_equal(e$acc_cum, c(0.25, 1))
  expect_identical(e$drop_start, c(0, 4))
  expect_identical(e$drop_hazard, c(0.02, 0.08))
  expect_identical(c(e$cut_time, e$cut_events), c(9, 0))
  expect_identical(e$tol_s, 1e-10)
  # Concurrent control, analysis at an event
  e4 <- oc_exact_tte(ref_design_exact_tte("R4"),
                     data.frame(median_t = 6, median_c = 8))$exact
  expect_identical(c(e4$n_c, e4$control), c(4L, 0L))
  expect_equal(c(e4$a_c0, e4$b_c0, e4$lam_c), c(0.1, 1, log(2) / 8))
  expect_identical(e4$cut_time, Inf)
  expect_identical(e4$cut_events, 5L)
  # Fixed control: the milestone survival probability or the hazard
  e1 <- oc_exact_tte(ref_design_exact_tte("R1"),
                     data.frame(median_t = 6))$exact
  expect_identical(c(e1$control, e1$effect), c(2L, 0L))
  expect_false(e1$less)
  expect_equal(c(e1$t0, e1$fixed, e1$a_c0, e1$b_c0), c(3, 0.72, 0, 0))
  expect_equal(oc_exact_tte(ref_design_hr("H2"),
                            data.frame(median_t = 6))$exact$fixed,
               log(2) / 6)
  # Hypothetical control and external treatment data
  e5 <- oc_exact_tte(ref_design_tte("T5"), data.frame(median_t = 6))$exact
  expect_identical(e5$control, 1L)
  expect_equal(c(e5$a_c0, e5$b_c0), c(8.1, 61))
  e6 <- oc_exact_tte(ref_design_tte("T6"), data.frame(median_t = 6))$exact
  expect_equal(c(e6$a_t0, e6$b_t0, e6$a_c0, e6$b_c0), c(2.1, 16, 10.1, 51))
})

test_that("oc_exact_tte() needs the conduct and a computable design", {
  des <- ref_design_tte("T1")
  des$conduct <- NULL
  msg <- paste("The operating characteristics need the conduct of the",
               "study: give 'conduct' in design_tte().")
  expect_error(oc_exact_tte(des, data.frame(median_t = 6)), msg,
               fixed = TRUE)
  expect_error(qdm_oc(des, data.frame(median_t = 6)), msg, fixed = TRUE)
  # Milestone survival with a concurrent control group
  e7 <- oc_exact_tte(ref_design_exact_tte("R7"),
                     data.frame(median_t = 9, median_c = 6))$exact
  expect_identical(c(e7$n_t, e7$n_c, e7$control, e7$effect),
                   c(3L, 3L, 0L, 0L))
  expect_equal(c(e7$t0, e7$q_go, e7$q_nogo), c(3, 0.15, 0))
})

test_that("the probabilities with complete follow-up are Gamma probabilities", {
  # Design T1: the posterior of the treatment hazard is Gamma(30.1, 1 + E)
  # for the total observed time E ~ Gamma(30, lambda_t), and the milestone
  # survival exp(-3 lambda_t) exceeds 0.72 + 0.15 iff
  # lambda_t < -log(0.87) / 3 (Go), and is at most 0.72 iff
  # lambda_t >= -log(0.72) / 3 (NoGo)
  sc <- data.frame(median_t = c(6.3, 9, 12, 20))
  oc <- qdm_oc(ref_design_tte("T1"), sc)
  lam <- log(2) / sc$median_t
  go <- stats::pgamma(stats::qgamma(0.6, 30.1) / (-log(0.87) / 3) - 1, 30,
                      lam, lower.tail = FALSE)
  nogo <- stats::pgamma(stats::qgamma(0.2, 30.1) / (-log(0.72) / 3) - 1, 30,
                        lam)
  expect_abs_close(oc$Go, go, 1e-9)
  expect_abs_close(oc$NoGo, nogo, 1e-9)
  expect_abs_close(oc$Gray, 1 - go - nogo, 1e-9)
  expect_equal(oc$Miss, rep(0, 4))
  expect_identical(attr(oc, "method"),
                   paste("numerical integration over the numbers of events",
                         "and the total observed times; probabilities by",
                         "exact computation (fixed control)"))
  # Design H1 (concurrent control)
  oc_h <- qdm_oc(ref_design_hr("H1"),
                 data.frame(median_t = c(6, 10), median_c = 6))
  expect_abs_close(oc_h$Go, c(0.0516426965407, 0.631775996499), 1e-8)
  expect_abs_close(oc_h$NoGo, c(0.299591297106, 0.00667284840507), 1e-8)
})

test_that("the probabilities agree with the independent computation (time)", {
  skip_on_cran()
  for (name in c("R1", "R2", "R3", "R6")) {
    r <- ref_exact_tte[[name]]
    x <- oc_exact_tte(ref_design_exact_tte(name), r$scenarios)$exact
    m <- oc_exact_eval(x, r$gamma_go, r$gamma_nogo)
    for (p in c("go", "nogo", "both")) {
      expect_abs_close(m[[p]], r[[p]], r$tol)
    }
  }
})

test_that("the probabilities agree with the independent computation (event)", {
  skip_on_cran()
  for (name in c("R4", "R5")) {
    r <- ref_exact_tte[[name]]
    x <- oc_exact_tte(ref_design_exact_tte(name), r$scenarios)$exact
    m <- oc_exact_eval(x, r$gamma_go, r$gamma_nogo)
    for (p in c("go", "nogo", "both")) {
      expect_abs_close(m[[p]], r[[p]], r$tol)
    }
  }
})

test_that("the milestone survival with a concurrent control agrees (R7)", {
  # The bound of the Go criterion is a curve in the posterior rates of the
  # two groups; that of the NoGo criterion (threshold 0) is a line
  # (first scenario; the second is used by qdm_oc() below)
  r <- ref_exact_tte$R7
  x <- oc_exact_tte(ref_design_exact_tte("R7"), r$scenarios[1L, ])$exact
  m <- oc_exact_eval(x, r$gamma_go, r$gamma_nogo)
  for (p in c("go", "nogo", "both")) {
    expect_abs_close(m[[p]][1L, ], r[[p]][1L, ], r$tol)
  }
})

test_that("the milestone survival with a concurrent control agrees (R8)", {
  skip_on_cran()
  # Analysis during the enrollment: subjects not yet enrolled, piecewise
  # dropout
  r <- ref_exact_tte$R8
  x <- oc_exact_tte(ref_design_exact_tte("R8"), r$scenarios[1L, ])$exact
  m <- oc_exact_eval(x, r$gamma_go, r$gamma_nogo)
  for (p in c("go", "nogo", "both")) {
    expect_abs_close(m[[p]][1L, ], r[[p]][1L, ], r$tol)
  }
})

test_that("many pairs of thresholds give the same hazard ratio results", {
  # Hazard ratio with a concurrent control: 10 or more pairs of thresholds
  # are computed from tables of the total observed times (as for the
  # milestone survival); they agree with the reference of design R3 and
  # with pairs computed one at a time
  r <- ref_exact_tte$R3
  x <- oc_exact_tte(ref_design_exact_tte("R3"), r$scenarios[1L, ])$exact
  g_go <- c(r$gamma_go, seq(0.05, 0.95, length.out = 10))
  g_nogo <- c(r$gamma_nogo, seq(0.95, 0.05, length.out = 10))
  m <- oc_exact_eval(x, g_go, g_nogo)
  k <- seq_along(r$gamma_go)
  for (p in c("go", "nogo", "both")) {
    expect_abs_close(m[[p]][1L, k], r[[p]][1L, ], r$tol)
  }
  for (j in c(3L, 8L, 12L)) {
    m1 <- oc_exact_eval(x, g_go[j], g_nogo[j])
    for (p in c("go", "nogo", "both")) {
      expect_abs_close(m[[p]][1L, j], m1[[p]][1L, 1L], 1e-9)
    }
  }
})

test_that("qdm_oc() computes the milestone survival with a concurrent control", {
  # approach = "exact" must be requested; the decision probabilities follow
  # from the probabilities of the criteria of design R7
  r <- ref_exact_tte$R7
  des <- ref_design_exact_tte("R7", approach = "exact")
  expect_identical(design_approach(des), "exact")
  oc <- qdm_oc(des, r$scenarios[2L, ])
  go <- r$go[2L, 1L]
  nogo <- r$nogo[2L, 1L]
  expect_abs_close(oc$Go, go, r$tol)
  expect_abs_close(oc$NoGo, nogo, r$tol)
  expect_abs_close(oc$Gray, 1 - go - nogo, r$tol)
  expect_identical(oc$Miss, 0)
  expect_null(attr(oc, "se"))
})

test_that("qdm_oc() gives the decision probabilities from the criteria", {
  # Design R3 with gamma_go = 0.3 and gamma_nogo = 0.4: both criteria can
  # be met (Miss)
  r <- ref_exact_tte$R3
  des <- ref_design_exact_tte("R3", 0.3, 0.4)
  expect_warning(oc <- qdm_oc(des, r$scenarios), "are both met (Miss)",
                 fixed = TRUE)
  go <- r$go[, 2L]
  nogo <- r$nogo[, 2L]
  both <- r$both[, 2L]
  expect_abs_close(oc$Go, go - both, 1e-8)
  expect_abs_close(oc$NoGo, nogo - both, 1e-8)
  expect_abs_close(oc$Gray, 1 - go - nogo + both, 1e-8)
  expect_abs_close(oc$Miss, both, 1e-8)
  # The same design built by the pipe
  des2 <- ref_design_exact_tte("R3") |>
    qdm_criterion(crit_hr(0.3, 0.4)) |>
    qdm_build()
  expect_identical(des2, des)
})

test_that("the exact probabilities do not use nsim, seed or random numbers", {
  des <- ref_design_exact_tte("R1")
  sc <- data.frame(median_t = c(6, 12))
  a <- qdm_oc(des, sc, nsim = 10, seed = 1)
  expect_identical(qdm_oc(des, sc, seed = 2), a)
  set.seed(3)
  before <- .Random.seed
  b <- qdm_oc(des, sc)
  expect_identical(.Random.seed, before)
  expect_identical(b, a)
})

test_that("the exact and simulated probabilities agree (cut at a time)", {
  # The two approaches share only the posterior probabilities of the
  # regions; the conduct (enrollment after the analysis, piecewise dropout)
  # is interpreted in the same way. The milestone survival with an external
  # control is simulated in inst/validation/validate_exact_tte.R (each
  # simulated study needs numerical integration).
  nsim <- 20000L
  tol <- function(p) 4.5 * sqrt(p * (1 - p) / nsim) + 0.002
  cases <- list(
    list(des = function(a) ref_design_exact_tte("R2", approach = a),
         sc = data.frame(median_t = c(6, 12))),
    list(des = function(a) ref_design_hr("H3", approach = a),
         sc = data.frame(median_t = c(6, 12)))
  )
  for (k in seq_along(cases)) {
    cs <- cases[[k]]
    ex <- qdm_oc(cs$des(NULL), cs$sc)
    sim <- qdm_oc(cs$des("simulation"), cs$sc, nsim = nsim, seed = 5)
    for (d in c("Go", "NoGo", "Gray")) {
      expect_true(all(abs(ex[[d]] - sim[[d]]) <= tol(ex[[d]])),
                  info = paste(k, d))
    }
  }
})

test_that("the exact and simulated probabilities agree (cut at an event)", {
  skip_on_cran()
  nsim <- 10000L
  tol <- function(p) 4.5 * sqrt(p * (1 - p) / nsim) + 0.002
  for (name in c("R4", "R5")) {
    sc <- ref_exact_tte[[name]]$scenarios
    ex <- qdm_oc(ref_design_exact_tte(name), sc)
    sim <- qdm_oc(ref_design_exact_tte(name, approach = "simulation"), sc,
                  nsim = nsim, seed = 6)
    for (d in c("Go", "NoGo", "Gray")) {
      expect_true(all(abs(ex[[d]] - sim[[d]]) <= tol(ex[[d]])),
                  info = paste(name, d))
    }
  }
})
