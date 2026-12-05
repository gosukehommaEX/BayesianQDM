# Operating characteristics of a predictive criterion of a time-to-event
# design computed without simulation (approach = "exact" with
# method = "NI"). References: helper-designs-tte-ni.R (ref_exact_ni) and
# the simulation of the package with method = "NI".

ni_scen <- data.frame(median_t = c(6, 12))

test_that("oc_exact_tte() tabulates the predictive criterion", {
  x <- oc_exact_tte(ref_design_ni("XT3", "exact"), ni_scen)
  expect_identical(x$method,
                   paste("numerical integration over the numbers of events",
                         "and the total observed times; probabilities by",
                         "numerical integration over the hazards and the",
                         "future studies"))
  p <- x$exact$pred
  expect_true(p$increasing)
  expect_false(is.unsorted(p$w, strictly = TRUE))
  expect_true(all(p$h >= 0 & p$h <= 1))
  # The grid goes down to the floor of the future study
  expect_equal(p$w[1L], log(1e-10 / (10 * 1000)))
  # The hazard ratio decreases in the posterior rate
  xh <- oc_exact_tte(ref_design_ni("XP1", "exact"), ni_scen)
  expect_false(xh$exact$pred$increasing)
})

test_that("the bounds of the predictive criterion meet the thresholds", {
  x <- oc_exact_tte(ref_design_ni("XT3", "exact"), ni_scen)$exact
  b <- pred_tte_bounds(x, c(0.8, 0.6), c(0.3, 0.6))
  expect_identical(dim(b$v_go), c(31L, 2L))
  expect_true(b$upper_go)
  expect_false(b$upper_nogo)
  # g at the finite bounds equals the thresholds
  fin <- which(is.finite(b$v_go[, 1]) & b$v_go[, 1] > 0)
  expect_gt(length(fin), 10L)
  g <- cpp_pred_ni_grid(x$pred$w, x$pred$h, x$a_t0 + fin - 1,
                        b$v_go[fin, 1])
  expect_abs_close(g, 0.8, 1e-9)
  fin_n <- which(is.finite(b$v_nogo[, 2]) & b$v_nogo[, 2] > 0)
  g_n <- cpp_pred_ni_grid(x$pred$w, x$pred$h, x$a_t0 + fin_n - 1,
                          b$v_nogo[fin_n, 2])
  expect_abs_close(g_n, 0.4, 1e-9)
  # More events need larger total observed times
  expect_false(is.unsorted(b$v_go[fin, 1]))
  # Direction "less" and the hazard ratio: the half-lines are exchanged
  xh <- oc_exact_tte(ref_design_ni("XP1", "exact"), ni_scen)$exact
  bh <- pred_tte_bounds(xh, 0.8, 0.3)
  expect_true(bh$upper_go)
  expect_false(bh$upper_nogo)
})

test_that("the exact operating characteristics match the closed forms", {
  for (name in c("XT3", "XP1")) {
    r <- ref_exact_ni[[name]]
    x <- oc_exact_tte(ref_design_ni(name, "exact"), ni_scen)$exact
    m <- oc_exact_eval(x, c(0.8, 0.6), c(0.3, 0.6))
    expect_abs_close(m$go, r$go, 1e-8)
    expect_abs_close(m$nogo, r$nogo, 1e-8)
    # gamma_go + gamma_nogo > 1: the criteria are never both met
    expect_lt(max(abs(m$both)), 1e-12)
  }
})

test_that("the exact operating characteristics match (hypothetical control)", {
  r <- ref_exact_ni$XH
  x <- oc_exact_tte(ref_design_ni("XH", "exact"), ni_scen)$exact
  m <- oc_exact_eval(x, c(0.8, 0.6), c(0.3, 0.6))
  expect_abs_close(m$go, r$go, 2e-7)
  expect_abs_close(m$nogo, r$nogo, 2e-7)
})

test_that("the exact operating characteristics match (enrollment, dropout)", {
  r <- ref_exact_ni$X4
  x <- oc_exact_tte(ref_design_ni("X4", "exact"), ni_scen)$exact
  m <- oc_exact_eval(x, c(0.8, 0.6), c(0.3, 0.6))
  expect_abs_close(m$go, r$go, 1e-6)
  expect_abs_close(m$nogo, r$nogo, 1e-6)
})

test_that("qdm_oc() computes the predictive criterion without simulation", {
  oc <- qdm_oc(ref_design_ni("XT3", "exact"), ni_scen)
  r <- ref_exact_ni$XT3
  expect_abs_close(oc$Go, r$go[, 1], 1e-8)
  expect_abs_close(oc$NoGo, r$nogo[, 1], 1e-8)
  expect_abs_close(oc$Gray, 1 - r$go[, 1] - r$nogo[, 1], 1e-8)
  expect_equal(oc$Miss, c(0, 0))
})

test_that("the exact and simulated predictive criteria agree", {
  # The simulation with method = "NI" computes the predictive probabilities
  # of the simulated studies without simulating future studies
  nsim <- 2000L
  sim <- qdm_oc(ref_design_ni("X4"), ni_scen, nsim = nsim, seed = 3)
  ex <- qdm_oc(ref_design_ni("X4", "exact"), ni_scen)
  tol <- function(p) 4.5 * sqrt(p * (1 - p) / nsim) + 0.002
  for (d in c("Go", "NoGo", "Gray")) {
    expect_true(all(abs(ex[[d]] - sim[[d]]) <= tol(ex[[d]])), info = d)
  }
})

test_that("qdm_calibrate() uses the exact predictive criterion", {
  des <- ref_design_ni("XT3", "exact")
  grid <- c(0.6, 0.8)
  # Under median 6, P(Go criterion met) is 0.920 and 0.591 for the
  # thresholds 0.6 and 0.8; under median 12, P(NoGo criterion met) is 6.9e-8
  # for the threshold 0.6 (ref_exact_ni$XT3)
  cal <- qdm_calibrate(des, data.frame(median_t = 6),
                       data.frame(median_t = 12), target_go = 0.7,
                       target_nogo = 0.01, grid = grid)
  expect_identical(c(cal$gamma_go, cal$gamma_nogo), c(0.8, 0.6))
  x <- oc_exact_tte(des, ni_scen)$exact
  m <- oc_exact_eval(x, grid, grid)
  expect_abs_close(cal$curve$prob_go, m$go[1, ], 1e-12)
  expect_abs_close(cal$curve$prob_nogo, m$nogo[2, ], 1e-12)
  expect_abs_close(cal$curve$prob_go, rev(ref_exact_ni$XT3$go[1, ]), 1e-8)
})
