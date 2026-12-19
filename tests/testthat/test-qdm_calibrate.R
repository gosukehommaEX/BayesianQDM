# The references ref_cal and the arguments cal_args are defined in
# helper-calibration.R.
test_that("qdm_calibrate() matches the exact references", {
  for (name in names(ref_cal)) {
    ref <- ref_cal[[name]]
    expect_silent(cal <- run_cal(name))
    expect_s3_class(cal, "qdm_calibration", exact = TRUE)
    expect_equal(cal$gamma_go, ref$gamma_go, info = name)
    expect_equal(cal$gamma_nogo, ref$gamma_nogo, info = name)
    expect_equal(cal$prob_go, ref$prob_go, tolerance = 1e-10, info = name)
    expect_equal(cal$prob_nogo, ref$prob_nogo, tolerance = 1e-10,
                 info = name)
    expect_identical(cal$curve$gamma, (1:99) / 100, info = name)
    expect_equal(cal$curve$prob_go, ref$curve_go, tolerance = 1e-10,
                 info = name)
    expect_equal(cal$curve$prob_nogo, ref$curve_nogo, tolerance = 1e-10,
                 info = name)
    got <- cal$oc[, c("Go", "NoGo", "Gray", "Miss")]
    expect_equal(got, ref$oc, tolerance = 1e-9, info = name)
    expect_identical(cal$oc$scenario, c("scenario_go", "scenario_nogo"))
  }
})

test_that("qdm_calibrate() chooses the smallest threshold that meets the target", {
  cal <- run_cal("D1")
  k <- match(cal$gamma_go, cal$curve$gamma)
  expect_lte(cal$curve$prob_go[k], 0.05)
  expect_gt(cal$curve$prob_go[k - 1L], 0.05)
  k <- match(cal$gamma_nogo, cal$curve$gamma)
  expect_lte(cal$curve$prob_nogo[k], 0.2)
  expect_gt(cal$curve$prob_nogo[k - 1L], 0.2)
  # The probabilities of meeting the criteria do not increase with gamma
  expect_true(all(diff(cal$curve$prob_go) <= 1e-12))
  expect_true(all(diff(cal$curve$prob_nogo) <= 1e-12))
})

test_that("qdm_calibrate() returns the design with the chosen thresholds", {
  cal <- run_cal("D1")
  des <- ref_design("D1")
  expect_identical(cal$design$criterion$gamma_go, cal$gamma_go)
  expect_identical(cal$design$criterion$gamma_nogo, cal$gamma_nogo)
  cal$design$criterion$gamma_go <- des$criterion$gamma_go
  cal$design$criterion$gamma_nogo <- des$criterion$gamma_nogo
  expect_identical(cal$design, des)
  # Its operating characteristics are those reported in 'oc'
  cal <- run_cal("D5")
  oc <- qdm_oc(cal$design, rbind(cal_args$D5$scenario_go,
                                 cal_args$D5$scenario_nogo))
  expect_equal(oc$Go, cal$oc$Go, tolerance = 1e-12)
  expect_equal(oc$NoGo, cal$oc$NoGo, tolerance = 1e-12)
  expect_identical(cal$scenario_go, cal_args$D5$scenario_go)
  expect_identical(cal$target_nogo, 0.2)
  expect_identical(cal$method, "exact enumeration of the outcomes")
})

test_that("qdm_calibrate() uses thresholds written with two decimals", {
  # The default grid gives 0.7 itself, not 0.7000000000000001
  cal <- run_cal("D1")
  expect_identical(cal$curve$gamma[c(41L, 70L)], c(0.41, 0.7))
  expect_identical(c(cal$gamma_go, cal$gamma_nogo), c(0.7, 0.41))
})

test_that("qdm_calibrate() accepts a custom grid", {
  cal <- run_cal("D1", grid = c(0.9, 0.5, 0.7, 0.5, 0.3))
  expect_equal(cal$curve$gamma, c(0.3, 0.5, 0.7, 0.9))
  expect_identical(cal$gamma_go, 0.7)
  expect_equal(cal$curve$prob_go,
               ref_cal$D1$curve_go[c(30, 50, 70, 90)], tolerance = 1e-10)
})

test_that("qdm_calibrate() warns when no threshold meets a target", {
  a <- cal_args$D1
  expect_warning(
    cal <- qdm_calibrate(ref_design("D1"), a$scenario_go, a$scenario_nogo,
                         target_go = 1e-6, target_nogo = 0.2),
    "No value in 'grid' gives a probability of meeting the Go criterion"
  )
  expect_true(is.na(cal$gamma_go))
  expect_true(is.na(cal$prob_go))
  expect_null(cal$design)
  expect_null(cal$oc)
  expect_equal(cal$gamma_nogo, ref_cal$D1$gamma_nogo)
  expect_warning(
    cal <- qdm_calibrate(ref_design("D1"), a$scenario_go, a$scenario_nogo,
                         target_go = 0.5, target_nogo = 1e-6,
                         grid = c(0.1, 0.2)),
    "No value in 'grid' gives a probability of meeting the NoGo criterion"
  )
  expect_true(is.na(cal$gamma_nogo))
  expect_equal(cal$gamma_go, 0.2)
})

test_that("qdm_calibrate() warns when Miss decisions are possible", {
  # Loose targets give small thresholds with gamma_go + gamma_nogo <= 1
  a <- cal_args$D5
  expect_warning(
    cal <- qdm_calibrate(ref_design("D5"), a$scenario_go, a$scenario_nogo,
                         target_go = 0.9, target_nogo = 0.9),
    "both met \\(Miss\\)"
  )
  expect_lte(cal$gamma_go + cal$gamma_nogo, 1)
  expect_true(any(cal$oc$Miss > 0))
})

test_that("qdm_calibrate() validates its arguments", {
  des <- ref_design("D1")
  a <- cal_args$D1
  expect_error(qdm_calibrate(des, rbind(a$scenario_go, a$scenario_go),
                             a$scenario_nogo, 0.05, 0.2),
               "'scenario_go' must have exactly one row.")
  expect_error(qdm_calibrate(des, a$scenario_go, data.frame(pi_t = 0.7),
                             0.05, 0.2),
               "'scenario_nogo' must have the column\\(s\\) pi_t, pi_c.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0, 0.2),
               "'target_go' must be greater than 0 and less than 1.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0.05, 1),
               "'target_nogo' must be greater than 0 and less than 1.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0.05, 0.2,
                             grid = c(0, 0.5)),
               "'grid' must be greater than 0 and less than 1.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0.05, 0.2,
                             nsim = -1),
               "'nsim' must be at least 1 and at most 2147483647.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0.05, 0.2,
                             seed = "a"),
               "'seed' must be numeric.")
  expect_error(qdm_calibrate(des, a$scenario_go, a$scenario_nogo, 0.05, 0.2,
                             seed = 2^31),
               "'seed' must be at least -2147483647 and at most 2147483647.")
  expect_error(qdm_calibrate(NULL, a$scenario_go, a$scenario_nogo, 0.05,
                             0.2),
               "'design' must be created by")
})

test_that("qdm_calibrate() with a seed leaves the random number stream unchanged", {
  set.seed(8)
  before <- .Random.seed
  cal <- run_cal("D3", seed = 1)
  expect_identical(.Random.seed, before)
  expect_equal(cal$gamma_go, ref_cal$D3$gamma_go)
})

test_that("qdm_calibrate() matches the exact curves of a continuous design", {
  # Python_reference/ref_continuous_qdm.py, design C3 with method "MM":
  # probabilities that the Go criterion is met under mu_t = 10 and that the
  # NoGo criterion is met under mu_t = 20 (sd_t = 20), gamma = 0.1, ..., 0.9
  ex_go <- c(0.644148402974, 0.370239194278, 0.195251555187,
             0.0945586633576, 0.0416322583318, 0.0162867375315,
             0.00540389479526, 0.00136970089245, 0.000193194739424)
  ex_nogo <- c(0.33847199557, 0.123049979982, 0.0436537914186,
               0.0147880630576, 0.00468738422972, 0.00134979585112,
               0.000335015391109, 6.40013474872e-05, 6.72233598684e-06)
  nsim <- 20000
  grid <- seq(0.1, 0.9, by = 0.1)
  sc_go <- data.frame(mu_t = 10, sd_t = 20)
  sc_nogo <- data.frame(mu_t = 20, sd_t = 20)
  cal <- qdm_calibrate(ref_design_cont("C3", "MM", approach = "simulation"),
                       sc_go, sc_nogo,
                       target_go = 0.1, target_nogo = 0.05, grid = grid,
                       nsim = nsim, seed = 5)
  tol <- function(p) 4.5 * sqrt(p * (1 - p) / nsim) + 0.002
  expect_true(all(abs(cal$curve$prob_go - ex_go) <= tol(ex_go)))
  expect_true(all(abs(cal$curve$prob_nogo - ex_nogo) <= tol(ex_nogo)))
  # The chosen thresholds are the smallest grid values whose simulated
  # probabilities meet the targets
  expect_equal(cal$gamma_go,
               grid[which(cal$curve$prob_go <= 0.1 + 1e-12)[1]])
  expect_equal(cal$gamma_nogo,
               grid[which(cal$curve$prob_nogo <= 0.05 + 1e-12)[1]])
  # The decision probabilities are those of qdm_oc() with the same seed
  oc <- qdm_oc(cal$design, rbind(sc_go, sc_nogo), nsim = nsim, seed = 5)
  expect_equal(cal$oc$Go, oc$Go)
  expect_equal(cal$oc$NoGo, oc$NoGo)
  expect_identical(cal$method, attr(oc, "method"))
})

test_that("qdm_calibrate() computes continuous curves without simulation", {
  skip_on_cran()
  # Python_reference/ref_continuous_qdm.py, section 4 (design C3)
  ex <- list(
    NI = list(go = c(0.644464772946, 0.370838263257, 0.195620949107,
                     0.0946807765527, 0.0416322583318, 0.0162591850697,
                     0.00538575426702, 0.00136387529317,
                     0.000192719186264),
              nogo = c(0.338804175061, 0.123389658959, 0.0437818551194,
                       0.0148156438479, 0.00468738422972,
                       0.00134684128958, 0.000333627271368,
                       6.36802921075e-05, 6.70372861073e-06)),
    MM = list(go = c(0.644148402974, 0.370239194278, 0.195251555187,
                     0.0945586633576, 0.0416322583318, 0.0162867375315,
                     0.00540389479526, 0.00136970089245,
                     0.000193194739424),
              nogo = c(0.33847199557, 0.123049979982, 0.0436537914186,
                       0.0147880630576, 0.00468738422972,
                       0.00134979585112, 0.000335015391109,
                       6.40013474872e-05, 6.72233598684e-06))
  )
  grid <- seq(0.1, 0.9, by = 0.1)
  sc_go <- data.frame(mu_t = 10, sd_t = 20)
  sc_nogo <- data.frame(mu_t = 20, sd_t = 20)
  # The chosen thresholds (0.4 and 0.3) add up to less than 1, so that both
  # criteria are met with a small positive probability (Miss, about 1.6e-7),
  # which is reported with a warning
  for (m in c("NI", "MM")) {
    expect_warning(
      cal <- qdm_calibrate(ref_design_cont("C3", m), sc_go, sc_nogo,
                           target_go = 0.1, target_nogo = 0.05,
                           grid = grid),
      "Miss"
    )
    expect_abs_close(cal$curve$prob_go, ex[[m]]$go, 1e-8)
    expect_abs_close(cal$curve$prob_nogo, ex[[m]]$nogo, 1e-8)
    expect_equal(cal$gamma_go, grid[4])
    expect_equal(cal$gamma_nogo, grid[3])
    expect_true(all(cal$oc$Miss > 0))
    expect_warning(oc <- qdm_oc(cal$design, rbind(sc_go, sc_nogo)), "Miss")
    expect_equal(cal$oc$Go, oc$Go, tolerance = 1e-12)
    expect_equal(cal$oc$NoGo, oc$NoGo, tolerance = 1e-12)
    expect_identical(cal$method, attr(oc, "method"))
  }
})

test_that("qdm_calibrate() matches the exact curves for two binary endpoints", {
  # Python_reference/ref_binary2_qdm.py, design B1 (predictive, exact):
  # P(Go criterion met | scenario 1) and P(NoGo criterion met | scenario 2)
  ex_go <- c(0.593520788365099, 0.389565893365665, 0.240549158867837,
             0.159374861945474, 0.0931251408088504, 0.0268240062260297,
             0.0174331839434175, 0.00107659720288955, 0)
  ex_nogo <- c(0.6868067, 0.4085798, 0.2488433, 0.1210625, 0.0716579,
               0.0376649, 0.0119313, 0.0045342, 6.48e-05)
  grid <- seq(0.1, 0.9, by = 0.1)
  cal <- qdm_calibrate(ref_design_bin2("B1"), scen_bin2[1, ], scen_bin2[2, ],
                       target_go = 0.1, target_nogo = 0.05, grid = grid)
  expect_equal(cal$curve$prob_go, ex_go, tolerance = 1e-9)
  expect_equal(cal$curve$prob_nogo, ex_nogo, tolerance = 1e-9)
  expect_equal(cal$gamma_go, 0.5)
  expect_equal(cal$gamma_nogo, 0.6)
  expect_equal(cal$design$criterion$gamma_go, 0.5)
  expect_identical(cal$oc$Miss, c(0, 0))
})

test_that("qdm_calibrate() uses one threshold for both endpoints with a marginal rule", {
  des <- ref_design_bin2("B2")
  grid <- seq(0.2, 0.8, by = 0.1)
  cal <- qdm_calibrate(des, scen_bin2[1, ], scen_bin2[3, ], target_go = 0.1,
                       target_nogo = 0.1, grid = grid)
  expect_identical(length(cal$design$criterion$gamma_go), 2L)
  expect_equal(cal$design$criterion$gamma_go, rep(cal$gamma_go, 2))
  expect_equal(cal$design$criterion$gamma_nogo, rep(cal$gamma_nogo, 2))
  # The curve agrees with qdm_oc() for a design with the thresholds (g, g)
  g <- 0.4
  des_g <- des
  des_g$criterion$gamma_go <- c(g, g)
  oc <- suppressWarnings(qdm_oc(des_g, scen_bin2[1, ]))
  expect_equal(oc$Go + oc$Miss, cal$curve$prob_go[abs(grid - g) < 1e-9],
               tolerance = 1e-12)
  expect_true(all(diff(cal$curve$prob_go) <= 1e-12))
})

test_that("qdm_calibrate() requires feasible scenarios for two binary endpoints", {
  bad <- data.frame(pi_t1 = 0.35, pi_t2 = 0.15, rho_t = 0.6, pi_c1 = 0.2,
                    pi_c2 = 0.15, rho_c = 0.6)
  expect_error(qdm_calibrate(ref_design_bin2("B1"), bad, scen_bin2[2, ],
                             0.1, 0.1),
               "'scenario_go\\$rho_t' is outside the feasible range")
})

test_that("qdm_calibrate() matches the reference curves of design K1", {
  skip_on_cran()
  # Python_reference/ref_continuous2_qdm.py, section D2 (simulation of 1e5
  # studies per scenario)
  grid <- seq(0.05, 0.95, by = 0.05)
  ref_go <- c(0.56469, 0.38736, 0.27739, 0.20361, 0.15047, 0.11072, 0.08202,
              0.05972, 0.04304, 0.03054, 0.02119, 0.01411, 0.0089, 0.00552,
              0.00307, 0.00146, 0.00058, 0.00019, 0)
  ref_nogo <- c(0.7759, 0.63428, 0.52364, 0.43519, 0.36244, 0.30263, 0.25039,
                0.20524, 0.16722, 0.1336, 0.10499, 0.08139, 0.06218, 0.0451,
                0.031, 0.01991, 0.0115, 0.00557, 0.00147)
  sc <- scen_cont2("K1")
  # gamma_go + gamma_nogo < 1, so Miss decisions are possible
  cal <- withCallingHandlers(
    qdm_calibrate(ref_design_cont2("K1"), sc[1, ], sc[3, ], target_go = 0.05,
                  target_nogo = 0.2, grid = grid, nsim = 2000L, seed = 7),
    warning = function(w) {
      if (grepl("Miss", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  tol <- function(ref) 4.5 * sqrt(ref * (1 - ref) * (1 / 2000 + 1 / 1e5)) +
    0.002
  expect_true(all(abs(cal$curve$prob_go - ref_go) <= tol(ref_go)))
  expect_true(all(abs(cal$curve$prob_nogo - ref_nogo) <= tol(ref_nogo)))
  # The chosen thresholds meet the targets on the grid
  expect_lte(cal$prob_go, 0.05 + 1e-12)
  expect_lte(cal$prob_nogo, 0.2 + 1e-12)
  expect_s3_class(cal$design, "qdm_design_continuous2")
})

test_that("qdm_calibrate() handles a fixed control", {
  # Probability that the Go criterion of design D8 is met under pi_t = 0.2
  # and that the NoGo criterion is met under pi_t = 0.6, from the Beta
  # posterior probabilities and binomial weights of all outcomes; at
  # gamma = 0.8 they are the exact references of
  # Python_reference/ref_fixed_tte_qdm.py
  grid <- seq(0.05, 0.95, by = 0.05)
  cal <- qdm_calibrate(ref_design("D8"), data.frame(pi_t = 0.2),
                       data.frame(pi_t = 0.6), target_go = 0.05,
                       target_nogo = 0.01, grid = grid)
  y <- 0:20
  p_go <- stats::pbeta(0.4, 1 + y, 21 - y, lower.tail = FALSE)
  p_nogo <- stats::pbeta(0.25, 1 + y, 21 - y)
  curve_go <- vapply(grid, function(g) {
    sum(stats::dbinom(y, 20, 0.2)[meets_threshold(p_go, g)])
  }, numeric(1))
  curve_nogo <- vapply(grid, function(g) {
    sum(stats::dbinom(y, 20, 0.6)[meets_threshold(p_nogo, g)])
  }, numeric(1))
  expect_equal(cal$curve$prob_go, curve_go, tolerance = 1e-12)
  expect_equal(cal$curve$prob_nogo, curve_nogo, tolerance = 1e-12)
  k <- which(abs(grid - 0.8) < 1e-12)
  expect_equal(cal$curve$prob_go[k], 0.00259482740067, tolerance = 1e-9)
  expect_equal(cal$curve$prob_nogo[k], 4.7344970692e-05, tolerance = 1e-9)
  expect_equal(cal$gamma_go, grid[which(curve_go <= 0.05 + 1e-12)[1]])
  expect_equal(cal$gamma_nogo, grid[which(curve_nogo <= 0.01 + 1e-12)[1]])
  expect_identical(cal$design$fixed_c, 0.2)
})

test_that("qdm_calibrate() simulates time-to-event designs", {
  # Reference: Python_reference/ref_fixed_tte_qdm.py, design T1 (Go
  # criterion with gamma = 0.6 under a median of 12, NoGo criterion with
  # gamma = 0.8 under a median of 9)
  nsim <- 20000L
  sc_go <- data.frame(median_t = 12)
  sc_nogo <- data.frame(median_t = 9)
  cal <- qdm_calibrate(ref_design_tte("T1", approach = "simulation"), sc_go,
                       sc_nogo, target_go = 0.1, target_nogo = 0.01,
                       grid = c(0.6, 0.8), nsim = nsim, seed = 9)
  tol <- function(p) 4.5 * sqrt(p * (1 - p) / nsim) + 0.002
  expect_lte(abs(cal$curve$prob_go[1L] - 0.0642164668685),
             tol(0.0642164668685))
  expect_lte(abs(cal$curve$prob_nogo[2L] - 0.00511165154121),
             tol(0.00511165154121))
  oc <- qdm_oc(cal$design, rbind(sc_go, sc_nogo), nsim = nsim, seed = 9)
  expect_equal(cal$oc$Go, oc$Go)
  expect_equal(cal$oc$NoGo, oc$NoGo)
  expect_identical(cal$method, attr(oc, "method"))
})

test_that("qdm_calibrate() computes time-to-event designs without simulation", {
  # References: Python_reference/ref_fixed_tte_qdm.py (design T1) and
  # ref_hazard_ratio.py (design H1), with complete follow-up
  cal <- qdm_calibrate(ref_design_tte("T1"), data.frame(median_t = 12),
                       data.frame(median_t = 9), target_go = 0.1,
                       target_nogo = 0.01, grid = c(0.6, 0.8))
  expect_abs_close(cal$curve$prob_go[1L], 0.0642164668685, 1e-8)
  expect_abs_close(cal$curve$prob_nogo[2L], 0.00511165154121, 1e-8)
  expect_identical(cal$method,
                   paste("numerical integration over the numbers of events",
                         "and the total observed times; probabilities by",
                         "exact computation (fixed control)"))
  # Concurrent control: only the Go criterion under scenario_go and the
  # NoGo criterion under scenario_nogo are computed
  sg <- data.frame(median_t = 6, median_c = 6)
  sn <- data.frame(median_t = 10, median_c = 6)
  grid <- c(0.5, 0.6, 0.7, 0.8)
  des <- ref_design_hr("H1")
  cal_h <- qdm_calibrate(des, sg, sn, target_go = 0.05, target_nogo = 0.01,
                         grid = grid)
  m <- oc_exact_eval(oc_exact_tte(des, rbind(sg, sn))$exact, grid, grid)
  expect_equal(cal_h$curve$prob_go, m$go[1L, ], tolerance = 1e-12)
  expect_equal(cal_h$curve$prob_nogo, m$nogo[2L, ], tolerance = 1e-12)
  expect_abs_close(cal_h$curve$prob_go[2L], 0.0516426965407, 1e-8)
  expect_abs_close(cal_h$curve$prob_nogo[3L], 0.00667284840507, 1e-8)
  oc <- qdm_oc(cal_h$design, rbind(sg, sn))
  expect_equal(cal_h$oc$Go, oc$Go, tolerance = 1e-12)
  expect_equal(cal_h$oc$NoGo, oc$NoGo, tolerance = 1e-12)
})

test_that("qdm_calibrate() accepts a design specification", {
  a <- cal_args$D1
  expect_identical(
    spec_d1() |>
      qdm_calibrate(a$scenario_go, a$scenario_nogo, a$target_go,
                    a$target_nogo, seed = 1L),
    qdm_calibrate(ref_design("D1"), a$scenario_go, a$scenario_nogo,
                  a$target_go, a$target_nogo, seed = 1L)
  )
})

test_that("qdm_calibrate() gives the standard errors of a simulated curve", {
  des <- ref_design_cont("C1", "MM", approach = "simulation")
  cal <- suppressWarnings(qdm_calibrate(
    des, scen_cont_c[1L, ], scen_cont_c[3L, ], target_go = 0.3,
    target_nogo = 0.3, grid = c(0.3, 0.5, 0.7, 0.9), nsim = 400L, seed = 3
  ))
  se <- attr(cal, "se")
  expect_identical(colnames(se), c("prob_go", "prob_nogo"))
  pg <- cal$curve$prob_go
  pn <- cal$curve$prob_nogo
  expect_equal(unname(se[, "prob_go"]), sqrt(pg * (1 - pg) / 400))
  expect_equal(unname(se[, "prob_nogo"]), sqrt(pn * (1 - pn) / 400))
  expect_identical(attr(cal, "nsim"), 400L)
  expect_identical(format(cal)[2L], sprintf(
    "Monte Carlo standard error: at most %s (nsim = 400)",
    formatC(max(se), format = "f", digits = 4L)
  ))
  ex <- suppressWarnings(qdm_calibrate(
    ref_design_cont("C1", "MM"), scen_cont_c[1L, ], scen_cont_c[3L, ],
    target_go = 0.3, target_nogo = 0.3, grid = c(0.3, 0.5, 0.7, 0.9)
  ))
  expect_null(attr(ex, "se"))
  expect_false(ex$refine)
})

test_that("qdm_calibrate(refine = TRUE) finds the thresholds by bisection", {
  # Design T1 (fixed control, complete follow-up): the posterior of the
  # treatment hazard is Gamma(30.1, 1 + E) with E ~ Gamma(30, lambda), so
  # the thresholds whose probabilities equal the targets are in closed form
  des <- ref_design_tte("T1")
  sg <- data.frame(median_t = 12)
  sn <- data.frame(median_t = 15)
  cal <- qdm_calibrate(des, sg, sn, target_go = 0.1, target_nogo = 0.05,
                       refine = TRUE)
  c_go <- -log(0.87) / 3
  c_ng <- -log(0.72) / 3
  e_go <- stats::qgamma(0.1, 30, log(2) / 12, lower.tail = FALSE)
  e_ng <- stats::qgamma(0.05, 30, log(2) / 15)
  g_go <- stats::pgamma(c_go * (1 + e_go), 30.1)
  g_ng <- stats::pgamma(c_ng * (1 + e_ng), 30.1, lower.tail = FALSE)
  expect_abs_close(cal$gamma_go, g_go, 2e-8)
  expect_abs_close(cal$gamma_nogo, g_ng, 2e-8)
  expect_lte(cal$prob_go, 0.1 + 1e-12)
  expect_lte(cal$prob_nogo, 0.05 + 1e-12)
  expect_abs_close(c(cal$prob_go, cal$prob_nogo), c(0.1, 0.05), 1e-6)
  expect_true(cal$refine)
  expect_identical(cal$design$criterion$gamma_go, cal$gamma_go)
  expect_identical(cal$design$criterion$gamma_nogo, cal$gamma_nogo)
  # The curve and the grid values are those without refine
  cal0 <- qdm_calibrate(des, sg, sn, target_go = 0.1, target_nogo = 0.05)
  expect_identical(cal$curve, cal0$curve)
  expect_lte(cal$gamma_go, cal0$gamma_go)
  expect_gt(cal$gamma_go, cal0$gamma_go - 0.01)
  expect_match(format(cal)[1L], "thresholds refined by bisection to 1e-8",
               fixed = TRUE)
})

test_that("qdm_calibrate(refine = TRUE) gives the smallest threshold", {
  # Continuous endpoint computed without simulation: the probability is at
  # most the target at the refined threshold and above it 1e-7 below. The
  # thresholds sum to less than 1, so that Miss decisions are possible.
  des <- ref_design_cont("C1", "MM")
  sg <- scen_cont_c[2L, ]
  sn <- scen_cont_c[3L, ]
  expect_warning(cal <- qdm_calibrate(des, sg, sn, target_go = 0.2,
                                      target_nogo = 0.2, refine = TRUE),
                 "are both met (Miss)", fixed = TRUE)
  x <- oc_exact_continuous(des, rbind(sg, sn))$exact
  below <- oc_exact_eval(x, cal$gamma_go - 1e-7, cal$gamma_nogo - 1e-7)
  expect_gt(below$go[1L, 1L], 0.2)
  expect_gt(below$nogo[2L, 1L], 0.2)
  at <- oc_exact_eval(x, cal$gamma_go, cal$gamma_nogo)
  expect_equal(c(at$go[1L, 1L], at$nogo[2L, 1L]),
               c(cal$prob_go, cal$prob_nogo))
  expect_lte(max(cal$prob_go, cal$prob_nogo), 0.2 + 1e-12)
})

test_that("qdm_calibrate(refine = TRUE) needs probabilities without simulation", {
  msg <- paste("refine = TRUE needs probabilities computed without",
               "simulation for one continuous endpoint or a time-to-event",
               "endpoint (approach = \"exact\"); the probabilities of",
               "other designs change in steps with the thresholds or",
               "depend on random numbers.")
  a <- cal_args$D1
  expect_error(qdm_calibrate(ref_design("D1"), a$scenario_go,
                             a$scenario_nogo, 0.05, 0.2, refine = TRUE),
               msg, fixed = TRUE)
  expect_error(qdm_calibrate(ref_design_cont("C1", "MM",
                                             approach = "simulation"),
                             scen_cont_c[1L, ], scen_cont_c[3L, ], 0.1, 0.1,
                             refine = TRUE),
               msg, fixed = TRUE)
  expect_error(qdm_calibrate(ref_design("D1"), a$scenario_go,
                             a$scenario_nogo, 0.05, 0.2, refine = NA),
               "'refine' must be TRUE or FALSE", fixed = TRUE)
})

test_that("qdm_calibrate() works with the control variate", {
  skip_on_cran()
  des <- cv_design_cont2("K1")
  sc <- scen_cont2("K1")
  cal <- suppressWarnings(
    qdm_calibrate(des, sc[1, ], sc[3, ], target_go = 0.1,
                  target_nogo = 0.2, grid = seq(0.05, 0.95, by = 0.05),
                  nsim = 1000L, seed = 3)
  )
  expect_match(cal$method, "with a control variate")
  # The probabilities of the chosen thresholds agree with the decisions
  expect_equal(cal$oc$Go[1] + cal$oc$Miss[1], cal$prob_go, tolerance = 1e-10)
  expect_equal(cal$oc$NoGo[2] + cal$oc$Miss[2], cal$prob_nogo,
               tolerance = 1e-10)
  # and with qdm_oc() of the chosen design (same studies)
  oc <- suppressWarnings(qdm_oc(cal$design, rbind(sc[1, ], sc[3, ]),
                                nsim = 1000L, seed = 3))
  expect_equal(oc$Go, cal$oc$Go, tolerance = 1e-12)
  expect_equal(attr(oc, "se"), attr(cal$oc, "se"), tolerance = 1e-12)
  se <- attr(cal, "se")
  expect_identical(dim(se), c(19L, 2L))
  expect_identical(colnames(se), c("prob_go", "prob_nogo"))
  p <- cal$curve$prob_go
  inner <- p > 0.05 & p < 0.95
  expect_true(all(se[inner, "prob_go"] < sqrt(p * (1 - p) / 1000)[inner]))
})

test_that("qdm_calibrate() keeps criteria stated by intervals", {
  a <- cal_args$D1
  cal <- qdm_calibrate(with_interval(ref_design("D1")), a$scenario_go,
                       a$scenario_nogo, a$target_go, a$target_nogo)
  ref <- run_cal("D1")
  # The same thresholds, which are the levels of one-sided intervals
  expect_identical(c(cal$gamma_go, cal$gamma_nogo),
                   c(ref$gamma_go, ref$gamma_nogo))
  expect_identical(cal$curve, ref$curve)
  expect_identical(cal$design$criterion$interval, "one-sided")
  # Two-sided intervals need thresholds above 0.5
  two <- with_interval(ref_design("D1"), "two-sided")
  expect_warning(
    cal <- qdm_calibrate(two, a$scenario_go, a$scenario_nogo, a$target_go,
                         a$target_nogo),
    "the criterion of the calibrated design is stated by one-sided intervals"
  )
  expect_identical(c(cal$gamma_go, cal$gamma_nogo), c(0.7, 0.41))
  expect_identical(cal$design$criterion$interval, "one-sided")
  expect_silent(
    cal <- qdm_calibrate(two, a$scenario_go, a$scenario_nogo, a$target_go,
                         a$target_nogo, grid = c(0.6, 0.7, 0.8, 0.9))
  )
  expect_identical(c(cal$gamma_go, cal$gamma_nogo), c(0.7, 0.6))
  expect_identical(cal$design$criterion$interval, "two-sided")
})
