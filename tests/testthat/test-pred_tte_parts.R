# Parts of the computation of the predictive probabilities of a
# time-to-event design by numerical integration (method = "NI"): the range
# and the adaptive grid of the log hazard, the splines, and the
# probabilities of the future study given the hazard. With complete
# follow-up (every subject has an event by the analysis at time 1000), the
# total observed time E of m subjects is Gamma(m, lambda), and the
# references are Gamma probabilities.

test_that("pred_tte_range() covers the distributions down to the floor", {
  # Analysis at a time: floor 1e-10 / (m tau)
  shape <- c(6.1, 12.1)
  rate <- c(71, 201)
  r <- pred_tte_range(shape, rate, 10, conduct_example)
  lo <- max(log(min(qgamma(1e-14, shape, rate))),
            log(1e-10 / (10 * 15.44)))
  hi <- log(max(qgamma(1e-14, shape, rate, lower.tail = FALSE)))
  expect_equal(r, c(lo, hi))
  expect_equal(pred_tte_range(6.1, 71, 10, conduct_example,
                              to_floor = TRUE)[1L],
               log(1e-10 / (10 * 15.44)))
  # Analysis at an event with dropout: floor 1e-10 / (m (s + 1 / h)) for
  # the last piece of the dropout hazard
  expect_equal(pred_tte_range(0.1, 1, 10, conduct_r4, to_floor = TRUE)[1L],
               log(1e-10 / (10 * (0 + 1 / 0.05))))
  # Analysis at time 9 during the enrollment
  expect_equal(pred_tte_range(0.1, 1, 10, conduct_r2, to_floor = TRUE)[1L],
               log(1e-10 / (10 * 9)))
  # Analysis at an event without dropout: 1e-6 / end of the enrollment
  co <- conduct_tte(accrual_time = c(0, 8), cut_events = 5)
  expect_equal(pred_tte_range(0.1, 1, 10, co, to_floor = TRUE)[1L],
               log(1e-6 / 8))
  # The range is at least 1 wide
  r2 <- pred_tte_range(0.1, 1e30, 10, conduct_example)
  expect_equal(r2[2L] - r2[1L], 1)
})

test_that("cpp_spline_rows() interpolates by natural cubic splines", {
  x <- c(0, 0.3, 0.7, 1.2, 2, 3)
  y <- cbind(sin(x), exp(-x))
  xout <- c(-1, 0, 0.1, 0.55, 1.9, 2.99, 3, 4)
  s <- cpp_spline_rows(x, y, xout)
  expect_identical(dim(s), c(8L, 2L))
  for (j in 1:2) {
    f <- stats::splinefun(x, y[, j], method = "natural")
    inside <- xout >= 0 & xout <= 3
    expect_abs_close(s[inside, j], f(xout[inside]), 1e-12)
    # Constant outside the knots
    expect_identical(s[!inside, j], y[c(1, 6), j])
  }
})

test_that("pred_tte_refine() refines the grid where it is needed", {
  fun <- function(w) cbind(stats::pnorm(w, 1, 0.2), exp(-w^2))
  g <- pred_tte_refine(fun, -3, 4, tol = 1e-7, max_change = 0.05)
  expect_false(is.unsorted(g$w, strictly = TRUE))
  expect_identical(range(g$w), c(-3, 4))
  expect_identical(g$y, fun(g$w))
  # No large changes between adjacent points
  expect_lt(max(abs(diff(g$y))), 0.05 + 1e-12)
  # The splines interpolate within about the tolerance
  w <- seq(-3, 4, length.out = 2001)
  expect_lt(max(abs(cpp_spline_rows(g$w, g$y, w) - fun(w))), 1e-6)
  # The grid is finer near the steep part
  near <- sum(abs(g$w - 1) < 0.5)
  far <- sum(abs(g$w + 2) < 0.5)
  expect_gt(near, 2 * far)
})

test_that("cpp_pred_tte_h() matches the complete follow-up", {
  ca <- conduct_args(conduct_long)
  lam <- c(0.05, 0.1, 0.2, 0.5)
  h <- function(effect, fixed, q) {
    cpp_pred_tte_h(10L, effect, if (effect == 1L) 1 else 3, fixed, 0.1, 1, q,
                   lam, ca$acc_time, ca$acc_cum, ca$drop_start,
                   ca$drop_hazard, ca$cut_time, ca$cut_events, 1e-10)
  }
  # Milestone survival: exp(-3 (a + m) / (b + E)) - 0.55 > 0.05 if and only
  # if E > (a + m) / c - b, c = -log(0.6) / 3
  e <- 10.1 / (-log(0.6) / 3) - 1
  expect_abs_close(h(0L, 0.55, 0.05), pgamma(e, 10, lam, lower.tail = FALSE),
                   1e-9)
  # Hazard ratio with the control hazard log(2) / 6: (a + m) / (b + E) /
  # lambda_0 > 0.8 if and only if E < (a + m) / (0.8 lambda_0) - b
  e_h <- 10.1 / (0.8 * log(2) / 6) - 1
  expect_abs_close(h(1L, log(2) / 6, 0.8), pgamma(e_h, 10, lam), 1e-9)
})

test_that("cpp_pred_tte_table() matches the complete follow-up", {
  ca <- conduct_args(conduct_long)
  lam <- c(0.05, 0.2)
  u <- seq(-6, 0.5, by = 0.25)
  f <- cpp_pred_tte_table(10L, 0.1, 1, lam, u, ca$acc_time, ca$acc_cum,
                          ca$drop_start, ca$drop_hazard, ca$cut_time)
  expect_identical(dim(f), c(2L, length(u)))
  # P(log((a + m) / (b + E)) <= u) = P(E >= (a + m) exp(-u) - b)
  y <- 10.1 * exp(-u) - 1
  for (i in 1:2) {
    ref <- ifelse(y > 0, pgamma(y, 10, lam[i], lower.tail = FALSE), 1)
    expect_abs_close(f[i, ], ref, 1e-9)
  }
})

test_that("pred_tte_table() keeps the point mass of no enrolled subject", {
  skip_on_cran()
  # Analysis at time 9 during the enrollment: 15 / 24 of the subjects are
  # enrolled
  tab <- pred_tte_table(4L, prior_gamma(0.1, 1), conduct_r2, c(-4, 0))
  expect_equal(tab$atom, (9 / 24)^4)
  expect_identical(tab$prior, c(0.1, 1))
  expect_identical(nrow(tab$f), length(tab$w))
  expect_identical(ncol(tab$f), length(tab$u))
  # The grid of u is cut where the table is within 1e-9 of 0 and of
  # 1 - atom for all the hazards (the values are accurate to about 1e-10)
  expect_abs_close(tab$f[, length(tab$u)] + tab$atom, 1, 2e-9)
  expect_true(all(tab$f[, 1L] < 2e-9))
  expect_true(all(diff(t(tab$f)) >= -1e-9))
  du <- diff(tab$u)
  expect_abs_close(du, 0.02, 1e-12)
  expect_gt(tab$u[1L], log(0.1 / (1 + 4 * 9)) - 0.02)
})
