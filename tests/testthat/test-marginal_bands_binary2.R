test_that("marginal_bands_binary2() gives the probabilities of the bands", {
  cr <- criterion_posterior(c(0.15, 0.2), c(0.1, -0.05), 0.5, 0.5)
  # Treatment rows 1 and 3 have the same Beta distribution on endpoint 1
  # (cells 10 + 11 against 00 + 01) but not on endpoint 2
  at <- rbind(c(2, 1, 3, 4), c(4, 2, 3, 1), c(1, 2, 5, 2)) + 0.25
  ac <- rbind(c(4, 2, 3, 1), c(2, 3, 4, 1)) + 0.25
  pair_t <- c(1L, 2L, 3L, 1L, 3L)
  pair_c <- c(1L, 1L, 2L, 2L, 1L)
  # Beta parameters of the marginal response rates
  m <- list(function(x) c(x[3] + x[4], x[1] + x[2]),
            function(x) c(x[2] + x[4], x[1] + x[3]))
  tv <- c(0.15, 0.2)
  mav <- c(0.1, -0.05)
  for (e in 1:2) {
    b <- marginal_bands_binary2(e, cr, at, ac, pair_t, pair_c)
    # One row per pair of distinct marginal distributions
    expect_identical(nrow(b$prob), c(4L, 6L)[e])
    for (k in seq_along(pair_t)) {
      x <- m[[e]](at[pair_t[k], ])
      y <- m[[e]](ac[pair_c[k], ])
      lo <- function(q) pbetadiff(q, x[1], x[2], y[1], y[2])
      want <- c(pbetadiff(tv[e], x[1], x[2], y[1], y[2], lower.tail = FALSE),
                lo(tv[e]) - lo(mav[e]), lo(mav[e]))
      expect_equal(b$prob[b$row[k], ], want, tolerance = 1e-12,
                   info = paste("endpoint", e, "pair", k))
    }
    expect_equal(rowSums(b$prob), rep(1, nrow(b$prob)), tolerance = 1e-9)
  }
  # Pairs 1 and 5 have the same marginal distributions on endpoint 1
  b1 <- marginal_bands_binary2(1, cr, at, ac, pair_t, pair_c)
  expect_identical(b1$row[1L], b1$row[5L])
})

test_that("marginal_bands_binary2() handles a fixed control", {
  cr <- criterion_posterior(c(0.15, 0.2), c(0.1, -0.05), 0.5, 0.5)
  at <- rbind(c(2, 1, 3, 4), c(1, 2, 5, 2)) + 0.25
  f <- marginal_bands_binary2(2, cr, at, NULL, c(2L, 1L, 2L), NULL,
                              fixed = c(0.3, 0.4))
  expect_identical(nrow(f$prob), 2L)
  expect_identical(f$row[1L], f$row[3L])
  # theta2 > 0.2 when the treatment rate exceeds 0.6, and > -0.05 above 0.35
  for (k in 1:2) {
    x <- c(at[k, 2] + at[k, 4], at[k, 1] + at[k, 3])
    pb <- function(q) stats::pbeta(q, x[1], x[2])
    expect_equal(f$prob[f$row[3L - k], ],
                 c(1 - pb(0.6), pb(0.6) - pb(0.35), pb(0.35)),
                 tolerance = 1e-12, info = paste("row", k))
  }
})
