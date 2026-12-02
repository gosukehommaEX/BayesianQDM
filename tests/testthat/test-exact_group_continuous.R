test_that("exact_group_continuous() gives the location and scale of the mean", {
  # The constants reproduce posterior_continuous() for any sample mean and
  # standard deviation
  ybar <- c(-3, 15, 40)
  s <- c(12, 30, 5)
  w <- 9 * s ^ 2
  priors <- list(prior_vague(), prior_nix(5, 2, 4, 20))
  exts <- list(NULL, borrow(data_continuous(6, 20, 30), 0.5))
  for (pr in priors) {
    for (ex in exts) {
      post <- posterior_continuous(pr, 10L, ybar, s, external = ex)
      g <- exact_group_continuous(pr, 10L, ex, posterior = TRUE)
      expect_identical(names(g), c("a", "b", "e", "c", "m", "f", "nu", "n"))
      ss <- g[["e"]] + w + g[["c"]] * (ybar - g[["m"]]) ^ 2
      expect_equal(g[["a"]] + g[["b"]] * ybar, post$mu)
      expect_equal(g[["f"]] * ss, post$sigma2 / post$kappa)
      expect_equal(g[["nu"]], post$nu)
      expect_identical(g[["n"]], 10)
      gp <- exact_group_continuous(pr, 10L, ex, posterior = FALSE, m = 40)
      expect_equal(gp[["f"]] * ss, post$sigma2 * (1 / post$kappa + 1 / 40))
    }
  }
  # Vague prior and no external data
  expect_equal(exact_group_continuous(prior_vague(), 12L, NULL, TRUE),
               c(a = 0, b = 1, e = 0, c = 0, m = 0, f = 1 / (11 * 12),
                 nu = 11, n = 12))
})

test_that("exact_group_continuous() handles a0 n_e = 1 and reflection", {
  # Vague prior with a0 * n_e = 1: no degrees of freedom before the current
  # data, but the sum of squares is still defined
  ex <- borrow(data_continuous(10, 5, 8), 0.1)
  g <- exact_group_continuous(prior_vague(), 6L, ex, TRUE)
  post <- posterior_continuous(prior_vague(), 6L, 7, 9, external = ex)
  expect_equal(g[["e"]], 0.1 * 9 * 64)
  expect_equal(g[["a"]] + g[["b"]] * 7, post$mu)
  expect_equal(g[["f"]] * (g[["e"]] + 5 * 81 + g[["c"]] * (7 - 5) ^ 2),
               post$sigma2 / post$kappa)
  # Reflection: the prior and external means change sign
  pr <- prior_nix(5, 2, 4, 20)
  ex2 <- borrow(data_continuous(6, 20, 30), 0.5)
  g1 <- exact_group_continuous(pr, 10L, ex2, TRUE)
  g2 <- exact_group_continuous(pr, 10L, ex2, TRUE, flip = TRUE)
  expect_equal(g2[c("a", "m")], -g1[c("a", "m")])
  expect_equal(g2[c("b", "e", "c", "f", "nu", "n")],
               g1[c("b", "e", "c", "f", "nu", "n")])
})
