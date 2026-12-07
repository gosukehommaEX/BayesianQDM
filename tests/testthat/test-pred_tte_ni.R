# Posterior predictive probabilities of a time-to-event design computed by
# numerical integration (method = "NI" of design_tte()). References: the
# closed forms of helper-designs-tte.R (complete follow-up of the future
# study: T3, T4, P1, P2), helper-designs-tte-ni.R (ref_above_ni) and the
# simulation of future studies (method = "MC"). The designs are chosen so
# that each block takes a few seconds with the debug build of
# devtools::load_all().

test_that("method = \"NI\" matches the closed forms (fixed control)", {
  p3 <- region_prob_tte(ref_design_tte("T3", method = "NI"), post_ni$t, NULL)
  expect_abs_close(p3$go, ref_prob_tte$T3[["go"]], 1e-7)
  # The Go and NoGo probabilities add up to 1 (up to rounding: they are
  # P(future effect > NULL) and its complement)
  expect_abs_close(p3$go + p3$nogo, 1, 1e-12)
  # Hazard ratio, direction = "less"
  p1 <- region_prob_tte(ref_design_hr("P1", method = "NI"), post_ni$t_hr,
                        NULL)
  expect_abs_close(c(p1$go, p1$nogo), unname(ref_prob_hr$P1), 1e-7)
})

test_that("method = \"NI\" matches the closed forms (concurrent control)", {
  p4 <- region_prob_tte(ref_design_tte("T4", method = "NI"), post_ni$t,
                        post_ni$c)
  expect_abs_close(c(p4$go, p4$nogo), unname(ref_prob_tte$T4), 1e-7)
})

test_that("method = \"NI\" matches the closed forms (hazard ratio)", {
  p2 <- region_prob_tte(ref_design_hr("P2", method = "NI"), post_ni$t_hr,
                        post_ni$c_hr)
  expect_abs_close(c(p2$go, p2$nogo), unname(ref_prob_hr$P2), 1e-7)
})

test_that("method = \"NI\" uses one table for two equal groups", {
  # Equal numbers of future subjects and equal priors
  p <- region_prob_tte(ref_design_ni("C3"),
                       list(shape = c(6.1, 6.1), rate = c(71, 71)),
                       post_ni$c)
  expect_abs_close(p$go, rep(ref_above_ni[["C3"]], 2), 1e-7)
})

test_that("method = \"NI\" matches the independent computation (time)", {
  skip_on_cran()
  n1 <- region_prob_tte(ref_design_ni("N1"), post_ni$t, NULL)
  expect_abs_close(n1$go, ref_above_ni[["N1"]], 5e-7)
  # External or hypothetical control: the future study has a control group
  e1 <- region_prob_tte(ref_design_ni("E1"), post_ni$t, post_ni$h)
  expect_abs_close(e1$go, ref_above_ni[["E1"]], 5e-7)
  # The control posterior is that of the design, whatever is given
  e1b <- region_prob_tte(ref_design_ni("E1"), post_ni$t, NULL)
  expect_identical(e1b, e1)
})

test_that("method = \"NI\" matches the independent computation (concurrent)", {
  skip_on_cran()
  c1 <- region_prob_tte(ref_design_ni("C1"), post_ni$t, post_ni$c)
  expect_abs_close(c1$go, ref_above_ni[["C1"]], 5e-7)
  # Hazard ratio, direction = "less": Go is P(future HR < 0.8); the control
  # parameters are recycled
  c2 <- region_prob_tte(ref_design_ni("C2"),
                        list(shape = c(12.1, 30.1), rate = c(201, 201)),
                        post_ni$c_hr)
  expect_abs_close(c2$go[1], 1 - ref_above_ni[["C2"]], 5e-7)
  expect_abs_close(c2$go + c2$nogo, c(1, 1), 1e-12)
  # More treatment events: a larger hazard ratio
  expect_lt(c2$go[2], c2$go[1])
  # Future study analyzed during the enrollment: the estimates of both
  # groups have point masses (no subject enrolled). The reference is a
  # simulation (standard error 5e-5); without the point mass of the control
  # group, the probability would be 0.32
  c4 <- region_prob_tte(ref_design_ni("C4"), post_ni$t, post_ni$c)
  expect_abs_close(c4$go, ref_above_ni[["C4"]], 3e-4)
})

test_that("the future criterion agrees with the simulation (event)", {
  # Future study of N2 analyzed at its 5th event: the probability of the
  # criterion given the hazard, and the simulation of method = "MC" with a
  # posterior distribution concentrated at that hazard
  des <- ref_design_ni("N2")
  ca <- conduct_args(conduct_r4)
  lam <- c(0.06, 0.12)
  h <- cpp_pred_tte_h(10L, 1L, 1, log(2) / 6, 0.1, 1, 0.8, lam,
                      ca$acc_time, ca$acc_cum, ca$drop_start,
                      ca$drop_hazard, ca$cut_time, ca$cut_events, 1e-10)
  n_mc <- 40000L
  des$method <- "MC"
  des$nMC <- n_mc
  set.seed(11)
  mc <- region_prob_tte(des, list(shape = 1e8 + 0 * lam, rate = 1e8 / lam),
                        NULL)
  # direction = "less": NoGo is P(future HR >= 0.8)
  expect_true(all(abs(h - mc$nogo) <= 4.5 * sqrt(h * (1 - h) / n_mc)))
  expect_true(all(h > 0.05 & h < 0.95))
})

test_that("method = \"NI\" computes several posterior distributions at once", {
  des <- ref_design_ni("N1")
  post <- list(shape = c(6.1, 12.1, 3.1), rate = c(71, 201, 20))
  all <- region_prob_tte(des, post, NULL)
  one <- vapply(1:3, function(i) {
    region_prob_tte(des, list(shape = post$shape[i], rate = post$rate[i]),
                    NULL)$go
  }, numeric(1))
  # The grids differ with the range of the distributions
  expect_abs_close(all$go, one, 1e-8)
  expect_abs_close(all$go[1], ref_above_ni[["N1"]], 5e-7)
})

test_that("method = \"NI\" does not use random numbers", {
  des <- ref_design_ni("N1")
  set.seed(1)
  before <- .Random.seed
  a <- region_prob_tte(des, post_ni$t, NULL)
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(region_prob_tte(des, post_ni$t, NULL), a)
})

test_that("qdm_decide() and qdm_boundary() use method = \"NI\"", {
  res <- qdm_decide(ref_design_tte("T3", method = "NI"), ref_data_tte$T3$t)
  expect_abs_close(c(res$prob_go, res$prob_nogo), unname(ref_prob_tte$T3),
                   1e-7)
  # The decision of each number of events at total observed time 70
  des <- ref_design_ni("N1")
  b <- qdm_boundary(des, n_t = 12, exposure_t = 70)
  p <- region_prob_tte(des, list(shape = 0.1 + 0:12, rate = rep(71, 13)),
                       NULL)
  dec <- ifelse(p$go >= 0.8 - 1e-10, "Go",
                ifelse(p$nogo >= 0.3 - 1e-10, "NoGo", "Gray"))
  got <- character(13)
  for (k in seq_len(nrow(b))) {
    got[(b$from[k]:b$to[k]) + 1L] <- as.character(b$decision[k])
  }
  expect_identical(got, dec)
  expect_true(all(c("Go", "NoGo") %in% dec))
  # 6 events: Go (the reference of N1 is 0.886 >= 0.8)
  expect_identical(dec[7], "Go")
})
