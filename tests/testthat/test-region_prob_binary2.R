# References: Python_reference/ref_binary2_qdm.py (A: rational arithmetic
# over all future count vectors; C: Monte Carlo with 2e7 draws).
alpha_a1 <- rbind(c(2, 1, 3, 4) + 0.25, c(4, 2, 3, 1) + 0.25)

test_that("region_prob_binary2() computes predictive probabilities exactly", {
  cases <- list(
    list(t = c(2, 1, 3, 4), c = c(4, 2, 3, 1), m = c(4, 3), q = c(0.1, 0),
         ref = c(0.421763759173932, 0.221546787701068, 0.225275968676342,
                 0.131413484448658)),
    # Ties of the future effects with the null values 0 and 0.25
    list(t = c(1, 2, 2, 1), c = c(2, 1, 1, 2), m = c(4, 4), q = c(0, 0.25),
         ref = c(0.0734282326698303, 0.312585561275482, 0.116701772212982,
                 0.497284433841705)),
    list(t = c(0, 0, 0, 3), c = c(3, 0, 0, 0), m = c(2, 5),
         q = c(-0.2, 0.4),
         ref = c(0.838421426500593, 0.143884481702532, 0.00752583912440709,
                 0.0101682526724679))
  )
  for (k in seq_along(cases)) {
    cs <- cases[[k]]
    cr <- criterion_predictive(cs$q, m_t = cs$m[1], m_c = cs$m[2],
                               gamma_go = 0.5, gamma_nogo = 0.5)
    p <- region_prob_binary2(cr, matrix(cs$t + 0.25, 1L),
                             matrix(cs$c + 0.25, 1L), 1L, 1L, as.list(1:4),
                             10L)
    expect_equal(p[1L, ], cs$ref, tolerance = 1e-12, info = paste("case", k))
  }
  # Unions of regions and several pairs at once
  cr <- criterion_predictive(c(0.1, 0), m_t = 4, m_c = 3, gamma_go = 0.5,
                             gamma_nogo = 0.5)
  p2 <- region_prob_binary2(cr, alpha_a1, alpha_a1[2:1, ], c(1L, 2L),
                            c(1L, 1L), list(1:2, 1:4), 10L)
  expect_identical(dim(p2), c(2L, 2L))
  expect_equal(p2[1L, ], c(0.421763759173932 + 0.221546787701068, 1),
               tolerance = 1e-12)
  # Many pairs (the C++ code checks for user interrupts every 10000 pairs)
  p3 <- region_prob_binary2(cr, alpha_a1, alpha_a1, rep(1L, 10000L),
                            rep(2L, 10000L), list(1L), 10L)
  expect_equal(range(p3), rep(0.421763759173932, 2), tolerance = 1e-12)
  # Null values far outside [-1, 1]: every future effect on endpoint 1 is
  # larger and none on endpoint 2
  far <- criterion_predictive(c(-1e17, 1e17), m_t = 4, m_c = 3,
                              gamma_go = 0.5, gamma_nogo = 0.5)
  p4 <- region_prob_binary2(far, alpha_a1, alpha_a1, 1L, 2L, as.list(1:4),
                            10L)
  expect_equal(p4[1L, ], c(0, 1, 0, 0), tolerance = 1e-12)
})

test_that("region_prob_binary2() estimates posterior probabilities", {
  ref <- c(0.430209, 0.068027, 0.239321, 0.039777, 0.006862, 0.025173,
           0.101228, 0.018258, 0.071145)
  n_mc <- 200000L
  set.seed(2026)
  p <- region_prob_binary2(criterion_posterior(c(0.15, 0.15), c(0.1, 0.1),
                                               0.5, 0.5),
                           alpha_a1[1L, , drop = FALSE],
                           alpha_a1[2L, , drop = FALSE], 1L, 1L,
                           c(as.list(1:9), list(1:3, c(1L, 4L, 7L), 1:2)),
                           n_mc)
  se <- sqrt(ref * (1 - ref) * (1 / n_mc + 1 / 2e7))
  expect_true(all(abs(p[1L, 1:9] - ref) <= 4.5 * se))
  expect_equal(sum(p[1L, 1:9]), 1, tolerance = 1e-12)
  # Unions that are not events on one endpoint use the same draws as the
  # regions
  expect_equal(p[1L, 12], sum(p[1L, 1:2]), tolerance = 1e-12)
  # Events on one endpoint are computed exactly: differences of two Beta
  # variables
  exact1 <- pbetadiff(0.15, 7.5, 3.5, 4.5, 6.5, lower.tail = FALSE)
  exact2 <- pbetadiff(0.15, 5.5, 5.5, 3.5, 7.5, lower.tail = FALSE)
  expect_equal(exact1, 0.737498698318608, tolerance = 1e-9)
  expect_equal(p[1L, 10:11], c(exact1, exact2), tolerance = 1e-12)
})

test_that("region_prob_binary2() computes events on one endpoint exactly", {
  # Independent computation: P(pi_t - pi_c > q) by integrate() over the
  # control rate, with the Beta marginal distributions of the Dirichlet
  # distributions (endpoint 1: cells 10 and 11, endpoint 2: cells 01 and 11)
  above <- function(q, a, c) {
    at <- c(a[3] + a[4], a[1] + a[2], a[2] + a[4], a[1] + a[3])
    ac <- c(c[3] + c[4], c[1] + c[2], c[2] + c[4], c[1] + c[3])
    vapply(1:2, function(e) {
      k <- 2 * e - 1
      stats::integrate(function(x) {
        stats::dbeta(x, ac[k], ac[k + 1]) *
          stats::pbeta(x + q[e], at[k], at[k + 1], lower.tail = FALSE)
      }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
    }, numeric(1))
  }
  cr <- criterion_posterior(c(0.15, 0.2), c(0.1, -0.05), 0.5, 0.5)
  sets <- list(1:3, c(1L, 4L, 7L), 4:6, c(2L, 5L, 8L), 7:9, c(3L, 6L, 9L))
  # nMC = 1 would give Monte Carlo estimates of 0 or 1
  p <- region_prob_binary2(cr, alpha_a1, alpha_a1[2:1, ], 1:2, 1:2, sets, 1L)
  for (i in 1:2) {
    up_tv <- above(c(0.15, 0.2), alpha_a1[i, ], alpha_a1[3L - i, ])
    up_mav <- above(c(0.1, -0.05), alpha_a1[i, ], alpha_a1[3L - i, ])
    expect_equal(p[i, ], c(up_tv, up_mav - up_tv, 1 - up_mav),
                 tolerance = 1e-9, info = paste("pair", i))
  }
  # Fixed control: Beta distribution functions
  f <- region_prob_binary2(cr, alpha_a1, NULL, 1:2, NULL, sets[c(1L, 6L)],
                           1L, fixed = c(0.3, 0.4))
  expect_equal(f[, 1L], stats::pbeta(0.45, alpha_a1[, 3] + alpha_a1[, 4],
                                     alpha_a1[, 1] + alpha_a1[, 2],
                                     lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(f[, 2L], stats::pbeta(0.35, alpha_a1[, 2] + alpha_a1[, 4],
                                     alpha_a1[, 1] + alpha_a1[, 3]),
               tolerance = 1e-12)
  # Smaller effects favorable on endpoint 1: the Go event is pi_t - pi_c <
  # -0.15
  cl <- criterion_posterior(c(-0.15, 0.2), c(-0.1, -0.05), 0.5, 0.5,
                            direction = c("less", "greater"))
  pl <- region_prob_binary2(cl, alpha_a1, alpha_a1[2:1, ], 1L, 1L,
                            list(1:3), 1L)
  expect_equal(pl[1L, 1L], 1 - above(c(-0.15, 0), alpha_a1[1L, ],
                                     alpha_a1[2L, ])[1L], tolerance = 1e-9)
})

test_that("region_prob_binary2() handles a fixed control", {
  # Python_reference/ref_fixed_tte_qdm.py (design BF1): exact enumeration of
  # the future cell counts of the treatment group
  cr <- criterion_predictive(c(0.1, 0), m_t = 4, gamma_go = 0.4,
                             gamma_nogo = 0.3)
  p <- region_prob_binary2(cr, matrix(c(1, 0, 1, 1) + 0.25, 1L), NULL, 1L,
                           NULL, as.list(1:4), 10L, fixed = c(0.25, 0.5))
  expect_equal(p[1L, ], c(0.204310825893, 0.569126674107, 0.0222516741071,
                          0.204310825893), tolerance = 1e-10)
  # Posterior probabilities from draws of the treatment distribution only:
  # with fixed values 0, the regions are those of the treatment rates
  set.seed(2)
  cp <- criterion_posterior(c(0.5, 0.5), c(0.3, 0.3), 0.5, 0.5)
  a <- matrix(c(2, 1, 3, 4) + 0.25, 1L)
  p2 <- region_prob_binary2(cp, a, NULL, c(1L, 1L), NULL, as.list(1:9),
                            20000L, fixed = c(0, 0))
  # Both pairs use the same draws
  expect_identical(p2[1L, ], p2[2L, ])
  expect_equal(sum(p2[1L, ]), 1)
  set.seed(3)
  p3 <- region_prob_binary2(cp, a, NULL, 1L, NULL, list(1L), 20000L,
                            fixed = c(0, 0), method = "MC")
  set.seed(3)
  g <- matrix(stats::rgamma(4 * 20000, rep(a[1L, ], 20000)), ncol = 4,
              byrow = TRUE)
  pi1 <- (g[, 3] + g[, 4]) / rowSums(g)
  pi2 <- (g[, 2] + g[, 4]) / rowSums(g)
  expect_equal(p3[1L, 1L], mean(pi1 > 0.5 & pi2 > 0.5))
})

test_that("region_prob_binary2() reverses the regions of an endpoint for direction = \"less\"", {
  # Python_reference/ref_direction_qdm.py: exact enumeration with the
  # strict inequality theta2 < NULL2 for the Go side of endpoint 2 (ties
  # with the null value 0 occur)
  cr <- criterion_predictive(c(0.1, 0), m_t = 4, m_c = 3, gamma_go = 0.5,
                             gamma_nogo = 0.5,
                             direction = c("greater", "less"))
  p <- region_prob_binary2(cr, matrix(c(2, 1, 3, 4) + 0.25, 1L),
                           matrix(c(4, 2, 3, 1) + 0.25, 1L), 1L, 1L,
                           as.list(1:4), 10L)
  expect_equal(p[1L, ], c(0.199878312057982, 0.44343223481702,
                          0.114812124458627, 0.241877328666374),
               tolerance = 1e-12)
  c2 <- criterion_predictive(c(0.1, 0), m_t = 4, m_c = 3, gamma_go = 0.5,
                             gamma_nogo = 0.5, direction = "less")
  p2 <- region_prob_binary2(c2, matrix(c(2, 1, 3, 4) + 0.25, 1L),
                            matrix(c(4, 2, 3, 1) + 0.25, 1L), 1L, 1L,
                            as.list(1:4), 10L)
  expect_equal(p2[1L, ], c(0.114812124458627, 0.241877328666374,
                           0.199878312057982, 0.44343223481702),
               tolerance = 1e-12)
})

test_that("region_prob_binary2() reflects both endpoints in posterior probabilities", {
  # Marginal probabilities against the Beta distributions of the marginal
  # response rates (Python_reference/ref_direction_qdm.py)
  cr <- criterion_posterior(c(0.3, 0.1), c(0.4, 0.2), 0.5, 0.5,
                            direction = "less")
  n_mc <- 100000L
  set.seed(7)
  p <- region_prob_binary2(cr, alpha_a1[1L, , drop = FALSE],
                           alpha_a1[2L, , drop = FALSE], 1L, 1L,
                           list(1:3, c(1L, 4L, 7L), 7:9, c(3L, 6L, 9L)),
                           n_mc)
  ref <- c(0.539691439821062, 0.335733557366368, 0.269781322197002,
           0.472881048257155)
  # Events on one endpoint: computed exactly
  expect_equal(p[1L, ], ref, tolerance = 1e-9)
  # The same draws as the reference direction with the cells permuted
  # (endpoint 2 complemented: 00 <-> 01, 10 <-> 11) and negated thresholds
  c2 <- criterion_posterior(c(0.3, 0.1), c(0.2, 0.2), 0.5, 0.5,
                            direction = c("greater", "less"))
  ref2 <- criterion_posterior(c(0.3, -0.1), c(0.2, -0.2), 0.5, 0.5)
  set.seed(8)
  a <- region_prob_binary2(c2, alpha_a1, alpha_a1[2:1, ], 1:2, c(1L, 1L),
                           as.list(1:9), 500L)
  set.seed(8)
  b <- region_prob_binary2(ref2, alpha_a1[, c(2, 1, 4, 3)],
                           alpha_a1[2:1, c(2, 1, 4, 3)], 1:2, c(1L, 1L),
                           as.list(1:9), 500L)
  expect_identical(a, b)
  # Fixed control rates are complemented on the reflected endpoint
  set.seed(9)
  f1 <- region_prob_binary2(c2, alpha_a1, NULL, 1:2, NULL, as.list(1:9),
                            500L, fixed = c(0.3, 0.4))
  set.seed(9)
  f2 <- region_prob_binary2(ref2, alpha_a1[, c(2, 1, 4, 3)], NULL, 1:2,
                            NULL, as.list(1:9), 500L, fixed = c(0.3, 0.6))
  expect_identical(f1, f2)
})

# References for the raked estimates: Python_reference/ref_binary2_joint.py.
# J1 and J2: Monte Carlo simulation with 1e8 draws, with the control rate of
# endpoint 1 integrated exactly (se: their standard errors); J3: exact, by
# double integration (fixed control of design BF2). sd: standard deviation
# of one draw of the raked estimate (0.4 to 0.9 times that of a proportion).
ref_joint <- list(
  J1 = list(t = c(2, 1, 3, 4), c = c(4, 2, 3, 1),
            ref = c(0.429989629109679, 0.0680484425546967, 0.239462255562158,
                    0.0397891663981142, 0.00690868528303318, 0.0251016997273433,
                    0.10122599600128, 0.0182618733144547, 0.0712122520492404),
            se = c(3.94911565974988e-05, 1.59534522669064e-05,
                   3.41297975320681e-05, 4.55545807290961e-06,
                   2.40300686940117e-06, 4.30144706226565e-06,
                   1.67152596600612e-05, 6.76234904151287e-06,
                   1.62456499937657e-05),
            sd = c(0.218687711016092, 0.128946226892987, 0.210376211290666,
                   0.12826642820795, 0.0760436526029428, 0.12299874838065,
                   0.195610787658954, 0.115259607952916, 0.188876746245884)),
  J2 = list(t = c(2, 3, 0, 5), c = c(2, 6, 1, 1),
            ref = c(0.284881888738057, 0.0843110999276176, 0.375977599553624,
                    0.0248793554275745, 0.00739974416634312, 0.0417178169795085,
                    0.0618045385920658, 0.0171307111408451, 0.101897245474365),
            se = c(3.78282460566674e-05, 1.72530089514491e-05,
                   3.64967329190042e-05, 4.23917623504402e-06,
                   2.58947608200199e-06, 5.77369472600782e-06,
                   1.26512083555158e-05, 5.77632543073066e-06,
                   1.89838310404067e-05),
            sd = c(0.207693553846748, 0.130745574716468, 0.216554895866061,
                   0.123867122749718, 0.0787516481823508, 0.129876638431666,
                   0.183212131453632, 0.114127714347186, 0.191129026953033)),
  J3 = list(t = c(2, 1, 3, 4), fixed = c(0.35, 0.3),
            ref = c(0.396289172427082, 0.285776830473954, 0.0528594765924535,
                    0.0948750365349849, 0.114275107001678, 0.0285566731336765,
                    0.00883579103793333, 0.0121222747868637,
                    0.00640963801137406),
            se = 0,
            sd = c(0.216178463295141, 0.217699601435567, 0.136388564659448,
                   0.209133606507605, 0.21077719281588, 0.130870954401829,
                   0.0763027814759452, 0.0807425138288578, 0.0678422307280221))
)

test_that("region_prob_binary2() rakes the draws to the exact probabilities", {
  n_mc <- 200000L
  cr <- criterion_posterior(c(0.15, 0.15), c(0.1, 0.1), 0.5, 0.5)
  cf <- criterion_posterior(c(0.25, 0.2), c(0.05, 0), 0.5, 0.5)
  for (nm in names(ref_joint)) {
    cs <- ref_joint[[nm]]
    set.seed(31)
    p <- if (is.null(cs$fixed)) {
      region_prob_binary2(cr, matrix(cs$t + 0.25, 1L),
                          matrix(cs$c + 0.25, 1L), 1L, 1L, as.list(1:9),
                          n_mc)
    } else {
      region_prob_binary2(cf, matrix(cs$t + 0.25, 1L), NULL, 1L, NULL,
                          as.list(1:9), n_mc, fixed = cs$fixed)
    }
    tol <- 4.5 * sqrt(cs$sd^2 / n_mc + cs$se^2)
    expect_true(all(abs(p[1L, ] - cs$ref) <= tol), info = nm)
  }
})

test_that("region_prob_binary2() makes the regions add up to the exact bands", {
  # Beta parameters of the marginal response rates of endpoints 1 and 2
  m1 <- function(x) c(x[3] + x[4], x[1] + x[2])
  m2 <- function(x) c(x[2] + x[4], x[1] + x[3])
  # Probabilities of theta above the TV, between the MAV and the TV, and at
  # most the MAV
  bands <- function(tv, mav, at, ac) {
    lo <- function(q) pbetadiff(q, at[1], at[2], ac[1], ac[2])
    c(pbetadiff(tv, at[1], at[2], ac[1], ac[2], lower.tail = FALSE),
      lo(tv) - lo(mav), lo(mav))
  }
  a <- alpha_a1[1L, ]
  b <- alpha_a1[2L, ]
  cr <- criterion_posterior(c(0.15, 0.2), c(0.1, -0.05), 0.5, 0.5)
  set.seed(4)
  p <- region_prob_binary2(cr, alpha_a1[1L, , drop = FALSE],
                           alpha_a1[2L, , drop = FALSE], 1L, 1L,
                           as.list(1:9), 1000L)
  tab <- matrix(p[1L, ], 3L, byrow = TRUE)
  expect_equal(rowSums(tab), bands(0.15, 0.1, m1(a), m1(b)),
               tolerance = 1e-10)
  expect_equal(colSums(tab), bands(0.2, -0.05, m2(a), m2(b)),
               tolerance = 1e-10)
  # Unions are sums of the raked regions of the same draws
  set.seed(4)
  u <- region_prob_binary2(cr, alpha_a1[1L, , drop = FALSE],
                           alpha_a1[2L, , drop = FALSE], 1L, 1L,
                           list(1L, c(1L, 2L, 5L), 1:9), 1000L)
  expect_equal(u[1L, ], c(p[1L, 1L], sum(p[1L, c(1L, 2L, 5L)]), 1),
               tolerance = 1e-12)
  # method = "MC": proportions of the same draws
  set.seed(4)
  pm <- region_prob_binary2(cr, alpha_a1[1L, , drop = FALSE],
                            alpha_a1[2L, , drop = FALSE], 1L, 1L,
                            as.list(1:9), 1000L, method = "MC")
  expect_equal(pm * 1000, round(pm * 1000), tolerance = 1e-12)
  expect_gt(max(abs(pm - p)), 0)
  # Smaller effects favorable on endpoint 1: band 1 is theta1 < -0.15
  cl <- criterion_posterior(c(-0.15, 0.2), c(-0.1, -0.05), 0.5, 0.5,
                            direction = c("less", "greater"))
  set.seed(5)
  pl <- region_prob_binary2(cl, alpha_a1[1L, , drop = FALSE],
                            alpha_a1[2L, , drop = FALSE], 1L, 1L,
                            as.list(1:9), 1000L)
  lo1 <- function(q) pbetadiff(q, m1(a)[1], m1(a)[2], m1(b)[1], m1(b)[2])
  expect_equal(rowSums(matrix(pl[1L, ], 3L, byrow = TRUE)),
               c(lo1(-0.15), lo1(-0.1) - lo1(-0.15), 1 - lo1(-0.1)),
               tolerance = 1e-9)
  # Fixed control: Beta distribution functions of the treatment rates
  set.seed(6)
  pf <- region_prob_binary2(cr, alpha_a1[1L, , drop = FALSE], NULL, 1L,
                            NULL, as.list(1:9), 1000L, fixed = c(0.3, 0.4))
  tf <- matrix(pf[1L, ], 3L, byrow = TRUE)
  pb <- function(x, q) stats::pbeta(q, x[1], x[2])
  expect_equal(rowSums(tf), c(1 - pb(m1(a), 0.45),
                              pb(m1(a), 0.45) - pb(m1(a), 0.4),
                              pb(m1(a), 0.4)), tolerance = 1e-10)
  expect_equal(colSums(tf), c(1 - pb(m2(a), 0.6),
                              pb(m2(a), 0.6) - pb(m2(a), 0.35),
                              pb(m2(a), 0.35)), tolerance = 1e-10)
})
