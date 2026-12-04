# Designs shared by the tests of two continuous endpoints. They are the
# designs K1 to K6 of Python_reference/ref_continuous2_qdm.py (closed-form
# posteriors, moment matching with adaptive quadrature, Monte Carlo
# simulation with 2e7 draws and simulation of 1e5 studies per scenario).
cov2 <- function(s1, s2, r) {
  matrix(c(s1 ^ 2, r * s1 * s2, r * s1 * s2, s2 ^ 2), 2L, 2L)
}

lambda_cs2 <- matrix(c(80 ^ 2, 15, 15, 6 ^ 2), 2L, 2L)
lambda_cs4 <- matrix(c(25, 1, 1, 9), 2L, 2L)

crit_cont2 <- function(gamma_go = 0.5, gamma_nogo = 0.3, ...) {
  criterion_posterior(theta_tv = c(10, 2), theta_mav = c(5, 1),
                      gamma_go = gamma_go, gamma_nogo = gamma_nogo, ...)
}

ref_design_cont2 <- function(name, method = "MM", nMC = 10000L) {
  vague <- prior_vague()
  switch(
    name,
    # Concurrent control, vague priors
    K1 = design_continuous2(12, 12, vague, vague, crit_cont2(),
                            method = method, nMC = nMC),
    # Case study 2 of Yamaguchi et al. (submitted)
    K2 = design_continuous2(30, 30, prior_niw(c(0, 1), 0.1, 4, lambda_cs2),
                            prior_niw(c(-10, -1), 0.1, 4, lambda_cs2),
                            crit_cont2(0.296, 0.244), method = method,
                            nMC = nMC),
    # NIW priors and external data for both groups, predictive criterion
    K3 = design_continuous2(
      12, 12, prior_niw(c(1.984, 1.191), 0.1, 4, lambda_cs4),
      prior_niw(c(-0.5, -1.5), 0.1, 4, lambda_cs4),
      criterion_predictive(c(1.984, 1.191), m_t = 50, m_c = 50,
                           gamma_go = 0.6, gamma_nogo = 0.5),
      external_t = borrow(data_continuous2(8, c(2, 1),
                                           matrix(c(25, 3, 3, 9), 2L)), 0.5),
      external_c = borrow(data_continuous2(20, c(-0.5, -1.5),
                                           matrix(c(24, 2, 2, 10), 2L)), 0.4),
      method = method, nMC = nMC
    ),
    # Hypothetical control, vague treatment prior
    K4 = design_continuous2(15, 0, vague,
                            criterion = crit_cont2(0.4, 0.3, go_regions = 1:2),
                            hypothetical_c = hypothetical(mean = c(-10, -1),
                                                          r = 1.5),
                            method = method, nMC = nMC),
    # External control only, vague control prior, marginal rule "and"
    K5 = design_continuous2(
      12, 0, prior_niw(c(0, 1), 0.1, 4, lambda_cs2), vague,
      crit_cont2(c(0.6, 0.5), c(0.5, 0.6), rule = "and"),
      external_c = borrow(data_continuous2(20, c(-10, -1), cov2(70, 5, 0.3)),
                          0.5),
      method = method, nMC = nMC
    ),
    # Predictive criterion with a hypothetical control
    K6 = design_continuous2(15, 0, vague,
                            criterion = criterion_predictive(
                              c(5, 1), m_t = 40, m_c = 30, gamma_go = 0.7,
                              gamma_nogo = 0.6
                            ),
                            hypothetical_c = hypothetical(mean = c(0, 0),
                                                          r = 2),
                            method = method, nMC = nMC),
    # Fixed control (Python_reference/ref_fixed_tte_qdm.py), posterior
    # criterion
    KF1 = design_continuous2(10, 0, vague, criterion = crit_cont2(),
                             fixed_c = c(-10, -1), method = method,
                             nMC = nMC),
    # Fixed control, predictive criterion, 2 degrees of freedom
    KF2 = design_continuous2(4, 0, vague,
                             criterion = criterion_predictive(
                               c(0, 0), m_t = 20, gamma_go = 0.5,
                               gamma_nogo = 0.2
                             ),
                             fixed_c = c(1, 0.5), method = method, nMC = nMC)
  )
}

# Observed data of the reference cases
ref_data_cont2 <- list(
  K1 = list(t = data_continuous2(12, c(18, 2.5), cov2(60, 5, 0.4)),
            c = data_continuous2(12, c(-10, -1), cov2(70, 6, 0.2))),
  K2 = list(t = data_continuous2(30, c(5, 2), cov2(80, 6, 0.4)),
            c = data_continuous2(30, c(-10, -1), cov2(75, 6.5, 0.3))),
  K3 = list(t = data_continuous2(12, c(2.5, 1), cov2(5, 3, 0.3)),
            c = data_continuous2(12, c(-0.8, -1.2), cov2(4.5, 3.2, 0.1))),
  K4 = list(t = data_continuous2(15, c(4, 1.5), cov2(30, 3, 0.5)), c = NULL),
  K5 = list(t = data_continuous2(12, c(3, 1), cov2(75, 5.5, 0.4)), c = NULL),
  K6 = list(t = data_continuous2(15, c(7, 2), cov2(10, 2, -0.3)), c = NULL),
  KF1 = list(t = data_continuous2(10, c(5, 2),
                                  matrix(c(6400, 190, 190, 36), 2L)),
             c = NULL),
  KF2 = list(t = data_continuous2(4, c(2, 1), matrix(c(4, 1, 1, 2), 2L)),
             c = NULL)
)

# Scenarios of the operating characteristics (SCEN of the Python reference)
scen_cont2 <- function(name) {
  conc <- data.frame(mu_t1 = c(-10, 0, 10), mu_t2 = c(-1, 1, 2), sd_t1 = 70,
                     sd_t2 = 6, rho_t = c(0, 0.4, 0.8), mu_c1 = -10,
                     mu_c2 = -1, sd_c1 = 70, sd_c2 = 6, rho_c = c(0, 0.4, 0.8))
  switch(
    name,
    K1 = conc, K2 = conc,
    K3 = data.frame(mu_t1 = c(-0.5, 2, 4), mu_t2 = c(-1.5, 0.5, 1.5),
                    sd_t1 = 5, sd_t2 = 3, rho_t = 0.3, mu_c1 = -0.5,
                    mu_c2 = -1.5, sd_c1 = 5, sd_c2 = 3, rho_c = 0.3),
    K4 = data.frame(mu_t1 = c(-10, 0, 10), mu_t2 = c(-1, 1, 3), sd_t1 = 30,
                    sd_t2 = 3, rho_t = 0.5),
    K5 = data.frame(mu_t1 = c(-10, 5, 20), mu_t2 = c(-1, 1.5, 3),
                    sd_t1 = 75, sd_t2 = 5.5, rho_t = 0.4),
    K6 = data.frame(mu_t1 = c(0, 5, 10), mu_t2 = c(0, 1, 2), sd_t1 = 10,
                    sd_t2 = 2, rho_t = -0.3)
  )
}

# Designs with the control variate (approach = "control_variate"), built
# from the designs above with qdm_computation()
cv_design_cont2 <- function(name, method = "MM", nMC = 10000L) {
  ref_design_cont2(name, method, nMC) |>
    qdm_computation(method = method, nMC = nMC,
                    approach = "control_variate") |>
    qdm_build()
}

# Designs and scenarios of Python_reference/ref_cv_continuous2.py: K5or is
# K5 with rule = "or"; KF1 and KF2 use the scenarios of K4 and K6
cv_ref_design <- function(name) {
  if (name != "K5or") {
    return(ref_design_cont2(name))
  }
  design_continuous2(
    12, 0, prior_niw(c(0, 1), 0.1, 4, lambda_cs2), prior_vague(),
    crit_cont2(c(0.6, 0.5), c(0.5, 0.6), rule = "or"),
    external_c = borrow(data_continuous2(20, c(-10, -1), cov2(70, 5, 0.3)),
                        0.5)
  )
}

cv_ref_scen <- function(name) {
  scen_cont2(switch(name, K5or = "K5", KF1 = "K4", KF2 = "K6", name))
}

# P(Go met), P(NoGo met) and P(both) of the control variate under each
# scenario (cv_grid_continuous2() and cv_prob_continuous2())
cv_e0 <- function(des, sc) {
  crit <- des$criterion
  sets <- region_sets(crit)
  t(vapply(seq_len(nrow(sc)), function(j) {
    cv <- list(grids = list(cv_grid_continuous2(des, sc[j, , drop = FALSE],
                                                c(sets$go, sets$nogo))))
    cv_prob_continuous2(cv, 1L, crit$gamma_go, crit$gamma_nogo,
                        crit$rule)[1L, ]
  }, numeric(3)))
}

# References of Python_reference/ref_cv_continuous2.py (independent
# expectations, moment matching and integration over the standard normal
# distribution of z, checked by simulation): P(Go met), P(NoGo met) and
# P(both) of the control variate under the three scenarios of each design
ref_e0_cont2 <- list(
  K1 = rbind(
    c(0.0281505931498515, 0.487962121187381, 0),
    c(0.226431938208341, 0.32011104412242, 0),
    c(0.500320863297021, 0.303656171906309, 0)
  ),
  K2 = rbind(
    c(0.0448614220856043, 0.644904994239848, 0),
    c(0.445929614791544, 0.299309257563724, 0),
    c(0.7820657873137, 0.200335720353886, 0.0180490971043176)
  ),
  K3 = rbind(
    c(0.00921199836798508, 0.509961665209245, 0),
    c(0.316461437422585, 0.027352004867793, 0),
    c(0.765421452709489, 0.000923947675589456, 0)
  ),
  K4 = rbind(
    c(0.0280826353601056, 0.866983260483131, 0),
    c(0.550596366415317, 0.139436025496092, 0),
    c(0.954667624235722, 0.000235823263200618, 0)
  ),
  K5 = rbind(
    c(0.0451391722119153, 0.414916334130301, 0),
    c(0.334141357795311, 0.0557562258776758, 0),
    c(0.659585018476336, 0.00519317107657542, 0)
  ),
  K5or = rbind(
    c(0.257199419582831, 0.772426648082094, 0.105107981604056),
    c(0.727942991620805, 0.357446184744019, 0.159136120223262),
    c(0.941149181108727, 0.129976000107768, 0.0948746631531533)
  ),
  K6 = rbind(
    c(1.24567842332439e-13, 0.480061734302641, 0),
    c(2.25498066987356e-05, 0.000598836634844707, 0),
    c(0.189409210470738, 4.67684356806952e-11, 0)
  ),
  KF1 = rbind(
    c(0.005222060613377, 0.786439557661153, 0),
    c(0.253299031655059, 0.163385207632663, 0),
    c(0.822058637160962, 0.00157734244221412, 0)
  ),
  KF2 = rbind(
    c(0.00790222805584401, 0.630615323533198, 0),
    c(0.212587135480285, 0.0988587397705092, 0),
    c(0.772530555962233, 0.00164246654558853, 0)
  )
)

# References of Python_reference/ref_cv_continuous2.py (mean m and covariance
# matrix C of the location difference, location of a control without data,
# and moment-matching probabilities of the sets of regions at the grid nodes
# (33, 33), (20, 45) and (50, 10), for each function in turn). The moment
# matching of the package agrees with that of Python to within 1e-13 on
# these grids (Python_reference/cpp_harness/check_cv_continuous2.py).
ref_grid_cont2 <- list(
  K1 = list(
    scenario = 2L,
    m = c(10, 2),
    C = c(816.666666666666, 28, 6),
    loc_c = c(0, 0),
    grid = c(0.315494940217227, 0.00957563055335675, 0.00581405684291281,
             0.21749566633652, 0.0727788368814568, 0.00133045724947546)
  ),
  K2 = list(
    scenario = 3L,
    m = c(19.9667774086379, 2.99667774086379),
    C = c(324.499729583559, 22.2514100285869, 2.38407964592002),
    loc_c = c(0, 0),
    grid = c(0.638804016537984, 0.0109400657927977, 0.731471434711612,
             0.0722802560264505, 0.271431168925807, 8.32899056882647e-06)
  ),
  K3 = list(
    scenario = 2L,
    m = c(2.49990062111801, 2.12851552795031),
    C = c(1.89991863339628, 0.34198535401133, 0.68397070802266),
    loc_c = c(0, 0),
    grid = c(0.513959509669238, 0.0351257920153158, 0.0330587849224763,
             0.106422686106425, 0.0226212261866471, 0.00190954417378647)
  ),
  K4 = list(
    scenario = 1L,
    m = c(-3.5527136788005e-15, 0),
    C = c(60, 3, 0.6),
    loc_c = c(-10, -1),
    grid = c(0.105903061055536, 0.0103466418997517, 0.0181693597107113,
             0.561030683020302, 0.596679871657474, 0.0421799010910186)
  ),
  K5 = list(
    scenario = 2L,
    m = c(14.9586776859504, 2.49586776859504),
    C = c(461.034082371423, 13.5236664162284, 2.47933884297521),
    loc_c = c(-10, -1),
    grid = c(0.560464891144837, 0.0515063313477243, 0.989952945210115,
             0.583443438296132, 0.85020346055843, 0.0388704699042105,
             0.380133149169874, 0.932935889839394, 0.00746759108558961,
             0.263989869845535, 0.077076695798936, 0.919019762255488)
  ),
  K5or = list(
    scenario = 1L,
    m = c(0.0826446280991746, 0.0165289256198344),
    C = c(461.034082371423, 13.5236664162284, 2.47933884297521),
    loc_c = c(-10, -1),
    grid = c(0.380617263556144, 0.022517620761231, 0.976092270700093,
             0.20280229423662, 0.502318275935625, 0.00528285452325061,
             0.559963386942381, 0.970084329114037, 0.0179279887896078,
             0.661562895371149, 0.33380397540776, 0.987972634505257)
  ),
  K6 = list(
    scenario = 3L,
    m = c(10, 2),
    C = c(6.66666666666667, -0.4, 0.266666666666667),
    loc_c = c(0, 0),
    grid = c(0.622979290934173, 0.335524388247612, 0.0431495825279073,
             0.0201084784067056, 0.00493918941629014, 0.00784226907095151)
  ),
  KF1 = list(
    scenario = 1L,
    m = c(-3.5527136788005e-15, 1.11022302462516e-16),
    C = c(90, 4.5, 0.9),
    loc_c = c(-10, -1),
    grid = c(0.0245296061945515, 0.00229925656473606, 0.00122558167186493,
             0.617280264100159, 0.572581713590018, 0.00840071054648319)
  ),
  KF2 = list(
    scenario = 2L,
    m = c(4, 0.5),
    C = c(25, -1.5, 1),
    loc_c = c(1, 0.5),
    grid = c(0.403666870347421, 0.109105982416621, 0.0180928368036116,
             0.0819979000165621, 0.0268809107122948, 0.0289561614457497)
  )
)
