// Posterior probabilities of unions of the nine regions of two binary
// endpoints (Yamaguchi et al., submitted, Table 1) by Monte Carlo simulation,
// for many pairs of treatment and control posterior distributions at once.
//
// The joint response probabilities of each group have a Dirichlet posterior
// distribution with parameters (a_00, a_01, a_10, a_11). In each of nMC
// iterations, one draw is made from every treatment and every control
// posterior distribution (as normalized Gamma variables, using the random
// number generator of R), and the marginal response rates
// pi_1 = p_10 + p_11 and pi_2 = p_01 + p_11 are computed. Every requested
// pair of treatment and control distributions is then classified into one of
// the nine regions of theta_k = pi_tk - pi_ck (k = 1, 2), so all pairs share
// the same draws. The region of a pair is 3 c_1 + c_2 (0-based), where c_k is
// 0 if theta_k > TV_k, 1 if MAV_k < theta_k <= TV_k and 2 if
// theta_k <= MAV_k.
//
// The draws are stored for blocks of iterations and every pair is then
// classified for the whole block, so that its counts stay in local variables;
// the draws and the counts are the same as when the pairs are classified
// after each iteration.
//
// With a fixed control (no control distributions), the marginal response
// rates of the control group are the fixed values, and only the treatment
// distributions are drawn.
//
// With the exact probabilities of the three bands of each endpoint (band1
// and band2, given for each pair by row1 and row2), the counts of the nine
// regions of each pair are raked to them: the 3 x 3 table of the counts
// (rows: bands of endpoint 1, columns: bands of endpoint 2) plus
// kRakeAdd r_i c_j is divided by nMC + kRakeAdd and fitted to the row
// probabilities r and the column probabilities c by iterative proportional
// fitting, and the probability of a union is the sum of its fitted cells.
// The added counts, a fraction kRakeAdd / (nMC + kRakeAdd) of the draws,
// make every cell with r_i c_j > 0 positive, so the fit exists even when the
// zero cells of the counts would not allow it.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

// Marginal response rates of one Dirichlet draw with parameters a[0..3] in
// the cell order 00, 01, 10, 11.
inline void draw_margins(const double *a, double &pi1, double &pi2) {
  double g[4];
  double total = 0.0;
  for (int k = 0; k < 4; ++k) {
    g[k] = R::rgamma(a[k], 1.0);
    total += g[k];
  }
  pi1 = (g[2] + g[3]) / total;
  pi2 = (g[1] + g[3]) / total;
}

// Band of theta: 0 if theta > tv, 1 if mav < theta <= tv and 2 if
// theta <= mav (tv > mav, as required by criterion_posterior()), computed
// without branches.
inline int band(double theta, double tv, double mav) {
  return 2 - static_cast<int>(theta > mav) - static_cast<int>(theta > tv);
}

// Raking: counts added to each cell (in units of draws, times r_i c_j), the
// tolerance on the row sums and the largest number of iterations.
const double kRakeAdd = 0.5;
const double kRakeTol = 1e-12;
const int kRakeMaxIter = 100000;

// Rakes the 3 x 3 table of counts count[0..8] (row-major, total n) to the
// row probabilities r_in and the column probabilities c_in, which are first
// divided by their sums; the fitted table is written to p[0..8]. Rows and
// columns are scaled in turn until the row sums differ from r by less than
// kRakeTol (the column sums then equal c).
void rake_table(const double *count, double n, const double *r_in,
                const double *c_in, double *p) {
  double r[3];
  double c[3];
  const double sr = r_in[0] + r_in[1] + r_in[2];
  const double sc = c_in[0] + c_in[1] + c_in[2];
  for (int k = 0; k < 3; ++k) {
    r[k] = r_in[k] / sr;
    c[k] = c_in[k] / sc;
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      p[3 * i + j] = (count[3 * i + j] + kRakeAdd * r[i] * c[j]) /
        (n + kRakeAdd);
    }
  }
  for (int it = 0; it < kRakeMaxIter; ++it) {
    for (int i = 0; i < 3; ++i) {
      const double s = p[3 * i] + p[3 * i + 1] + p[3 * i + 2];
      const double f = s > 0.0 ? r[i] / s : 0.0;
      for (int j = 0; j < 3; ++j) {
        p[3 * i + j] *= f;
      }
    }
    for (int j = 0; j < 3; ++j) {
      const double s = p[j] + p[3 + j] + p[6 + j];
      const double f = s > 0.0 ? c[j] / s : 0.0;
      for (int i = 0; i < 3; ++i) {
        p[3 * i + j] *= f;
      }
    }
    double err = 0.0;
    for (int i = 0; i < 3; ++i) {
      err = std::max(err, std::fabs(p[3 * i] + p[3 * i + 1] + p[3 * i + 2] -
                                    r[i]));
    }
    if (err < kRakeTol) {
      break;
    }
  }
}

}  // namespace

// alpha_t, alpha_c: Dirichlet parameters, one row per distribution.
// pair_t, pair_c: 0-based row indices of the pairs to evaluate.
// tv, mav: thresholds of the two endpoints.
// masks: one integer per union of regions; bit r (0 to 8) is set if region
//   r + 1 belongs to the union.
// value_c: marginal response rates of a fixed control, used when alpha_c has
//   no rows (pair_c is then not used).
// band1, band2: exact probabilities of the bands (above the TV, between the
//   MAV and the TV, at most the MAV) of endpoints 1 and 2, one row per
//   distinct pair of marginal distributions; with no rows, the counts are
//   not raked.
// row1, row2: 0-based rows of band1 and band2 of each pair.
// Returns the estimated probabilities, one row per pair and one column per
// union.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_post_regions_binary2(Rcpp::NumericMatrix alpha_t,
                                             Rcpp::NumericMatrix alpha_c,
                                             Rcpp::IntegerVector pair_t,
                                             Rcpp::IntegerVector pair_c,
                                             Rcpp::NumericVector tv,
                                             Rcpp::NumericVector mav,
                                             Rcpp::IntegerVector masks,
                                             int nMC,
                                             Rcpp::NumericVector value_c,
                                             Rcpp::NumericMatrix band1,
                                             Rcpp::NumericMatrix band2,
                                             Rcpp::IntegerVector row1,
                                             Rcpp::IntegerVector row2) {
  const int n_t = alpha_t.nrow();
  const int n_c = alpha_c.nrow();
  const bool fixed = n_c == 0;
  const double vc1 = fixed ? value_c[0] : 0.0;
  const double vc2 = fixed ? value_c[1] : 0.0;
  const int n_pair = static_cast<int>(pair_t.size());
  const int n_mask = static_cast<int>(masks.size());
  const bool rake = band1.nrow() > 0;
  // Columns of the counts: the unions, or the nine regions to be raked
  const int n_col = rake ? 9 : n_mask;
  // Parameters stored row by row for fast access
  std::vector<double> a_t(4 * static_cast<std::size_t>(n_t));
  std::vector<double> a_c(4 * static_cast<std::size_t>(n_c));
  for (int i = 0; i < n_t; ++i) {
    for (int k = 0; k < 4; ++k) {
      a_t[4 * static_cast<std::size_t>(i) + k] = alpha_t(i, k);
    }
  }
  for (int j = 0; j < n_c; ++j) {
    for (int k = 0; k < 4; ++k) {
      a_c[4 * static_cast<std::size_t>(j) + k] = alpha_c(j, k);
    }
  }
  // For each region, the columns of the counts that contain it: the unions
  // that contain it, or the region itself
  std::vector<std::vector<int> > in_mask(9);
  for (int r = 0; r < 9; ++r) {
    if (rake) {
      in_mask[r].push_back(r);
      continue;
    }
    for (int m = 0; m < n_mask; ++m) {
      if ((masks[m] >> r) & 1) {
        in_mask[r].push_back(m);
      }
    }
  }
  // Margins of the draws of a block of iterations, stored by distribution
  // (row i holds the draws of distribution i in the iterations of the block)
  const int block = 64;
  std::vector<double> pt1(static_cast<std::size_t>(n_t) * block);
  std::vector<double> pt2(static_cast<std::size_t>(n_t) * block);
  std::vector<double> pc1(static_cast<std::size_t>(n_c) * block);
  std::vector<double> pc2(static_cast<std::size_t>(n_c) * block);
  // Counts by pair (row) and union or region (column)
  std::vector<int> count(static_cast<std::size_t>(n_pair) * n_col, 0);
  const double tv1 = tv[0];
  const double tv2 = tv[1];
  const double mav1 = mav[0];
  const double mav2 = mav[1];
  for (int u0 = 0; u0 < nMC; u0 += block) {
    const int nb = std::min(block, nMC - u0);
    // Same order of draws as one iteration at a time: all treatment, then
    // all control distributions
    for (int b = 0; b < nb; ++b) {
      for (int i = 0; i < n_t; ++i) {
        const std::size_t k = static_cast<std::size_t>(i) * block + b;
        draw_margins(&a_t[4 * static_cast<std::size_t>(i)], pt1[k], pt2[k]);
      }
      for (int j = 0; j < n_c; ++j) {
        const std::size_t k = static_cast<std::size_t>(j) * block + b;
        draw_margins(&a_c[4 * static_cast<std::size_t>(j)], pc1[k], pc2[k]);
      }
    }
    for (int p = 0; p < n_pair; ++p) {
      const std::size_t i = static_cast<std::size_t>(pair_t[p]) * block;
      int hist[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      if (fixed) {
        for (int b = 0; b < nb; ++b) {
          ++hist[3 * band(pt1[i + b] - vc1, tv1, mav1) +
                 band(pt2[i + b] - vc2, tv2, mav2)];
        }
      } else {
        const std::size_t j = static_cast<std::size_t>(pair_c[p]) * block;
        for (int b = 0; b < nb; ++b) {
          ++hist[3 * band(pt1[i + b] - pc1[j + b], tv1, mav1) +
                 band(pt2[i + b] - pc2[j + b], tv2, mav2)];
        }
      }
      int *cnt = &count[static_cast<std::size_t>(p) * n_col];
      for (int r = 0; r < 9; ++r) {
        const std::vector<int> &ms = in_mask[r];
        for (std::size_t q = 0; q < ms.size(); ++q) {
          cnt[ms[q]] += hist[r];
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }
  Rcpp::NumericMatrix out(n_pair, n_mask);
  if (!rake) {
    for (int m = 0; m < n_mask; ++m) {
      for (int p = 0; p < n_pair; ++p) {
        out(p, m) = static_cast<double>(
          count[static_cast<std::size_t>(p) * n_mask + m]) / nMC;
      }
    }
    return out;
  }
  // Band probabilities stored row by row
  std::vector<double> b1(3 * static_cast<std::size_t>(band1.nrow()));
  std::vector<double> b2(3 * static_cast<std::size_t>(band2.nrow()));
  for (int k = 0; k < band1.nrow(); ++k) {
    for (int j = 0; j < 3; ++j) {
      b1[3 * static_cast<std::size_t>(k) + j] = band1(k, j);
    }
  }
  for (int k = 0; k < band2.nrow(); ++k) {
    for (int j = 0; j < 3; ++j) {
      b2[3 * static_cast<std::size_t>(k) + j] = band2(k, j);
    }
  }
  for (int p = 0; p < n_pair; ++p) {
    const int *cnt = &count[static_cast<std::size_t>(p) * 9];
    double c9[9];
    double fit[9];
    for (int r = 0; r < 9; ++r) {
      c9[r] = static_cast<double>(cnt[r]);
    }
    rake_table(c9, static_cast<double>(nMC),
               &b1[3 * static_cast<std::size_t>(row1[p])],
               &b2[3 * static_cast<std::size_t>(row2[p])], fit);
    for (int m = 0; m < n_mask; ++m) {
      double s = 0.0;
      for (int r = 0; r < 9; ++r) {
        if ((masks[m] >> r) & 1) {
          s += fit[r];
        }
      }
      out(p, m) = s;
    }
    if (p % 10000 == 9999) {
      Rcpp::checkUserInterrupt();
    }
  }
  return out;
}

// Raked 3 x 3 table, for the tests: counts (rows: bands of endpoint 1,
// columns: bands of endpoint 2) raked to the row probabilities r and the
// column probabilities c, as for each pair of cpp_post_regions_binary2(),
// with nMC the sum of the counts.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_rake_binary2(Rcpp::NumericMatrix counts,
                                     Rcpp::NumericVector r,
                                     Rcpp::NumericVector c) {
  double c9[9];
  double fit[9];
  double n = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      c9[3 * i + j] = counts(i, j);
      n += counts(i, j);
    }
  }
  const double rr[3] = {r[0], r[1], r[2]};
  const double cc[3] = {c[0], c[1], c[2]};
  rake_table(c9, n, rr, cc, fit);
  Rcpp::NumericMatrix out(3, 3);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      out(i, j) = fit[3 * i + j];
    }
  }
  return out;
}
