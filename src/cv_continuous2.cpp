// Expected decisions of the control variate of two continuous endpoints
// (approach = "control_variate" of design_continuous2()).
//
// For one scenario, the difference of the locations of the distributions of
// the treatment and control means is normal, loc = m + L z with z ~ N(0, I)
// in two dimensions. With the scale matrices of the distributions fixed at
// their expected values, the probability of each set of regions is a
// function of loc only; it is computed in R on a K x K grid of z over
// [-zmax, zmax]^2 and interpolated bilinearly (clamped outside the grid).
// The decisions of the control variate are the criteria met by these
// interpolated probabilities, and this file computes their probabilities
// under z ~ N(0, I) exactly up to the error of Gauss-Legendre quadrature on
// smooth pieces:
// - within a column of the grid (z1 between two grid values), the
//   interpolated probability is linear in z1 at each grid value of z2 and
//   linear in z2 between them, so for fixed z1 the set of z2 that meets a
//   threshold is a union of intervals whose ends are found in closed form;
// - the ends change smoothly with z1 except where the value at a grid row
//   crosses the threshold, and the probability of an intersection or a
//   union of sets is smooth except where an end of one set meets an end of
//   another (both between the same two grid rows; the root of a quadratic
//   in z1). Each column is split at these points, found in closed form,
//   and the pieces are integrated over z1 with the standard normal density
//   by Gauss-Legendre quadrature, the inner probability being a sum of
//   normal probabilities;
// - beyond the grid in z1, the values are those of the first or last grid
//   column (clamping), so the tails add the normal tail probability times
//   the probability of the set at the boundary.
// The criteria are one threshold on one probability (rule = "joint") or
// thresholds on two probabilities combined with AND or OR (rules "and" and
// "or"); the probabilities of meeting the Go criterion, the NoGo criterion
// and both are returned.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace {

// Positive nodes and weights of the 8-point Gauss-Legendre rule on [-1, 1]
const double kGL8x[4] = {0.18343464249564980, 0.52553240991632899,
                         0.79666647741362674, 0.96028985649753623};
const double kGL8w[4] = {0.36268378337836198, 0.31370664587788729,
                         0.22238103445337447, 0.10122853629037626};

typedef std::vector<std::pair<double, double> > IntervalSet;

// Probability of a union of disjoint intervals under N(0, 1)
double set_prob(const IntervalSet &s) {
  double total = 0.0;
  for (std::size_t i = 0; i < s.size(); ++i) {
    total += R::pnorm(s[i].second, 0.0, 1.0, 1, 0) -
      R::pnorm(s[i].first, 0.0, 1.0, 1, 0);
  }
  return total;
}

IntervalSet intersect_sets(const IntervalSet &a, const IntervalSet &b) {
  IntervalSet out;
  std::size_t i = 0;
  std::size_t j = 0;
  while (i < a.size() && j < b.size()) {
    const double lo = std::max(a[i].first, b[j].first);
    const double hi = std::min(a[i].second, b[j].second);
    if (lo < hi) {
      out.push_back(std::make_pair(lo, hi));
    }
    if (a[i].second < b[j].second) {
      ++i;
    } else {
      ++j;
    }
  }
  return out;
}

IntervalSet union_sets(const IntervalSet &a, const IntervalSet &b) {
  IntervalSet all(a);
  all.insert(all.end(), b.begin(), b.end());
  std::sort(all.begin(), all.end());
  IntervalSet out;
  for (std::size_t i = 0; i < all.size(); ++i) {
    if (!out.empty() && all[i].first <= out.back().second) {
      out.back().second = std::max(out.back().second, all[i].second);
    } else {
      out.push_back(all[i]);
    }
  }
  return out;
}

// Grid of one probability: g[i + j K] at z1 = zg[i], z2 = zg[j]
struct Grid {
  const double *g;
  int K;
  double z0;
  double h;
};

// Set of z2 where the interpolated probability at z1 = zg[k] + s h is at
// least the threshold a
IntervalSet level_set(const Grid &gr, int k, double s, double a) {
  IntervalSet out;
  const int K = gr.K;
  double prev = (1.0 - s) * gr.g[k] + s * gr.g[k + 1] - a;
  bool inside = prev >= 0.0;
  double lo = -R_PosInf;
  for (int j = 1; j < K; ++j) {
    const double cur = (1.0 - s) * gr.g[k + j * K] +
      s * gr.g[k + 1 + j * K] - a;
    const bool in_cur = cur >= 0.0;
    if (in_cur != inside) {
      const double x = gr.z0 + gr.h * (j - 1 + prev / (prev - cur));
      if (inside) {
        out.push_back(std::make_pair(lo, x));
      } else {
        lo = x;
      }
      inside = in_cur;
    }
    prev = cur;
  }
  if (inside) {
    out.push_back(std::make_pair(lo, R_PosInf));
  }
  return out;
}

// Criterion: one or two probabilities with thresholds, combined by
// op (0: one probability, 1: AND, 2: OR)
struct Criterion {
  std::vector<Grid> grids;
  std::vector<double> levels;
  int op;
};

IntervalSet criterion_set(const Criterion &c, int k, double s) {
  IntervalSet out = level_set(c.grids[0], k, s, c.levels[0]);
  for (std::size_t f = 1; f < c.grids.size(); ++f) {
    const IntervalSet other = level_set(c.grids[f], k, s, c.levels[f]);
    out = c.op == 2 ? union_sets(out, other) : intersect_sets(out, other);
  }
  return out;
}

// Points of column k (0 < s < 1) where the value at a grid row crosses the
// threshold
void add_breaks(const Criterion &c, int k, std::vector<double> &brk) {
  for (std::size_t f = 0; f < c.grids.size(); ++f) {
    const Grid &gr = c.grids[f];
    for (int j = 0; j < gr.K; ++j) {
      const double a = gr.g[k + j * gr.K] - c.levels[f];
      const double b = gr.g[k + 1 + j * gr.K] - c.levels[f];
      if ((a >= 0.0) != (b >= 0.0)) {
        const double s = a / (a - b);
        if (s > 0.0 && s < 1.0) {
          brk.push_back(s);
        }
      }
    }
  }
}

// Points of column k (0 < s < 1) where an end of the set of one probability
// meets an end of the set of another, between grid rows j and j + 1. With
// the values v at the two rows and the threshold a of each probability
// (linear in s), the ends are at the fractions (a - v_j) / (v_{j+1} - v_j)
// of the rows' distance, and they are equal at the roots of a quadratic.
void add_meeting(const Grid &g1, double a1, const Grid &g2, double a2, int k,
                 std::vector<double> &brk) {
  const int K = g1.K;
  for (int j = 0; j + 1 < K; ++j) {
    const double p0 = g1.g[k + j * K];
    const double p1 = g1.g[k + 1 + j * K] - p0;
    const double q0 = g1.g[k + (j + 1) * K];
    const double q1 = g1.g[k + 1 + (j + 1) * K] - q0;
    const double r0 = g2.g[k + j * K];
    const double r1 = g2.g[k + 1 + j * K] - r0;
    const double u0 = g2.g[k + (j + 1) * K];
    const double u1 = g2.g[k + 1 + (j + 1) * K] - u0;
    // Both values must cross their thresholds between the rows somewhere
    // in the column
    const bool cross1 =
      std::min(std::min(p0, p0 + p1), std::min(q0, q0 + q1)) <= a1 &&
      std::max(std::max(p0, p0 + p1), std::max(q0, q0 + q1)) >= a1;
    const bool cross2 =
      std::min(std::min(r0, r0 + r1), std::min(u0, u0 + u1)) <= a2 &&
      std::max(std::max(r0, r0 + r1), std::max(u0, u0 + u1)) >= a2;
    if (!cross1 || !cross2) {
      continue;
    }
    // (a1 - v_j)(w_{j+1} - w_j) - (a2 - w_j)(v_{j+1} - v_j) = 0
    const double al = a1 - p0;
    const double be = -p1;
    const double ga = u0 - r0;
    const double de = u1 - r1;
    const double ep = a2 - r0;
    const double ze = -r1;
    const double et = q0 - p0;
    const double th = q1 - p1;
    const double c0 = al * ga - ep * et;
    const double c1 = al * de + be * ga - ep * th - ze * et;
    const double c2 = be * de - ze * th;
    double roots[2];
    int n_roots = 0;
    const double scale = std::fabs(c0) + std::fabs(c1) + std::fabs(c2);
    if (scale == 0.0) {
      continue;
    }
    if (std::fabs(c2) <= 1e-14 * scale) {
      if (c1 != 0.0) {
        roots[n_roots++] = -c0 / c1;
      }
    } else {
      const double disc = c1 * c1 - 4.0 * c2 * c0;
      if (disc >= 0.0) {
        const double q = -0.5 * (c1 + (c1 >= 0.0 ? 1.0 : -1.0) *
                                 std::sqrt(disc));
        roots[n_roots++] = q / c2;
        if (q != 0.0) {
          roots[n_roots++] = c0 / q;
        }
      }
    }
    for (int i = 0; i < n_roots; ++i) {
      const double s = roots[i];
      if (s > 0.0 && s < 1.0) {
        brk.push_back(s);
      }
    }
  }
}

// All the points of add_meeting() for the probabilities of the two criteria
void add_meetings(const Criterion &go, const Criterion &nogo, int k,
                  std::vector<double> &brk) {
  std::vector<const Grid *> gs;
  std::vector<double> as;
  for (std::size_t f = 0; f < go.grids.size(); ++f) {
    gs.push_back(&go.grids[f]);
    as.push_back(go.levels[f]);
  }
  for (std::size_t f = 0; f < nogo.grids.size(); ++f) {
    gs.push_back(&nogo.grids[f]);
    as.push_back(nogo.levels[f]);
  }
  for (std::size_t f1 = 0; f1 < gs.size(); ++f1) {
    for (std::size_t f2 = f1 + 1; f2 < gs.size(); ++f2) {
      // The ends of the sets of one probability never meet
      if (gs[f1]->g != gs[f2]->g) {
        add_meeting(*gs[f1], as[f1], *gs[f2], as[f2], k, brk);
      }
    }
  }
}

// Probabilities of meeting the Go criterion, the NoGo criterion and both at
// one column position; added to acc with weight w
void add_point(const Criterion &go, const Criterion &nogo, int k, double s,
               double w, double acc[3]) {
  const IntervalSet sg = criterion_set(go, k, s);
  const IntervalSet sn = criterion_set(nogo, k, s);
  acc[0] += w * set_prob(sg);
  acc[1] += w * set_prob(sn);
  acc[2] += w * set_prob(intersect_sets(sg, sn));
}

}  // namespace

// grid: probabilities on the grid, an array K x K x (number of
//   probabilities) (z1 varies fastest, then z2).
// K, zmax: the grid is K equally spaced values from -zmax to zmax in each
//   dimension.
// fun_go, fun_nogo: indices (from 0) of the probabilities of the Go and NoGo
//   criteria (one, or two for rule = "and" or "or").
// op: 0 (one probability), 1 (AND) or 2 (OR), for both criteria.
// level_go, level_nogo: thresholds, one row per pair of criteria and one
//   column per probability of the criterion.
// Returns one row per pair and the columns P(Go criterion met),
// P(NoGo criterion met) and P(both met).
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_cv_prob_continuous2(Rcpp::NumericVector grid, int K,
                                            double zmax,
                                            Rcpp::IntegerVector fun_go,
                                            Rcpp::IntegerVector fun_nogo,
                                            int op,
                                            Rcpp::NumericMatrix level_go,
                                            Rcpp::NumericMatrix level_nogo) {
  const int n_pairs = level_go.nrow();
  const double h = 2.0 * zmax / (K - 1);
  const double *base = &grid[0];
  Rcpp::NumericMatrix out(n_pairs, 3);
  for (int p = 0; p < n_pairs; ++p) {
    Criterion go;
    Criterion nogo;
    go.op = op;
    nogo.op = op;
    for (int f = 0; f < fun_go.size(); ++f) {
      Grid gr = {base + static_cast<std::size_t>(fun_go[f]) * K * K, K, -zmax,
                 h};
      go.grids.push_back(gr);
      go.levels.push_back(level_go(p, f));
    }
    for (int f = 0; f < fun_nogo.size(); ++f) {
      Grid gr = {base + static_cast<std::size_t>(fun_nogo[f]) * K * K, K,
                 -zmax, h};
      nogo.grids.push_back(gr);
      nogo.levels.push_back(level_nogo(p, f));
    }
    double acc[3] = {0.0, 0.0, 0.0};
    // Tails beyond the grid in z1 (clamped values)
    const double tail = R::pnorm(-zmax, 0.0, 1.0, 1, 0);
    add_point(go, nogo, 0, 0.0, tail, acc);
    add_point(go, nogo, K - 2, 1.0, tail, acc);
    for (int k = 0; k + 1 < K; ++k) {
      std::vector<double> brk;
      brk.push_back(0.0);
      brk.push_back(1.0);
      add_breaks(go, k, brk);
      add_breaks(nogo, k, brk);
      add_meetings(go, nogo, k, brk);
      std::sort(brk.begin(), brk.end());
      for (std::size_t b = 0; b + 1 < brk.size(); ++b) {
        const double s0 = brk[b];
        const double s1 = brk[b + 1];
        if (s1 <= s0) {
          continue;
        }
        const double mid = 0.5 * (s0 + s1);
        const double half = 0.5 * (s1 - s0);
        for (int i = 0; i < 4; ++i) {
          for (int sign = -1; sign <= 1; sign += 2) {
            const double s = mid + sign * half * kGL8x[i];
            const double z1 = -zmax + h * (k + s);
            add_point(go, nogo, k, s,
                      kGL8w[i] * half * h * R::dnorm(z1, 0.0, 1.0, 0), acc);
          }
        }
      }
    }
    for (int c = 0; c < 3; ++c) {
      out(p, c) = std::min(1.0, std::max(0.0, acc[c]));
    }
    Rcpp::checkUserInterrupt();
  }
  return out;
}
