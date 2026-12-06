// Posterior predictive probabilities of a time-to-event endpoint computed by
// numerical integration (method = "NI" of design_tte()).
//
// The future study is analyzed with the plug-in estimates of the hazards,
// (a + d) / (b + E) for each group, and the predictive probability is
// P(future effect > q | D) = E[h(lambda) | D], where h(lambda) is the
// probability of the future criterion given the hazards. h is computed
// without simulation by the engine of oc_exact_tte.cpp (cpp_pred_tte_h()
// and cpp_pred_tte_table()) on a grid of w = log(lambda) refined in R
// (pred_tte_refine()), and interpolated by natural cubic splines. This file
// integrates the interpolated functions over the Gamma posterior
// distributions of the hazards:
// - without a control group in the future study (fixed control), or with a
//   control group whose hazard has a fixed posterior distribution (external
//   or hypothetical control), the predictive probability is the integral of
//   one function of w against the posterior density of w = log(lambda_t)
//   (cpp_pred_ni_grid()); with a control group, the function is
//   hbar(w) = P(future criterion | lambda_t = exp(w)), the control hazard
//   being integrated over its posterior distribution (cpp_pred_ni_hbar());
// - with a concurrent control group in the proof-of-concept study and an
//   analysis of the future study at a calendar time, the two groups of the
//   future study are independent given the hazards, and the hazards are
//   independent a posteriori, so the log plug-in hazard estimates U_t and
//   U_c of the future study are independent under the posterior predictive
//   distribution. Their distribution functions G_k(u) are integrals over
//   the posterior distributions of the tabulated F_k(u | lambda)
//   (cpp_pred_tte_table()), and the predictive probability is the
//   Stieltjes integral of P(U_t > log(q) + u) (hazard ratio) or
//   P(U_t < phi(u)) (difference of the milestone survival estimates)
//   against G_c (cpp_pred_ni_two()).
// The integrals over w use 8-point Gauss-Legendre rules on the cells of the
// grid, split into pieces no longer than a quarter of the local scale of
// the posterior density, over the range of the posterior distribution
// beyond which its tail probabilities are below 1e-14; outside the grid the
// functions are constant (the grid covers the range of the posterior
// distributions, and its ends are where the functions no longer change),
// and the tail probabilities beyond the grid are multiplied by the end
// values. The Stieltjes
// integral uses the derivative of the cubic spline of G_c and 4-point
// Gauss-Legendre rules on the cells of its grid of u.
//
// The estimate of a group is a / b exactly when no subject is enrolled at
// the analysis (probability atom = (1 - F_A(tau))^m, the same for all
// hazards). The tables hold the distribution functions without this point
// mass, which is added separately.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {

const double kInfP = std::numeric_limits<double>::infinity();

// ------------------------------------------------------------ splines
// Natural cubic splines through (x_i, y_ij) for the columns j of y, with
// the same knots: second derivatives m_ij. Outside [x_0, x_{n-1}] the
// splines are constant (the end values).
struct Spline {
  std::vector<double> x;
  int ncol;
  // y and m stored by knot: y[i * ncol + j]
  std::vector<double> y;
  std::vector<double> m;
};

void spline_fit(Spline &s) {
  const int n = static_cast<int>(s.x.size());
  const int nc = s.ncol;
  s.m.assign(static_cast<std::size_t>(n) * nc, 0.0);
  if (n < 3) {
    return;
  }
  // Tridiagonal system for m_1, ..., m_{n-2} (m_0 = m_{n-1} = 0): Thomas
  // algorithm, the matrix factored once for all columns
  std::vector<double> diag(n, 0.0);
  std::vector<double> c(n, 0.0);
  for (int i = 1; i < n - 1; ++i) {
    const double h0 = s.x[i] - s.x[i - 1];
    const double h1 = s.x[i + 1] - s.x[i];
    const double sub = i > 1 ? h0 : 0.0;
    diag[i] = 2.0 * (h0 + h1) - (i > 1 ? sub * c[i - 1] : 0.0);
    c[i] = h1 / diag[i];
  }
  std::vector<double> r(n, 0.0);
  for (int j = 0; j < nc; ++j) {
    for (int i = 1; i < n - 1; ++i) {
      const double h0 = s.x[i] - s.x[i - 1];
      const double h1 = s.x[i + 1] - s.x[i];
      const double rhs = 6.0 * ((s.y[(i + 1) * nc + j] - s.y[i * nc + j]) /
                                h1 -
                                (s.y[i * nc + j] - s.y[(i - 1) * nc + j]) /
                                h0);
      r[i] = (rhs - (i > 1 ? h0 * r[i - 1] : 0.0)) / diag[i];
    }
    double next = 0.0;
    for (int i = n - 2; i >= 1; --i) {
      const double v = r[i] - c[i] * next;
      s.m[i * nc + j] = v;
      next = v;
    }
  }
}

// Interval of x: i with x_i <= x < x_{i+1}, -1 below the knots and n - 1
// at or above the last knot
int spline_find(const Spline &s, double x) {
  const int n = static_cast<int>(s.x.size());
  if (x < s.x[0]) {
    return -1;
  }
  if (x >= s.x[n - 1]) {
    return n - 1;
  }
  return static_cast<int>(std::upper_bound(s.x.begin(), s.x.end(), x) -
                          s.x.begin()) - 1;
}

// Values of all columns at x in the interval i (0 <= i <= n - 2)
void spline_row_in(const Spline &s, int i, double x, double *out) {
  const int nc = s.ncol;
  const double h = s.x[i + 1] - s.x[i];
  const double a = (s.x[i + 1] - x) / h;
  const double b = 1.0 - a;
  const double ca = (a * a * a - a) * h * h / 6.0;
  const double cb = (b * b * b - b) * h * h / 6.0;
  for (int j = 0; j < nc; ++j) {
    out[j] = a * s.y[i * nc + j] + b * s.y[(i + 1) * nc + j] +
      ca * s.m[i * nc + j] + cb * s.m[(i + 1) * nc + j];
  }
}

// Values of all columns at x (out has ncol elements)
void spline_row(const Spline &s, double x, double *out) {
  const int n = static_cast<int>(s.x.size());
  const int nc = s.ncol;
  const int i = spline_find(s, x);
  if (i < 0 || i >= n - 1) {
    const int k = i < 0 ? 0 : n - 1;
    for (int j = 0; j < nc; ++j) {
      out[j] = s.y[k * nc + j];
    }
    return;
  }
  spline_row_in(s, i, x, out);
}

double spline_value(const Spline &s, double x) {
  double v;
  spline_row(s, x, &v);
  return v;
}

// Derivative of a one-column spline (0 outside the knots)
double spline_deriv(const Spline &s, double x) {
  const int n = static_cast<int>(s.x.size());
  const int i = spline_find(s, x);
  if (i < 0 || i >= n - 1) {
    return 0.0;
  }
  const double h = s.x[i + 1] - s.x[i];
  const double a = (s.x[i + 1] - x) / h;
  const double b = 1.0 - a;
  return (s.y[i + 1] - s.y[i]) / h +
    (-(3.0 * a * a - 1.0) * s.m[i] + (3.0 * b * b - 1.0) * s.m[i + 1]) *
    h / 6.0;
}

// Splines through the rows of an R matrix y (one row per knot x) or through
// the values of a vector
Spline make_spline(const Rcpp::NumericVector &x, const Rcpp::NumericMatrix &y) {
  Spline s;
  s.x.assign(x.begin(), x.end());
  s.ncol = y.ncol();
  const int n = static_cast<int>(s.x.size());
  s.y.resize(static_cast<std::size_t>(n) * s.ncol);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < s.ncol; ++j) {
      s.y[i * s.ncol + j] = y(i, j);
    }
  }
  spline_fit(s);
  return s;
}

Spline make_spline(const Rcpp::NumericVector &x, const Rcpp::NumericVector &y) {
  Spline s;
  s.x.assign(x.begin(), x.end());
  s.ncol = 1;
  s.y.assign(y.begin(), y.end());
  spline_fit(s);
  return s;
}

// ------------------------------------------------------ quadrature rules
// Gauss-Legendre rule with 4 points on [-1, 1]
const double kX4[4] = {-0.861136311594052575223946488892809,
                       -0.339981043584856264802665759103245,
                       0.339981043584856264802665759103245,
                       0.861136311594052575223946488892809};
const double kW4[4] = {0.347854845137453857373063949221999,
                       0.652145154862546142626936050778001,
                       0.652145154862546142626936050778001,
                       0.347854845137453857373063949221999};

// ------------------------------------- integrals over the posterior of w
// Posterior Gamma(shape, rate) of lambda: density of w = log(lambda)
double post_density(double w, double shape, double log_rate, double lgam) {
  const double lr = w + log_rate;
  return std::exp(shape * lr - std::exp(lr) - lgam);
}

const double kEps = 1e-14;

// Gauss-Legendre rule with 8 points on [-1, 1] (abscissae and weights of
// the positive half)
const double kX8[4] = {0.183434642495649804939476142360184,
                       0.525532409916328985817739049189246,
                       0.796666477413626739591553936475830,
                       0.960289856497536231683560868569473};
const double kW8[4] = {0.362683783378361982965150449277196,
                       0.313706645877887287337962201986601,
                       0.222381034453374470544355994426241,
                       0.101228536290376259152531354309962};

// Range [x_lo, x_hi] of X ~ Gamma(shape, 1) outside which both tail
// probabilities are below kEps, from bounds that need no quantile function
// (R's qgamma() is slow at such small probabilities): the Chernoff bounds
// P(X <= x) <= exp(c(x)) for x < shape and P(X >= x) <= exp(c(x)) for
// x > shape, c(x) = shape - x + shape log(x / shape), and
// P(X < x) <= x^shape / Gamma(shape + 1). The roots of c(x) = log(kEps)
// are found by Newton's method (c is concave, increasing below shape and
// decreasing above it, so the iterates move monotonically to the roots
// from the outside). The range contains that of the quantiles.
void gamma_range(double shape, double &x_lo, double &x_hi) {
  const double le = std::log(kEps);
  auto f = [&](double x) {
    return shape - x + shape * std::log(x / shape) - le;
  };
  auto newton = [&](double x) {
    for (int it = 0; it < 100; ++it) {
      const double step = f(x) / (shape / x - 1.0);
      x -= step;
      if (std::fabs(step) <= 1e-12 * x) {
        break;
      }
    }
    return x;
  };
  double x = shape - 2.0 * le + 4.0 * std::sqrt(-le * shape) + 10.0;
  while (f(x) > 0.0) {
    x *= 2.0;
  }
  x_hi = newton(x);
  // Lower end: the larger of the two bounds
  x_lo = std::exp((le + R::lgammafn(shape + 1.0)) / shape);
  x = 0.5 * shape;
  while (f(x) > 0.0 && x > 1e-300) {
    x *= 0.5;
  }
  if (x > 1e-300) {
    x_lo = std::max(x_lo, newton(x));
  }
}

// Integral of the spline (all columns) against the posterior density of w:
// the tail probabilities beyond the knots times the end values, plus the
// integral over the knots within the range of the posterior distribution
// (gamma_range(); its tails beyond the range, below kEps, are omitted).
// The range is cut
// at the knots, within which the integrand is a cubic times the density,
// and at steps of at most 0.25 / sqrt(max(rate exp(w), shape)) (a quarter
// of the local scale of the density of w, whose log has second derivative
// -rate exp(w), taken at the right end of a piece where it is smallest),
// and each piece is integrated by the 8-point Gauss-Legendre rule. An
// interval between knots of at most half that step (the knots of the grid
// of h are often much closer than the scale of the density) is one piece
// integrated by the 4-point rule, which is exact for the cubic times a
// polynomial of degree 4 in place of the density.
void post_integral(const Spline &s, double shape, double rate,
                   std::vector<double> &out) {
  const int n = static_cast<int>(s.x.size());
  const int nc = s.ncol;
  out.assign(nc, 0.0);
  const double scale = 1.0 / rate;
  const double w_lo = s.x[0];
  const double w_hi = s.x[n - 1];
  const double p_lo = R::pgamma(std::exp(w_lo), shape, scale, 1, 0);
  const double p_hi = R::pgamma(std::exp(w_hi), shape, scale, 0, 0);
  for (int j = 0; j < nc; ++j) {
    out[j] = p_lo * s.y[j] + p_hi * s.y[(n - 1) * nc + j];
  }
  double x_lo;
  double x_hi;
  gamma_range(shape, x_lo, x_hi);
  const double q_lo = x_lo * scale;
  const double q_hi = x_hi * scale;
  const double a = q_lo > 0.0 ? std::max(w_lo, std::log(q_lo)) : w_lo;
  const double b = std::isfinite(q_hi) ? std::min(w_hi, std::log(q_hi)) :
    w_hi;
  if (!(a < b)) {
    return;
  }
  const double lgam = R::lgammafn(shape);
  const double log_rate = std::log(rate);
  // Ends of the pieces: the knots within (a, b), with the interval of the
  // spline that starts at each end
  const int i_a = spline_find(s, a);
  std::vector<double> cut(1, a);
  std::vector<int> knot(1, i_a);
  for (int i = i_a + 1; i < n && s.x[i] < b; ++i) {
    cut.push_back(s.x[i]);
    knot.push_back(i);
  }
  cut.push_back(b);
  std::vector<double> row(nc);
  auto add = [&](int i, double x, double w) {
    const double wgt = w * post_density(x, shape, log_rate, lgam);
    spline_row_in(s, i, x, row.data());
    for (int j = 0; j < nc; ++j) {
      out[j] += wgt * row[j];
    }
  };
  for (std::size_t k = 0; k + 1 < cut.size(); ++k) {
    const int i = knot[k];
    const double len = cut[k + 1] - cut[k];
    const double scale_w = 0.25 /
      std::sqrt(std::max(rate * std::exp(cut[k + 1]), shape));
    if (len <= 0.5 * scale_w) {
      const double c = 0.5 * (cut[k] + cut[k + 1]);
      const double h = 0.5 * len;
      for (int g = 0; g < 4; ++g) {
        add(i, c + h * kX4[g], h * kW4[g]);
      }
      continue;
    }
    const int np = static_cast<int>(std::ceil(len / scale_w));
    for (int p = 0; p < np; ++p) {
      const double lo = cut[k] + len * p / np;
      const double hi = cut[k] + len * (p + 1) / np;
      const double c = 0.5 * (lo + hi);
      const double h = 0.5 * (hi - lo);
      for (int g = 0; g < 8; ++g) {
        add(i, g < 4 ? c - h * kX8[g] : c + h * kX8[g - 4],
            h * kW8[g < 4 ? g : g - 4]);
      }
    }
  }
}

double post_integral1(const Spline &s, double shape, double rate) {
  std::vector<double> v;
  post_integral(s, shape, rate, v);
  return v[0];
}

// ------------------------------------------------- Stieltjes integrals
// Distribution function of the log plug-in hazard estimate U of a group of
// the future study: the continuous part G (a spline on a uniform grid of u,
// constant outside it) and a point mass atom at u0 = log(a / b).
struct UDist {
  Spline g;
  double atom;
  double u0;
};

UDist make_udist(const Rcpp::NumericVector &u, const std::vector<double> &g,
                 double atom, double u0) {
  UDist d;
  d.g.x.assign(u.begin(), u.end());
  d.g.ncol = 1;
  d.g.y = g;
  spline_fit(d.g);
  d.atom = atom;
  d.u0 = u0;
  return d;
}

// P(U <= y), with the point mass if y >= u0
double ucdf(const UDist &d, double y) {
  return spline_value(d.g, y) + (y >= d.u0 ? d.atom : 0.0);
}

// P(U < y)
double ucdf_lt(const UDist &d, double y) {
  return spline_value(d.g, y) + (y > d.u0 ? d.atom : 0.0);
}

// P(future effect > q given U_c = x) for the distribution dt of U_t:
// hazard ratio exp(U_t - x) > q; milestone survival difference
// exp(-t0 exp(U_t)) - exp(-t0 exp(x)) > q.
double psi(const UDist &dt, double x, int effect, double q, double t0) {
  if (effect == 1) {
    return 1.0 - ucdf(dt, std::log(q) + x);
  }
  const double x0 = q + std::exp(-t0 * std::exp(x));
  if (x0 >= 1.0) {
    return 0.0;
  }
  if (x0 <= 0.0) {
    return 1.0;
  }
  return ucdf_lt(dt, std::log(-std::log(x0) / t0));
}

// Value of x at which psi jumps (U_t at the point mass), or NaN
double psi_jump(const UDist &dt, int effect, double q, double t0) {
  if (dt.atom <= 0.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (effect == 1) {
    return dt.u0 - std::log(q);
  }
  // exp(-t0 exp(u0)) = q + exp(-t0 exp(x))
  const double r = std::exp(-t0 * std::exp(dt.u0)) - q;
  if (r <= 0.0 || r >= 1.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::log(-std::log(r) / t0);
}

// P(future effect > q) = int psi(x) dG_c(x) + atom_c psi(u0_c)
double stieltjes(const UDist &dt, const UDist &dc, int effect, double q,
                 double t0) {
  const Spline &g = dc.g;
  const int n = static_cast<int>(g.x.size());
  const double jump = psi_jump(dt, effect, q, t0);
  double out = dc.atom > 0.0 ? dc.atom * psi(dt, dc.u0, effect, q, t0) : 0.0;
  for (int i = 0; i + 1 < n; ++i) {
    const double a = g.x[i];
    const double b = g.x[i + 1];
    // The cell is split where psi jumps
    double cuts[3] = {a, b, b};
    int np = 1;
    if (std::isfinite(jump) && jump > a && jump < b) {
      cuts[1] = jump;
      cuts[2] = b;
      np = 2;
    }
    for (int p = 0; p < np; ++p) {
      const double lo = cuts[p];
      const double hi = cuts[p + 1];
      const double c = 0.5 * (lo + hi);
      const double h = 0.5 * (hi - lo);
      for (int k = 0; k < 4; ++k) {
        const double x = c + h * kX4[k];
        out += h * kW4[k] * spline_deriv(g, x) * psi(dt, x, effect, q, t0);
      }
    }
  }
  return std::min(1.0, std::max(0.0, out));
}

// Brent's method for a root of f in [a, b] with f(a) and f(b) of opposite
// signs (or zero)
template <class F>
double brent(F f, double a, double b, double fa, double fb, double xtol) {
  if (fa == 0.0) {
    return a;
  }
  if (fb == 0.0) {
    return b;
  }
  double c = a;
  double fc = fa;
  double d = b - a;
  double e = d;
  for (int iter = 0; iter < 200; ++iter) {
    if ((fb > 0.0) == (fc > 0.0)) {
      c = a;
      fc = fa;
      d = b - a;
      e = d;
    }
    if (std::fabs(fc) < std::fabs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const double tol = 2.0 * 1e-15 * std::fabs(b) + xtol;
    const double m = 0.5 * (c - b);
    if (std::fabs(m) <= tol || fb == 0.0) {
      return b;
    }
    if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
      double p;
      double qq;
      const double s = fb / fa;
      if (a == c) {
        p = 2.0 * m * s;
        qq = 1.0 - s;
      } else {
        const double q0 = fa / fc;
        const double r = fb / fc;
        p = s * (2.0 * m * q0 * (q0 - r) - (b - a) * (r - 1.0));
        qq = (q0 - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p > 0.0) {
        qq = -qq;
      } else {
        p = -p;
      }
      if (2.0 * p < std::min(3.0 * m * qq - std::fabs(tol * qq),
                             std::fabs(e * qq))) {
        e = d;
        d = p / qq;
      } else {
        d = m;
        e = m;
      }
    } else {
      d = m;
      e = m;
    }
    a = b;
    fa = fb;
    b += (std::fabs(d) > tol) ? d : (m > 0.0 ? tol : -tol);
    fb = f(b);
  }
  return b;  // # nocov
}

}  // namespace

// Natural cubic splines through the rows of y (one row per element of x,
// increasing) evaluated at xout, constant outside the knots: a matrix with
// one row per element of xout.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_spline_rows(Rcpp::NumericVector x,
                                    Rcpp::NumericMatrix y,
                                    Rcpp::NumericVector xout) {
  const int nc = y.ncol();
  const Spline s = make_spline(x, y);
  const int no = xout.size();
  Rcpp::NumericMatrix out(no, nc);
  std::vector<double> row(nc);
  for (int i = 0; i < no; ++i) {
    spline_row(s, xout[i], row.data());
    for (int j = 0; j < nc; ++j) {
      out(i, j) = row[j];
    }
  }
  return out;
}

// Integrals of the natural cubic spline through (w, h) (constant outside
// the knots) against the densities of w = log(lambda) for lambda ~
// Gamma(shape[i], rate[i]): the predictive probabilities for the posterior
// distributions (shape, rate) of the treatment hazard.
// [[Rcpp::export]]
Rcpp::NumericVector cpp_pred_ni_grid(Rcpp::NumericVector w,
                                     Rcpp::NumericVector h,
                                     Rcpp::NumericVector shape,
                                     Rcpp::NumericVector rate) {
  const Spline s = make_spline(w, h);
  const int n = shape.size();
  Rcpp::NumericVector out(n);
  for (int i = 0; i < n; ++i) {
    out[i] = std::min(1.0, std::max(0.0, post_integral1(s, shape[i],
                                                        rate[i])));
    if ((i + 1) % 100 == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  return out;
}

// Bounds of the posterior rate beta = b0 + E of the treatment hazard at
// which the predictive probability g(a0 + d, beta) (as in cpp_pred_ni_grid)
// crosses each target, for d = 0, ..., n events: a matrix with n + 1 rows
// and one column per target. g increases with beta if `increasing` (the
// set {g >= target} is {beta >= v}) and decreases otherwise ({beta <= v}).
// v = 0 if g >= target for all beta >= b0 (increasing) or for no beta
// (decreasing); v = Inf in the other cases.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_pred_ni_bounds(Rcpp::NumericVector w,
                                       Rcpp::NumericVector h, double a0,
                                       double b0, int n,
                                       Rcpp::NumericVector target,
                                       bool increasing) {
  const Spline s = make_spline(w, h);
  const int nt = target.size();
  Rcpp::NumericMatrix out(n + 1, nt);
  const double w_lo = s.x[0];
  for (int d = 0; d <= n; ++d) {
    const double shape = a0 + d;
    // g in s = log(beta); beyond s_max the posterior distribution is below
    // the grid (with probability 1 - 1e-14), where g is constant
    double x_lo;
    double x_hi;
    gamma_range(shape, x_lo, x_hi);
    const double s_lo = std::log(b0);
    const double s_max = std::max(s_lo + 1.0, std::log(x_hi) - w_lo + 1.0);
    auto g = [&](double sl) {
      return post_integral1(s, shape, std::exp(sl));
    };
    // g on a grid of s, to bracket the crossings of all targets. The
    // intervals of the grid in which some target is crossed are divided
    // into nf parts, so that Brent's method starts from a bracket of 1/nf
    // of the step of the grid.
    const int ng = 64;
    const int nf = 16;
    std::vector<double> sg(ng + 1);
    std::vector<double> gg(ng + 1);
    for (int k = 0; k <= ng; ++k) {
      sg[k] = s_lo + (s_max - s_lo) * k / ng;
      gg[k] = g(sg[k]);
    }
    std::vector<double> sf(1, sg[0]);
    std::vector<double> gf(1, gg[0]);
    for (int k = 1; k <= ng; ++k) {
      bool cross = false;
      for (int t = 0; t < nt && !cross; ++t) {
        cross = (gg[k - 1] >= target[t]) != (gg[k] >= target[t]);
      }
      if (cross) {
        for (int j = 1; j < nf; ++j) {
          const double x = sg[k - 1] + (sg[k] - sg[k - 1]) * j / nf;
          sf.push_back(x);
          gf.push_back(g(x));
        }
      }
      sf.push_back(sg[k]);
      gf.push_back(gg[k]);
    }
    const int nfg = static_cast<int>(sf.size());
    for (int t = 0; t < nt; ++t) {
      const double c = target[t];
      // Above the target at the lower end of the range?
      const bool above0 = gf[0] >= c;
      int kc = -1;
      for (int k = 1; k < nfg; ++k) {
        if ((gf[k] >= c) != above0) {
          kc = k;
          break;
        }
      }
      double v;
      if (kc < 0) {
        // No crossing: {g >= c} is everything or nothing
        const bool all = above0;
        v = (all == increasing) ? 0.0 : kInfP;
      } else {
        const double r = brent([&](double sl) { return g(sl) - c; },
                               sf[kc - 1], sf[kc], gf[kc - 1] - c,
                               gf[kc] - c, 1e-12);
        v = std::exp(r);
      }
      out(d, t) = v;
    }
    Rcpp::checkUserInterrupt();
  }
  return out;
}

// P(future criterion | lambda_t = exp(w_t[i])) for the knots w_t of the
// table of the treatment group, the control hazard being integrated over
// its posterior distribution Gamma(shape_c, rate_c) (external or
// hypothetical control): the Stieltjes integral of the criterion against
// the predictive distribution of U_c. f_t, f_c: tables of the continuous
// parts of the distribution functions of U on the grids u_t, u_c (one row
// per knot of w_t, w_c), with the point masses atom_t, atom_c at
// log(prior_t[0] / prior_t[1]) and log(prior_c[0] / prior_c[1]).
// [[Rcpp::export]]
Rcpp::NumericVector cpp_pred_ni_hbar(Rcpp::NumericVector w_t,
                                     Rcpp::NumericMatrix f_t,
                                     Rcpp::NumericVector u_t, double atom_t,
                                     Rcpp::NumericVector w_c,
                                     Rcpp::NumericMatrix f_c,
                                     Rcpp::NumericVector u_c, double atom_c,
                                     Rcpp::NumericVector prior_t,
                                     Rcpp::NumericVector prior_c,
                                     double shape_c, double rate_c,
                                     int effect, double q, double t0) {
  const Spline sc = make_spline(w_c, f_c);
  std::vector<double> gc;
  post_integral(sc, shape_c, rate_c, gc);
  const UDist dc = make_udist(u_c, gc, atom_c,
                              std::log(prior_c[0] / prior_c[1]));
  const int nw = w_t.size();
  const int nu = u_t.size();
  Rcpp::NumericVector out(nw);
  std::vector<double> row(nu);
  for (int i = 0; i < nw; ++i) {
    for (int j = 0; j < nu; ++j) {
      row[j] = f_t(i, j);
    }
    const UDist dt = make_udist(u_t, row, atom_t,
                                std::log(prior_t[0] / prior_t[1]));
    out[i] = stieltjes(dt, dc, effect, q, t0);
  }
  return out;
}

// Predictive probabilities P(future effect > q) for pairs of posterior
// distributions (shape_t, rate_t) and (shape_c, rate_c) of the treatment
// and control hazards, from the tables of the two groups (as in
// cpp_pred_ni_hbar()).
// [[Rcpp::export]]
Rcpp::NumericVector cpp_pred_ni_two(Rcpp::NumericVector w_t,
                                    Rcpp::NumericMatrix f_t,
                                    Rcpp::NumericVector u_t, double atom_t,
                                    Rcpp::NumericVector w_c,
                                    Rcpp::NumericMatrix f_c,
                                    Rcpp::NumericVector u_c, double atom_c,
                                    Rcpp::NumericVector prior_t,
                                    Rcpp::NumericVector prior_c,
                                    Rcpp::NumericVector shape_t,
                                    Rcpp::NumericVector rate_t,
                                    Rcpp::NumericVector shape_c,
                                    Rcpp::NumericVector rate_c, int effect,
                                    double q, double t0) {
  const Spline st = make_spline(w_t, f_t);
  const Spline sc = make_spline(w_c, f_c);
  const double u0_t = std::log(prior_t[0] / prior_t[1]);
  const double u0_c = std::log(prior_c[0] / prior_c[1]);
  const int n = shape_t.size();
  Rcpp::NumericVector out(n);
  std::vector<double> gt;
  std::vector<double> gc;
  for (int i = 0; i < n; ++i) {
    post_integral(st, shape_t[i], rate_t[i], gt);
    post_integral(sc, shape_c[i], rate_c[i], gc);
    const UDist dt = make_udist(u_t, gt, atom_t, u0_t);
    const UDist dc = make_udist(u_c, gc, atom_c, u0_c);
    out[i] = stieltjes(dt, dc, effect, q, t0);
    if ((i + 1) % 10 == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  return out;
}
