// Operating characteristics of a design with one continuous endpoint,
// computed without simulation (approach = "exact" of design_continuous()).
//
// A group with data has the sample mean ybar ~ N(mu, sigma^2 / n) and the sum
// of squares W = (n - 1) s^2 = sigma^2 X with X ~ chi^2_{n - 1}, independent.
// Given its prior and external data, the posterior (or posterior predictive)
// distribution of the mean is a t distribution with nu degrees of freedom,
// location l = a + b ybar and squared scale f (e + W + c (ybar - m)^2), where
// a, b, c, e, m, f and nu are set in R (oc_exact_continuous()) for the
// criterion of the design; c = 0 when the group has the vague prior and no
// external data. The control group is concurrent (same form), external
// (fixed location and scale), hypothetical (fixed location, scale
// proportional to that of the treatment group) or fixed (known mean).
//
// With the locations l_t, l_c and scales s_t, s_c, the effect is
// theta = l_t - l_c + U with U = s_t T_t - s_c T_c, a symmetric variable. So
// the Go criterion P(theta > q_go) >= gamma_go is met if and only if
//   l_t - l_c - q_go >= Q(gamma_go; s_t, s_c),
// and the NoGo criterion P(theta <= q_nogo) >= gamma_nogo if and only if
//   q_nogo - l_t + l_c >= Q(gamma_nogo; s_t, s_c),
// where Q(p; s_t, s_c) is the p-quantile of s_t T_t + s_c T_c (thresholds
// lowered by 1e-10, as in meets_threshold()). Q is homogeneous of degree 1:
// Q = r h_p(phi) with r = sqrt(s_t^2 + s_c^2) and phi = atan2(s_c, s_t), so
// h_p is tabulated once for each threshold on [0, pi / 2] by piecewise
// Chebyshev interpolation of quantiles computed by the method of the design
// (numerical integration as ptdiff(method = "NI") with root finding, or the
// moment-matching approximation of ptdiff(method = "MM")); for a fixed
// control, Q = s_t qt(p, nu_t) exactly.
//
// For given values of the other variables, the set of treatment means that
// meet a criterion is a half-line when c_t = 0 (closed form); otherwise it is
// found on a grid of 65 points over mu_t +/- 10 standard errors, with the
// local extrema of the criterion function refined by golden-section search
// and the crossings by Brent's method. Its probability is a sum of normal
// probabilities. The remaining variables are integrated by Gauss-Hermite
// quadrature (nodes for the chi-square variables are computed in R): over
// W_t (no concurrent control); over D = ybar_t - ybar_c, W_t and W_c in
// closed form and two dimensions (concurrent control, c_t = c_c = 0); or
// over W_t, W_c and ybar_c (concurrent control otherwise).
#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "ptdiff_ni.h"

namespace {

const double kHalfPi = 1.57079632679489661923;
const double kInf = std::numeric_limits<double>::infinity();

// ------------------------------------------------------------ root finding
// Brent's method for a root of f in [a, b] with f(a) and f(b) of opposite
// signs (or zero).
template <class F>
double brent_root(F f, double a, double b, double fa, double fb) {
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
    const double tol = 2.0 * 1e-15 * std::fabs(b) + 1e-13;
    const double m = 0.5 * (c - b);
    if (std::fabs(m) <= tol || fb == 0.0) {
      return b;
    }
    if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
      double p;
      double q;
      const double s = fb / fa;
      if (a == c) {
        p = 2.0 * m * s;
        q = 1.0 - s;
      } else {
        const double qq = fa / fc;
        const double r = fb / fc;
        p = s * (2.0 * m * qq * (qq - r) - (b - a) * (r - 1.0));
        q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p > 0.0) {
        q = -q;
      } else {
        p = -p;
      }
      if (2.0 * p < std::min(3.0 * m * q - std::fabs(tol * q),
                             std::fabs(e * q))) {
        e = d;
        d = p / q;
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

// ------------------------------------------- quantiles of the difference
// p-quantile of cos(phi) T_t + sin(phi) T_c by numerical integration
// (ptdiff_ni_upper_one(), as ptdiff(method = "NI")) and root finding.
double ni_quantile(double p, double phi, double df_t, double df_c,
                   double &max_abserr, int &max_ier) {
  if (phi <= 0.0) {
    return R::qt(p, df_t, 1, 0);
  }
  if (phi >= kHalfPi) {
    return R::qt(p, df_c, 1, 0);
  }
  const double ct = std::cos(phi);
  const double st = std::sin(phi);
  // P(U > x) - (1 - p) decreases in x
  auto f = [&](double x) {
    return ptdiff_ni_upper_one(x, 0.0, ct, df_t, 0.0, st, df_c, max_abserr,
                               max_ier) - (1.0 - p);
  };
  double x0 = ct * R::qt(p, df_t, 1, 0) + st * R::qt(p, df_c, 1, 0);
  double f0 = f(x0);
  double step = 0.25 * std::max(1.0, std::fabs(x0));
  double x1 = x0;
  double f1 = f0;
  for (int k = 0; k < 200 && (f0 > 0.0) == (f1 > 0.0) && f1 != 0.0; ++k) {
    x0 = x1;
    f0 = f1;
    x1 = (f0 > 0.0) ? x0 + step : x0 - step;
    f1 = f(x1);
    step *= 2.0;
  }
  return (x0 < x1) ? brent_root(f, x0, x1, f0, f1) :
    brent_root(f, x1, x0, f1, f0);
}

// p-quantile of cos(phi) T_t + sin(phi) T_c by the moment-matching
// approximation of ptdiff(method = "MM") (degrees of freedom above 4).
double mm_quantile(double p, double phi, double df_t, double df_c) {
  const double ct = std::cos(phi);
  const double st = std::sin(phi);
  const double var_t = ct * ct * df_t / (df_t - 2.0);
  const double var_c = st * st * df_c / (df_c - 2.0);
  const double kurt = var_t * var_t / (df_t - 4.0) +
    var_c * var_c / (df_c - 4.0);
  const double nu = 4.0 + (var_t + var_c) * (var_t + var_c) / kurt;
  const double scale = std::sqrt((var_t + var_c) * (nu - 2.0) / nu);
  return scale * R::qt(p, nu, 1, 0);
}

// h_p(phi) on [0, pi / 2] by piecewise Chebyshev interpolation (degree 12,
// barycentric form), with panels halved until the interpolant agrees with
// direct values at three test points within 1e-10.
class QuantileTable {
 public:
  QuantileTable(double p, double df_t, double df_c, int method)
      : p_(p), df_t_(df_t), df_c_(df_c), method_(method), max_abserr_(0.0),
        max_ier_(0) {
    const int start = 4;
    std::vector<std::pair<double, int>> todo;
    for (int k = start - 1; k >= 0; --k) {
      todo.push_back(std::make_pair(kHalfPi * k / start, 0));
    }
    double width0 = kHalfPi / start;
    while (!todo.empty()) {
      const double lo = todo.back().first;
      const int depth = todo.back().second;
      todo.pop_back();
      const double hi = lo + width0 / std::ldexp(1.0, depth);
      Panel panel = make_panel(lo, hi);
      if (depth < 40 && !accurate(panel)) {
        const double mid = 0.5 * (lo + hi);
        todo.push_back(std::make_pair(mid, depth + 1));
        todo.push_back(std::make_pair(lo, depth + 1));
        continue;
      }
      panels_.push_back(panel);
    }
    for (const Panel &q : panels_) {
      bounds_.push_back(q.hi);
    }
  }
  double operator()(double phi) const {
    std::size_t k = std::lower_bound(bounds_.begin(), bounds_.end(), phi) -
      bounds_.begin();
    if (k >= panels_.size()) {
      k = panels_.size() - 1;
    }
    return interpolate(panels_[k], phi);
  }
  double max_abserr() const { return max_abserr_; }
  int max_ier() const { return max_ier_; }

 private:
  static const int kDegree = 12;
  struct Panel {
    double lo;
    double hi;
    std::vector<double> x;
    std::vector<double> v;
  };
  double direct(double phi) {
    if (method_ == 1) {
      return mm_quantile(p_, phi, df_t_, df_c_);
    }
    return ni_quantile(p_, phi, df_t_, df_c_, max_abserr_, max_ier_);
  }
  Panel make_panel(double lo, double hi) {
    Panel panel;
    panel.lo = lo;
    panel.hi = hi;
    for (int k = 0; k <= kDegree; ++k) {
      const double x = 0.5 * (lo + hi) +
        0.5 * (hi - lo) * std::cos(2.0 * kHalfPi * k / kDegree);
      panel.x.push_back(x);
      panel.v.push_back(direct(x));
    }
    return panel;
  }
  static double interpolate(const Panel &panel, double phi) {
    double num = 0.0;
    double den = 0.0;
    for (int k = 0; k <= kDegree; ++k) {
      const double diff = phi - panel.x[k];
      if (diff == 0.0) {
        return panel.v[k];
      }
      double w = (k % 2 == 0) ? 1.0 : -1.0;
      if (k == 0 || k == kDegree) {
        w *= 0.5;
      }
      w /= diff;
      num += w * panel.v[k];
      den += w;
    }
    return num / den;
  }
  bool accurate(const Panel &panel) {
    const double t[3] = {0.5 * (panel.x[kDegree] + panel.x[kDegree - 1]),
                         0.5 * (panel.x[kDegree / 2] +
                                panel.x[kDegree / 2 + 1]),
                         0.5 * (panel.x[0] + panel.x[1])};
    for (int j = 0; j < 3; ++j) {
      if (std::fabs(interpolate(panel, t[j]) - direct(t[j])) > 1e-10) {
        return false;
      }
    }
    return true;
  }
  double p_;
  double df_t_;
  double df_c_;
  int method_;
  double max_abserr_;
  int max_ier_;
  std::vector<Panel> panels_;
  std::vector<double> bounds_;
};

// Q(p; s_t, s_c): exact for a fixed control (s_c = 0), tabulated otherwise.
class Quantile {
 public:
  Quantile(double p, double df_t, double df_c, int method, bool fixed)
      : fixed_(fixed), qt_t_(R::qt(p, df_t, 1, 0)) {
    if (!fixed) {
      table_.reset(new QuantileTable(p, df_t, df_c, method));
    }
  }
  double operator()(double s_t, double s_c) const {
    if (fixed_) {
      return s_t * qt_t_;
    }
    return std::hypot(s_t, s_c) * (*table_)(std::atan2(s_c, s_t));
  }
  double max_abserr() const { return fixed_ ? 0.0 : table_->max_abserr(); }
  int max_ier() const { return fixed_ ? 0 : table_->max_ier(); }

 private:
  bool fixed_;
  double qt_t_;
  std::unique_ptr<QuantileTable> table_;
};

// ------------------------------------------------------------ interval sets
struct Interval {
  double lo;
  double hi;
};
typedef std::vector<Interval> Set;

// Probability of a set under N(mu, sd^2).
double set_prob(const Set &s, double mu, double sd) {
  double p = 0.0;
  for (const Interval &iv : s) {
    const double zl = (iv.lo - mu) / sd;
    const double zh = (iv.hi - mu) / sd;
    if (zl > 0.0) {
      p += R::pnorm(zl, 0.0, 1.0, 0, 0) - R::pnorm(zh, 0.0, 1.0, 0, 0);
    } else {
      p += R::pnorm(zh, 0.0, 1.0, 1, 0) - R::pnorm(zl, 0.0, 1.0, 1, 0);
    }
  }
  return p;
}

Set intersect(const Set &a, const Set &b) {
  Set out;
  std::size_t i = 0;
  std::size_t j = 0;
  while (i < a.size() && j < b.size()) {
    const double lo = std::max(a[i].lo, b[j].lo);
    const double hi = std::min(a[i].hi, b[j].hi);
    if (lo < hi) {
      out.push_back(Interval{lo, hi});
    }
    if (a[i].hi < b[j].hi) {
      ++i;
    } else {
      ++j;
    }
  }
  return out;
}

// Extremum of g on [a, b] by golden-section search (maximum if sign = 1,
// minimum if sign = -1).
template <class G>
std::pair<double, double> golden(G g, double a, double b, double sign) {
  const double r = 0.5 * (std::sqrt(5.0) - 1.0);
  double x1 = b - r * (b - a);
  double x2 = a + r * (b - a);
  double f1 = sign * g(x1);
  double f2 = sign * g(x2);
  for (int k = 0; k < 60; ++k) {
    if (f1 > f2) {
      b = x2;
      x2 = x1;
      f2 = f1;
      x1 = b - r * (b - a);
      f1 = sign * g(x1);
    } else {
      a = x1;
      x1 = x2;
      f1 = f2;
      x2 = a + r * (b - a);
      f2 = sign * g(x2);
    }
  }
  return (f1 > f2) ? std::make_pair(x1, sign * f1) :
    std::make_pair(x2, sign * f2);
}

// The set {y : g(y) >= 0}, searched over [lo, hi] and extended to infinity
// when g is nonnegative at an end.
template <class G>
Set upper_set(G g, double lo, double hi) {
  const int m = 64;
  std::vector<std::pair<double, double>> pts;
  pts.reserve(m + 8);
  for (int k = 0; k <= m; ++k) {
    const double y = lo + (hi - lo) * k / m;
    pts.push_back(std::make_pair(y, g(y)));
  }
  std::vector<std::pair<double, double>> extra;
  for (int k = 1; k < m; ++k) {
    const double d1 = pts[k].second - pts[k - 1].second;
    const double d2 = pts[k + 1].second - pts[k].second;
    if ((d1 > 0.0 && d2 <= 0.0) || (d1 >= 0.0 && d2 < 0.0)) {
      extra.push_back(golden(g, pts[k - 1].first, pts[k + 1].first, 1.0));
    } else if ((d1 < 0.0 && d2 >= 0.0) || (d1 <= 0.0 && d2 > 0.0)) {
      extra.push_back(golden(g, pts[k - 1].first, pts[k + 1].first, -1.0));
    }
  }
  pts.insert(pts.end(), extra.begin(), extra.end());
  std::sort(pts.begin(), pts.end());
  Set out;
  bool in = pts[0].second >= 0.0;
  double start = -kInf;
  for (std::size_t k = 1; k < pts.size(); ++k) {
    const bool now = pts[k].second >= 0.0;
    if (now == in) {
      continue;
    }
    // g changes sign between pts[k - 1] and pts[k]; the root is placed where
    // g crosses 0 (g >= 0 on the side of the set)
    const double root = brent_root(g, pts[k - 1].first, pts[k].first,
                                   pts[k - 1].second, pts[k].second);
    if (now) {
      start = root;
    } else {
      out.push_back(Interval{start, root});
    }
    in = now;
  }
  if (in) {
    out.push_back(Interval{start, kInf});
  }
  return out;
}

// ------------------------------------------------------------------- groups
struct Group {
  double a;
  double b;
  double e;
  double c;
  double m;
  double f;
  double nu;
  double n;
};

Group make_group(const Rcpp::NumericVector &v) {
  Group g;
  g.a = v[0];
  g.b = v[1];
  g.e = v[2];
  g.c = v[3];
  g.m = v[4];
  g.f = v[5];
  g.nu = v[6];
  g.n = v[7];
  return g;
}

// Probabilities of the Go set, the NoGo set and their intersection.
struct Probs {
  double go;
  double nogo;
  double both;
};

void add_sets(Probs &acc, const Set &go, const Set &nogo, double mu,
              double sd, double w) {
  acc.go += w * set_prob(go, mu, sd);
  acc.nogo += w * set_prob(nogo, mu, sd);
  acc.both += w * set_prob(intersect(go, nogo), mu, sd);
}

// Go and NoGo sets of the treatment mean for given values of the other
// variables. Control: type 0 concurrent or external (location l_c, scale
// s_c given), 2 hypothetical (scale sqrt(g_c * SS_t)), 3 fixed (scale 0).
struct Inner {
  const Group *t;
  int control;
  double l_c;
  double s_c;
  double g_c;
  double w_t;  // sum of squares of the treatment group
  double q_go;
  double q_nogo;
  const Quantile *qg;
  const Quantile *qn;
  double ss(double y) const { return t->e + w_t + t->c * (y - t->m) * (y - t->m); }
  double scale_c(double ss_t) const {
    if (control == 2) {
      return std::sqrt(g_c * ss_t);
    }
    return s_c;
  }
  double g_go(double y) const {
    const double s = ss(y);
    return t->a + t->b * y - l_c - q_go -
      (*qg)(std::sqrt(t->f * s), scale_c(s));
  }
  double g_nogo(double y) const {
    const double s = ss(y);
    return q_nogo + l_c - t->a - t->b * y -
      (*qn)(std::sqrt(t->f * s), scale_c(s));
  }
  void sets(Set &go, Set &nogo, double mu, double sd) const {
    if (t->c == 0.0) {
      const double s = ss(0.0);
      const double st = std::sqrt(t->f * s);
      const double sc = scale_c(s);
      const double y_go = (l_c + q_go + (*qg)(st, sc) - t->a) / t->b;
      const double y_nogo = (q_nogo + l_c - (*qn)(st, sc) - t->a) / t->b;
      go.assign(1, Interval{y_go, kInf});
      nogo.assign(1, Interval{-kInf, y_nogo});
      return;
    }
    const double lo = mu - 10.0 * sd;
    const double hi = mu + 10.0 * sd;
    go = upper_set([this](double y) { return g_go(y); }, lo, hi);
    nogo = upper_set([this](double y) { return g_nogo(y); }, lo, hi);
  }
};

}  // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_oc_exact_continuous(
    Rcpp::NumericVector arm_t, Rcpp::NumericVector arm_c, int control,
    int method, double q_go, double q_nogo, Rcpp::NumericVector gamma_go,
    Rcpp::NumericVector gamma_nogo, Rcpp::NumericVector mu_t,
    Rcpp::NumericVector sd_t, Rcpp::NumericVector mu_c,
    Rcpp::NumericVector sd_c, Rcpp::NumericVector x_t,
    Rcpp::NumericVector w_t, Rcpp::NumericVector x_c,
    Rcpp::NumericVector w_c, Rcpp::NumericVector z_y,
    Rcpp::NumericVector w_y) {
  const Group gt = make_group(arm_t);
  Group gc = gt;
  double df_c = gt.nu;
  if (control == 0) {
    gc = make_group(arm_c);
    df_c = gc.nu;
  } else if (control == 1 || control == 2) {
    df_c = arm_c[2];
  }
  const bool fixed = control == 3;
  const int n_scen = mu_t.size();
  const int n_pairs = gamma_go.size();
  Rcpp::NumericMatrix out(n_scen, 3 * n_pairs);
  // One table per distinct threshold
  std::map<double, std::unique_ptr<Quantile>> tables;
  auto quantile = [&](double gamma) -> const Quantile * {
    const double p = gamma - 1e-10;
    auto it = tables.find(p);
    if (it == tables.end()) {
      it = tables.emplace(p, std::unique_ptr<Quantile>(
        new Quantile(p, gt.nu, df_c, method, fixed))).first;
    }
    return it->second.get();
  };
  long count = 0;
  for (int k = 0; k < n_pairs; ++k) {
    const Quantile *qg = quantile(gamma_go[k]);
    const Quantile *qn = quantile(gamma_nogo[k]);
    for (int s = 0; s < n_scen; ++s) {
      Probs acc = {0.0, 0.0, 0.0};
      const double se_t = sd_t[s] / std::sqrt(gt.n);
      Inner in;
      in.t = &gt;
      in.q_go = q_go;
      in.q_nogo = q_nogo;
      in.qg = qg;
      in.qn = qn;
      in.control = control;
      in.g_c = 0.0;
      in.s_c = 0.0;
      in.l_c = 0.0;
      Set go;
      Set nogo;
      if (control != 0) {
        // No concurrent control: integrate over W_t
        in.l_c = arm_c[0];
        if (control == 1) {
          in.s_c = arm_c[1];
        } else if (control == 2) {
          in.g_c = arm_c[1];
        }
        for (R_xlen_t i = 0; i < x_t.size(); ++i) {
          in.w_t = sd_t[s] * sd_t[s] * x_t[i];
          in.sets(go, nogo, mu_t[s], se_t);
          add_sets(acc, go, nogo, mu_t[s], se_t, w_t[i]);
        }
      } else if (gt.c == 0.0 && gc.c == 0.0) {
        // Concurrent control, vague priors and no external data: the
        // criteria depend on the means through D = ybar_t - ybar_c
        const double delta = mu_t[s] - mu_c[s];
        const double tau = std::sqrt(sd_t[s] * sd_t[s] / gt.n +
                                     sd_c[s] * sd_c[s] / gc.n);
        for (R_xlen_t i = 0; i < x_t.size(); ++i) {
          const double st = std::sqrt(gt.f * (gt.e + sd_t[s] * sd_t[s] *
                                               x_t[i]));
          for (R_xlen_t j = 0; j < x_c.size(); ++j) {
            const double sc = std::sqrt(gc.f * (gc.e + sd_c[s] * sd_c[s] *
                                                 x_c[j]));
            const double d_go = q_go + (*qg)(st, sc);
            const double d_nogo = q_nogo - (*qn)(st, sc);
            go.assign(1, Interval{d_go, kInf});
            nogo.assign(1, Interval{-kInf, d_nogo});
            add_sets(acc, go, nogo, delta, tau, w_t[i] * w_c[j]);
          }
        }
      } else {
        // Concurrent control otherwise: integrate over W_t, W_c and ybar_c
        const double se_c = sd_c[s] / std::sqrt(gc.n);
        for (R_xlen_t i = 0; i < x_t.size(); ++i) {
          in.w_t = sd_t[s] * sd_t[s] * x_t[i];
          for (R_xlen_t j = 0; j < x_c.size(); ++j) {
            const double ww = sd_c[s] * sd_c[s] * x_c[j];
            for (R_xlen_t l = 0; l < z_y.size(); ++l) {
              const double yc = mu_c[s] + se_c * z_y[l];
              in.l_c = gc.a + gc.b * yc;
              in.s_c = std::sqrt(gc.f * (gc.e + ww +
                                         gc.c * (yc - gc.m) * (yc - gc.m)));
              in.sets(go, nogo, mu_t[s], se_t);
              add_sets(acc, go, nogo, mu_t[s], se_t, w_t[i] * w_c[j] * w_y[l]);
            }
            if (++count % 256 == 0) {
              Rcpp::checkUserInterrupt();
            }
          }
        }
      }
      out(s, k) = std::min(1.0, std::max(0.0, acc.go));
      out(s, n_pairs + k) = std::min(1.0, std::max(0.0, acc.nogo));
      out(s, 2 * n_pairs + k) = std::min(1.0, std::max(0.0, acc.both));
    }
  }
  // Warning for extreme parameter values for which QUADPACK reports a
  // problem; not triggered by the tests (excluded from test coverage).
  // # nocov start
  double max_abserr = 0.0;
  int max_ier = 0;
  for (const auto &tab : tables) {
    max_abserr = std::max(max_abserr, tab.second->max_abserr());
    max_ier = std::max(max_ier, tab.second->max_ier());
  }
  if (max_ier > 0 && max_abserr > 1e-8) {
    Rcpp::warning("Numerical integration may be inaccurate "
                  "(estimated absolute error %g).", max_abserr);
  }
  // # nocov end
  return out;
}
