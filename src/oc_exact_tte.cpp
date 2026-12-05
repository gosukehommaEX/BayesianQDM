// Operating characteristics of a design with one time-to-event endpoint and
// a posterior criterion, computed without simulation (approach = "exact" of
// design_tte()).
//
// Subjects of a group are independent. A subject enrolled at e (piecewise
// uniform accrual) with event time T (exponential with the hazard of the
// scenario) and dropout time C (piecewise exponential in follow-up time)
// contributes, at the analysis at calendar time tau, the observed time
// x = min(T, C, tau - e) and an event if T <= min(C, tau - e); a subject
// enrolled after tau contributes nothing (x = 0, no event). The joint
// distribution of (event, x) of a subject is therefore a point mass at x = 0
// (no event) plus two sub-densities on (0, tau): with an event,
//   lambda exp(-lambda x) S_C(x) F_A(tau - x),
// and without an event (dropout or end of follow-up),
//   exp(-lambda x) S_C(x) {h(x) F_A(tau - x) + f_A(tau - x)},
// where F_A and f_A are the distribution and density functions of the
// enrollment time and S_C and h the survival and hazard functions of the
// dropout time. Between the breakpoints of these functions the
// sub-densities are (alpha + beta x) exp(-r x), so their Fourier transforms
// are closed-form.
//
// The posterior distribution of the hazard of a group depends on its number
// of events d and total observed time E. Given the numbers of events, the
// criteria are monotone in E_t (and E_c), so that a criterion is met on a
// half-line of E_t: its end is given by the Gamma quantile function for a
// fixed control, by the F quantile function for the hazard ratio (where the
// end is proportional to the rate of the control posterior, so that the
// criterion is a linear inequality in (E_t, E_c) with a concurrent control)
// and by root finding with psurvdiff() for the difference of milestone
// survival probabilities with another control. The probability that d
// events occur and a linear combination Y of E_t and E_c lies below y is
// computed from the transform of the sub-distribution by the Gil-Pelaez
// formula with the trapezoidal rule (Davies, 1973); the support of Y is
// bounded, so the period of the rule is chosen longer than the support and
// the only error is the truncation of the series. The terms of the
// sub-distribution with at most two subjects with x > 0 (subjects enrolled
// after the analysis or very small groups) have slowly decaying transforms;
// they are computed directly by (one-dimensional) integration and
// subtracted from the transform. With a concurrent control and the
// milestone survival, the criterion is met on one side of a curve in
// (E_t, E_c) (linear only for a threshold of 0): the curve is found by
// root finding with psurvdiff() and interpolated by Chebyshev polynomials,
// and E_c is integrated by adaptive Gauss-Kronrod quadrature against its
// density (see ms_concurrent() below). The hazard ratio with a concurrent
// control is computed in the same way when many pairs of thresholds are
// evaluated together (10 or more, 50 or more with an analysis at an event,
// as in qdm_calibrate()): the distribution of E_t and the density of E_c
// are then tabulated once for all pairs, and only the integral over E_c
// is repeated for each pair (the line E_t = kappa (b_c0 + E_c) - b_t0).
//
// With the analysis at the k-th event, the calendar time s of that event is
// integrated by adaptive Gauss-Kronrod quadrature: the subject with the
// k-th event has its event at s (density f_A(s - x) lambda exp(-lambda x)
// S_C(x) in its observed time x), and the other subjects are analyzed at s
// with k - 1 events among them. If fewer than k events can occur
// (dropout), the subjects are followed until their event or dropout
// (tau = infinity).
//
// The same computations serve a predictive criterion computed by numerical
// integration (method = "NI" of design_tte(); see pred_tte_ni.cpp). The
// future study estimates the hazard of a group by (a + d) / (b + E), with
// the prior (a, b) of the group, and its criterion "the estimate of the
// effect exceeds q" is met on the half-line of the posterior criterion with
// the posterior mean a_t / beta_t in place of the posterior quantile.
// cpp_pred_tte_h() gives the probability of this criterion given the
// hazard for a future study without a control group (fixed control), and
// cpp_pred_tte_table() the distribution function of the log of the
// estimate of one group analyzed at a calendar time. For the operating
// characteristics of a predictive criterion without a concurrent control
// group, the predictive probability is monotone in the total observed time
// of the treatment group given its number of events, and the ends of the
// half-lines, found by root finding (cpp_pred_ni_bounds()), are given in
// tables (cpp_oc_exact_tte_bounds()).
#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

#include "psurvdiff.h"

namespace {

typedef std::complex<double> cplx;
const double kInf = std::numeric_limits<double>::infinity();
const double kPi = 3.14159265358979323846;
// Thresholds are lowered as in meets_threshold()
const double kTol = 1e-10;
// Configurations of the numbers of events with smaller probabilities are
// skipped
const double kMassMin = 1e-17;
// The series of a configuration stop when 24 consecutive terms of its
// characteristic function are below 1e-15 in absolute value; for the
// probabilities of a future study given the hazards (plug-in estimates,
// cpp_pred_tte_h() and cpp_pred_tte_table()), below kStopPred, which gives
// distribution functions within about 1e-10 (the predictive probabilities
// are interpolated to within 1e-8) and series many times shorter
const double kStopPred = 1e-9;

double lchoose(int n, int k) {
  return R::lgammafn(n + 1.0) - R::lgammafn(k + 1.0) -
    R::lgammafn(n - k + 1.0);
}

// Brent's method for a root of f in [a, b] with f(a) and f(b) of opposite
// signs (or zero), as in oc_exact_continuous.cpp.
template <class F>
double brent_root(F f, double a, double b, double fa, double fb,
                  double xtol = 1e-13) {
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

// ------------------------------------------------------------ the conduct
struct Conduct {
  // Accrual: boundaries 0 = t_0 < ... < t_K and F_A(t_1), ..., F_A(t_K) = 1
  std::vector<double> acc_time;
  std::vector<double> acc_cum;
  // Dropout: start times of the pieces (the first is 0) and their hazards
  std::vector<double> drop_start;
  std::vector<double> drop_hazard;
};

double acc_cdf(const Conduct &c, double e) {
  if (e <= c.acc_time[0]) {
    return 0.0;
  }
  double prev = 0.0;
  for (std::size_t k = 0; k < c.acc_cum.size(); ++k) {
    if (e < c.acc_time[k + 1]) {
      return prev + (c.acc_cum[k] - prev) * (e - c.acc_time[k]) /
        (c.acc_time[k + 1] - c.acc_time[k]);
    }
    prev = c.acc_cum[k];
  }
  return 1.0;
}

double acc_density(const Conduct &c, double e) {
  double prev = 0.0;
  for (std::size_t k = 0; k < c.acc_cum.size(); ++k) {
    if (e > c.acc_time[k] && e < c.acc_time[k + 1]) {
      return (c.acc_cum[k] - prev) / (c.acc_time[k + 1] - c.acc_time[k]);
    }
    prev = c.acc_cum[k];
  }
  return 0.0;
}

// Cumulative dropout hazard at follow-up time x and hazard of its piece
double drop_cum(const Conduct &c, double x) {
  double out = 0.0;
  for (std::size_t j = 0; j < c.drop_hazard.size(); ++j) {
    const double lo = c.drop_start[j];
    const double hi = j + 1 < c.drop_start.size() ? c.drop_start[j + 1] :
      kInf;
    if (x > lo) {
      out += c.drop_hazard[j] * (std::min(x, hi) - lo);
    }
  }
  return out;
}

double drop_rate(const Conduct &c, double x) {
  std::size_t j = 0;
  while (j + 1 < c.drop_start.size() && x >= c.drop_start[j + 1]) {
    ++j;
  }
  return c.drop_hazard[j];
}

// ---------------------------------------------------- one subject's pieces
// Sub-density (al + be x) exp(-r x) on (a, b); b may be infinite.
struct Piece {
  double a;
  double b;
  double al;
  double be;
  double r;
};

// A component: one subject's observed time restricted to an event type,
// with total mass and support [lo, hi] (lo = 0 without pieces).
struct Comp {
  std::vector<Piece> p;
  double mass;
  double lo;
  double hi;
};

// (e^w - 1) / w and int_0^1 s e^(w s) ds, stable for small |w|
void expm1_ratios(cplx w, cplx &e1, cplx &e2) {
  if (std::abs(w) < 0.5) {
    cplx term(1.0, 0.0);
    e1 = 0.0;
    e2 = 0.0;
    double fact = 1.0;
    for (int n = 0; n < 30; ++n) {
      // term = w^n / n!
      e1 += term / (n + 1.0);
      e2 += term / (n + 2.0);
      fact = n + 1.0;
      term *= w / fact;
    }
  } else {
    const cplx ew = std::exp(w);
    e1 = (ew - 1.0) / w;
    e2 = (ew * (w - 1.0) + 1.0) / (w * w);
  }
}

// int_a^b (al + be x) exp(z x) dx (b may be infinite when Re z < 0)
cplx piece_integral(const Piece &pc, cplx z) {
  if (!std::isfinite(pc.b)) {
    const cplx ea = std::exp(z * pc.a);
    return ea * (pc.al * (-1.0 / z) + pc.be * (-pc.a / z + 1.0 / (z * z)));
  }
  const double h = pc.b - pc.a;
  const cplx ea = std::exp(z * pc.a);
  cplx e1;
  cplx e2;
  expm1_ratios(z * h, e1, e2);
  const cplx i0 = ea * h * e1;
  const cplx i1 = pc.a * i0 + ea * (h * h) * e2;
  return pc.al * i0 + pc.be * i1;
}

// Transform of a component at u: E[exp(i u x); component]
cplx comp_transform(const Comp &cp, double u) {
  cplx out(0.0, 0.0);
  for (std::size_t i = 0; i < cp.p.size(); ++i) {
    out += piece_integral(cp.p[i], cplx(-cp.p[i].r, u));
  }
  return out;
}

// Real versions of expm1_ratios() and piece_integral() for a real z (the
// distribution functions are evaluated many times; complex arithmetic is
// several times slower)
void expm1_ratios_real(double w, double &e1, double &e2) {
  if (std::fabs(w) < 0.5) {
    double term = 1.0;
    e1 = 0.0;
    e2 = 0.0;
    for (int n = 0; n < 30; ++n) {
      e1 += term / (n + 1.0);
      e2 += term / (n + 2.0);
      term *= w / (n + 1.0);
      if (std::fabs(term) < 1e-20) {
        break;
      }
    }
  } else {
    const double ew = std::exp(w);
    e1 = (ew - 1.0) / w;
    e2 = (ew * (w - 1.0) + 1.0) / (w * w);
  }
}

double piece_integral_real(const Piece &pc, double z) {
  if (!std::isfinite(pc.b)) {
    const double ea = std::exp(z * pc.a);
    return ea * (pc.al * (-1.0 / z) + pc.be * (-pc.a / z + 1.0 / (z * z)));
  }
  const double h = pc.b - pc.a;
  const double ea = std::exp(z * pc.a);
  double e1;
  double e2;
  expm1_ratios_real(z * h, e1, e2);
  const double i0 = ea * h * e1;
  const double i1 = pc.a * i0 + ea * (h * h) * e2;
  return pc.al * i0 + pc.be * i1;
}

// Distribution function of a component: P(x <= v; component)
double comp_cdf(const Comp &cp, double v) {
  double out = 0.0;
  for (std::size_t i = 0; i < cp.p.size(); ++i) {
    const Piece &pc = cp.p[i];
    if (v <= pc.a) {
      continue;
    }
    Piece q = pc;
    q.b = std::min(pc.b, v);
    out += piece_integral_real(q, -pc.r);
  }
  return std::min(std::max(out, 0.0), cp.mass);
}

// Builds the components of a subject of a group with hazard lam analyzed at
// tau: events (ev), no event with x > 0 (ce), the point mass at x = 0
// (atom) and, if sp is not NULL, the subject whose event is at tau (sp,
// with mass equal to the density of its event time at tau).
void build_subject(const Conduct &c, double lam, double tau, Comp &ev,
                   Comp &ce, Comp *sp, double &atom) {
  std::vector<double> bp;
  bp.push_back(0.0);
  const bool finite = std::isfinite(tau);
  if (finite) {
    bp.push_back(tau);
    for (std::size_t k = 0; k < c.acc_time.size(); ++k) {
      const double x = tau - c.acc_time[k];
      if (x > 0.0 && x < tau) {
        bp.push_back(x);
      }
    }
  }
  for (std::size_t j = 1; j < c.drop_start.size(); ++j) {
    if (c.drop_start[j] > 0.0 && (!finite || c.drop_start[j] < tau)) {
      bp.push_back(c.drop_start[j]);
    }
  }
  std::sort(bp.begin(), bp.end());
  bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
  if (!finite) {
    bp.push_back(kInf);
  }
  ev.p.clear();
  ce.p.clear();
  if (sp != NULL) {
    sp->p.clear();
  }
  for (std::size_t i = 0; i + 1 < bp.size(); ++i) {
    const double a = bp[i];
    const double b = bp[i + 1];
    const double m = std::isfinite(b) ? 0.5 * (a + b) : a + 1.0;
    const double hj = drop_rate(c, m);
    // S_C(x) = k0 exp(-hj x) on the piece
    const double k0 = std::exp(-(drop_cum(c, a) - hj * a));
    const double r = lam + hj;
    double slope = 0.0;
    double f0 = 1.0;
    if (finite) {
      // F_A(tau - x) = f0 - slope x and f_A(tau - x) = slope on the piece
      slope = acc_density(c, tau - m);
      f0 = acc_cdf(c, tau - m) + slope * m;
    }
    const Piece pe = {a, b, lam * k0 * f0, -lam * k0 * slope, r};
    if (pe.al != 0.0 || pe.be != 0.0) {
      ev.p.push_back(pe);
    }
    const Piece pn = {a, b, k0 * (hj * f0 + slope), -k0 * hj * slope, r};
    if (pn.al != 0.0 || pn.be != 0.0) {
      ce.p.push_back(pn);
    }
    if (sp != NULL && slope > 0.0) {
      const Piece ps = {a, b, lam * k0 * slope, 0.0, r};
      sp->p.push_back(ps);
    }
  }
  atom = finite ? 1.0 - acc_cdf(c, tau) : 0.0;
  // The observed time is at most tau and at most the event and dropout
  // times, whose joint upper tail beyond this bound is below exp(-45): the
  // dropout hazard is at least that of the last piece after its start
  const double h_last = c.drop_hazard.back();
  const double hi = std::min(finite ? tau : kInf,
                             h_last > 0.0 ?
                             c.drop_start.back() + 45.0 / (lam + h_last) :
                             45.0 / lam);
  ev.mass = comp_transform(ev, 0.0).real();
  ev.lo = ev.p.empty() ? 0.0 : ev.p[0].a;
  ev.hi = hi;
  ce.mass = comp_transform(ce, 0.0).real();
  ce.lo = ce.p.empty() ? 0.0 : ce.p[0].a;
  ce.hi = hi;
  if (sp != NULL) {
    sp->mass = comp_transform(*sp, 0.0).real();
    sp->lo = sp->p.empty() ? 0.0 : sp->p[0].a;
    sp->hi = hi;
  }
}

// ------------------------------------------------------- configurations
// Y = sum of coef x over the subjects of a configuration: `slots` are
// components that are always continuous (events and the subject with the
// event at the cut), `cens` are subjects without an event (point mass atom
// at 0 plus the component).
struct Slot {
  const Comp *comp;
  double coef;
  int count;
};

struct CensSlot {
  const Comp *comp;
  double atom;
  double coef;
  int count;
};

struct Config {
  double logw;
  std::vector<Slot> slots;
  std::vector<CensSlot> cens;
};

double config_mass(const Config &cf) {
  double lm = cf.logw;
  for (std::size_t i = 0; i < cf.slots.size(); ++i) {
    if (cf.slots[i].count > 0) {
      if (cf.slots[i].comp->mass <= 0.0) {
        return 0.0;
      }
      lm += cf.slots[i].count * std::log(cf.slots[i].comp->mass);
    }
  }
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    if (cf.cens[i].count > 0) {
      const double m = cf.cens[i].atom + cf.cens[i].comp->mass;
      if (m <= 0.0) {
        return 0.0;
      }
      lm += cf.cens[i].count * std::log(m);
    }
  }
  return std::exp(lm);
}

// Support of Y
void config_support(const Config &cf, double &ymin, double &ymax) {
  ymin = 0.0;
  ymax = 0.0;
  for (std::size_t i = 0; i < cf.slots.size(); ++i) {
    const double c = cf.slots[i].coef * cf.slots[i].count;
    const double v1 = c * cf.slots[i].comp->lo;
    const double v2 = c * cf.slots[i].comp->hi;
    ymin += std::min(v1, v2);
    ymax += std::max(v1, v2);
  }
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    // A subject without an event has the point mass at 0 or the component
    const double c = cf.cens[i].coef * cf.cens[i].count;
    const double lo = cf.cens[i].atom > 0.0 ? 0.0 : cf.cens[i].comp->lo;
    const double v1 = c * lo;
    const double v2 = c * cf.cens[i].comp->hi;
    ymin += std::min(v1, v2);
    ymax += std::max(v1, v2);
  }
}

// A term with at most two continuous components
struct LowTerm {
  double w;
  std::vector<const Comp *> comp;
  std::vector<double> coef;
};

// P(coef x <= y; component) for one component
double one_cdf(const Comp &cp, double coef, double y) {
  const double v = y / coef;
  return coef > 0.0 ? comp_cdf(cp, v) : cp.mass - comp_cdf(cp, v);
}

double piece_density(const Piece &pc, double x) {
  return (pc.al + pc.be * x) * std::exp(-pc.r * x);
}

// Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch would need
// LAPACK; Newton iteration on the Legendre polynomial is used)
void gauss_legendre(int n, std::vector<double> &x, std::vector<double> &w) {
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  for (int i = 0; i < (n + 1) / 2; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    double pp = 0.0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0;
      double p2 = 0.0;
      for (int j = 0; j < n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
      }
      pp = n * (z * p1 - p2) / (z * z - 1.0);
      const double z1 = z;
      z = z1 - p1 / pp;
      if (std::fabs(z - z1) < 1e-15) {
        break;
      }
    }
    x[i] = -z;
    x[n - 1 - i] = z;
    w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    w[n - 1 - i] = w[i];
  }
}

const std::vector<double> &gl_nodes(int n, bool weights) {
  static std::vector<double> x24;
  static std::vector<double> w24;
  if (x24.empty()) {
    gauss_legendre(24, x24, w24);
  }
  (void) n;
  return weights ? w24 : x24;
}

// P(c1 x1 + c2 x2 <= y; components): integral over x2 of its density times
// the distribution function of c1 x1, on intervals where the integrand is
// smooth
double two_cdf(const Comp &c1, double k1, const Comp &c2, double k2,
               double y) {
  const std::vector<double> &gx = gl_nodes(24, false);
  const std::vector<double> &gw = gl_nodes(24, true);
  double out = 0.0;
  for (std::size_t i = 0; i < c2.p.size(); ++i) {
    const Piece &pc = c2.p[i];
    const double b = std::isfinite(pc.b) ? pc.b : pc.a + 50.0 / pc.r;
    std::vector<double> cut;
    cut.push_back(pc.a);
    cut.push_back(b);
    for (std::size_t j = 0; j < c1.p.size(); ++j) {
      const double ends[2] = {c1.p[j].a, c1.p[j].b};
      for (int e = 0; e < 2; ++e) {
        if (!std::isfinite(ends[e])) {
          continue;
        }
        // c1 * end + c2 * x = y
        const double x = (y - k1 * ends[e]) / k2;
        if (x > pc.a && x < b) {
          cut.push_back(x);
        }
      }
    }
    std::sort(cut.begin(), cut.end());
    for (std::size_t k = 0; k + 1 < cut.size(); ++k) {
      const double lo = cut[k];
      const double hi = cut[k + 1];
      if (hi <= lo) {
        continue;
      }
      const double half = 0.5 * (hi - lo);
      const double mid = 0.5 * (hi + lo);
      for (std::size_t g = 0; g < gx.size(); ++g) {
        const double x = mid + half * gx[g];
        out += half * gw[g] * piece_density(pc, x) *
          one_cdf(c1, k1, y - k2 * x);
      }
    }
  }
  return out;
}

double low_cdf(const LowTerm &t, double y) {
  if (t.comp.empty()) {
    return y >= 0.0 ? t.w : 0.0;
  }
  if (t.comp.size() == 1) {
    return t.w * one_cdf(*t.comp[0], t.coef[0], y);
  }
  return t.w * two_cdf(*t.comp[0], t.coef[0], *t.comp[1], t.coef[1], y);
}

double low_mass(const LowTerm &t) {
  double m = t.w;
  for (std::size_t i = 0; i < t.comp.size(); ++i) {
    m *= t.comp[i]->mass;
  }
  return m;
}

// Terms of a configuration with at most two continuous components
void low_terms(const Config &cf, std::vector<LowTerm> &out, bool &rest) {
  out.clear();
  int base = 0;
  for (std::size_t i = 0; i < cf.slots.size(); ++i) {
    base += cf.slots[i].count;
  }
  int cmax = base;
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    if (cf.cens[i].comp->mass > 0.0) {
      cmax += cf.cens[i].count;
    }
  }
  rest = cmax >= 3;
  if (base > 2) {
    return;
  }
  const int nc = static_cast<int>(cf.cens.size());
  // j: numbers of censored subjects with x > 0 (at most two slots)
  const int n0 = nc > 0 ? cf.cens[0].count : 0;
  const int n1 = nc > 1 ? cf.cens[1].count : 0;
  for (int j0 = 0; j0 <= std::min(n0, 2 - base); ++j0) {
    for (int j1 = 0; j1 <= std::min(n1, 2 - base - j0); ++j1) {
      double lw = cf.logw;
      bool zero = false;
      const int j[2] = {j0, j1};
      for (int s = 0; s < nc; ++s) {
        const CensSlot &cs = cf.cens[s];
        const int nat = cs.count - j[s];
        if ((nat > 0 && cs.atom <= 0.0) || (j[s] > 0 && cs.comp->mass <= 0.0)) {
          zero = true;
          break;
        }
        lw += lchoose(cs.count, j[s]);
        if (nat > 0) {
          lw += nat * std::log(cs.atom);
        }
      }
      if (zero) {
        continue;
      }
      LowTerm t;
      t.w = std::exp(lw);
      for (std::size_t i = 0; i < cf.slots.size(); ++i) {
        for (int k = 0; k < cf.slots[i].count; ++k) {
          t.comp.push_back(cf.slots[i].comp);
          t.coef.push_back(cf.slots[i].coef);
        }
      }
      for (int s = 0; s < nc; ++s) {
        for (int k = 0; k < j[s]; ++k) {
          t.comp.push_back(cf.cens[s].comp);
          t.coef.push_back(cf.cens[s].coef);
        }
      }
      out.push_back(t);
    }
  }
}

struct Diag {
  int max_terms;
  bool truncated;
  double max_abserr;
  int max_ier;
  // The integral over the time of the analysis at an event did not reach
  // its tolerance
  bool s_unconverged;
};

// Transform of a component at c u_k, u_k = (k + 1/2) delta, k = 0, 1, ...
// (called in this order): the factors exp(i c u_k a) are updated by
// rotation and recomputed every 64 steps.
class CompStream {
 public:
  CompStream(const Comp *cp, double coef, double delta)
      : cp_(cp), coef_(coef), cd_(coef * delta) {
    for (std::size_t i = 0; i < cp->p.size(); ++i) {
      const Piece &pc = cp->p[i];
      St st;
      st.inf = !std::isfinite(pc.b);
      st.a = pc.a;
      st.h = st.inf ? 0.0 : pc.b - pc.a;
      st.al = pc.al;
      st.be = pc.be;
      st.r = pc.r;
      st.ea = std::exp(-pc.r * pc.a);
      st.eh = std::exp(-pc.r * st.h);
      st.sa = std::polar(1.0, cd_ * st.a);
      st.sh = std::polar(1.0, cd_ * st.h);
      ps_.push_back(st);
    }
  }
  const Comp *comp() const { return cp_; }
  double coef() const { return coef_; }
  cplx value(int k) {
    const double u = (k + 0.5) * cd_;
    const bool sync = k % 64 == 0;
    cplx out(0.0, 0.0);
    for (std::size_t i = 0; i < ps_.size(); ++i) {
      St &st = ps_[i];
      if (sync) {
        st.ra = std::polar(1.0, u * st.a);
        st.rh = std::polar(1.0, u * st.h);
      } else {
        st.ra *= st.sa;
        st.rh *= st.sh;
      }
      const cplx z(-st.r, u);
      const cplx ea = st.ea * st.ra;
      if (st.inf) {
        out += ea * (st.al * (-1.0 / z) + st.be * (-st.a / z + 1.0 / (z * z)));
        continue;
      }
      const cplx w = z * st.h;
      cplx e1;
      cplx e2;
      if (std::abs(w) < 0.5) {
        expm1_ratios(w, e1, e2);
      } else {
        const cplx ew = st.eh * st.rh;
        e1 = (ew - 1.0) / w;
        e2 = (ew * (w - 1.0) + 1.0) / (w * w);
      }
      const cplx i0 = ea * st.h * e1;
      const cplx i1 = st.a * i0 + ea * (st.h * st.h) * e2;
      out += st.al * i0 + st.be * i1;
    }
    return out;
  }

 private:
  struct St {
    bool inf;
    double a;
    double h;
    double al;
    double be;
    double r;
    double ea;
    double eh;
    cplx sa;
    cplx sh;
    cplx ra;
    cplx rh;
  };
  const Comp *cp_;
  double coef_;
  double cd_;
  std::vector<St> ps_;
};

int stream_index(std::vector<CompStream> &st, const Comp *cp, double coef,
                 double delta) {
  for (std::size_t i = 0; i < st.size(); ++i) {
    if (st[i].comp() == cp && st[i].coef() == coef) {
      return static_cast<int>(i);
    }
  }
  st.push_back(CompStream(cp, coef, delta));
  return static_cast<int>(st.size()) - 1;
}

// Transform of the remainder (the terms with at least three continuous
// components) at u_k = (k + 1/2) delta, k = 0, 1, ..., passed to
// sink(k, phi) until it is below stop for 24 consecutive terms.
template <class Sink>
void remainder_loop(const Config &cf, const std::vector<LowTerm> &lt,
                    double delta, Sink &sink, Diag &dg, double stop = 1e-15) {
  std::vector<CompStream> st;
  std::vector<int> i_slot(cf.slots.size(), -1);
  std::vector<int> i_cens(cf.cens.size(), -1);
  for (std::size_t i = 0; i < cf.slots.size(); ++i) {
    if (cf.slots[i].count > 0) {
      i_slot[i] = stream_index(st, cf.slots[i].comp, cf.slots[i].coef, delta);
    }
  }
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    if (cf.cens[i].count > 0) {
      i_cens[i] = stream_index(st, cf.cens[i].comp, cf.cens[i].coef, delta);
    }
  }
  std::vector<std::vector<int> > i_low(lt.size());
  for (std::size_t t = 0; t < lt.size(); ++t) {
    for (std::size_t i = 0; i < lt[t].comp.size(); ++i) {
      i_low[t].push_back(stream_index(st, lt[t].comp[i], lt[t].coef[i],
                                      delta));
    }
  }
  std::vector<cplx> val(st.size());
  int below = 0;
  int k = 0;
  const int kmax = 1 << 22;
  for (; k < kmax; ++k) {
    for (std::size_t j = 0; j < st.size(); ++j) {
      val[j] = st[j].value(k);
    }
    cplx lphi(cf.logw, 0.0);
    for (std::size_t i = 0; i < cf.slots.size(); ++i) {
      if (i_slot[i] >= 0) {
        lphi += static_cast<double>(cf.slots[i].count) *
          std::log(val[i_slot[i]]);
      }
    }
    for (std::size_t i = 0; i < cf.cens.size(); ++i) {
      if (i_cens[i] >= 0) {
        lphi += static_cast<double>(cf.cens[i].count) *
          std::log(cf.cens[i].atom + val[i_cens[i]]);
      }
    }
    cplx phi = std::exp(lphi);
    for (std::size_t t = 0; t < lt.size(); ++t) {
      cplx v(lt[t].w, 0.0);
      for (std::size_t i = 0; i < i_low[t].size(); ++i) {
        v *= val[i_low[t][i]];
      }
      phi -= v;
    }
    sink(k, phi);
    if (std::abs(phi) < stop) {
      if (++below >= 24 && k >= 24) {
        break;
      }
    } else {
      below = 0;
    }
  }
  if (k >= kmax) {
    dg.truncated = true;  // # nocov
  }
  dg.max_terms = std::max(dg.max_terms, k + 1);
}

// Series of the remainder: for each y,
// sum_k Im phi_rem(u_k) exp(-i u_k y) / (k + 1/2).
void remainder_series(const Config &cf, const std::vector<LowTerm> &lt,
                      double delta, const std::vector<double> &y,
                      std::vector<double> &sum, Diag &dg, double stop) {
  const std::size_t ny = y.size();
  sum.assign(ny, 0.0);
  std::vector<cplx> rot(ny);
  std::vector<cplx> step(ny);
  for (std::size_t i = 0; i < ny; ++i) {
    step[i] = std::polar(1.0, -delta * y[i]);
  }
  auto sink = [&](int k, const cplx &phi) {
    const double kh = k + 0.5;
    const bool sync = k % 64 == 0;
    for (std::size_t i = 0; i < ny; ++i) {
      if (sync) {
        rot[i] = std::polar(1.0, -kh * delta * y[i]);
      } else {
        rot[i] *= step[i];
      }
      const cplx v = phi * rot[i];
      sum[i] += v.imag() / kh;
    }
  };
  remainder_loop(cf, lt, delta, sink, dg, stop);
}

// P(Y <= y; configuration) for several y, and the mass of the configuration;
// the series stops when 24 consecutive terms are below stop
void config_cdf(const Config &cf, const std::vector<double> &y,
                std::vector<double> &out, double &mass, Diag &dg,
                double stop = 1e-15) {
  const std::size_t ny = y.size();
  out.assign(ny, 0.0);
  mass = config_mass(cf);
  if (mass <= 0.0) {
    return;
  }
  double ymin;
  double ymax;
  config_support(cf, ymin, ymax);
  // Outside the support the values are 0 or the mass; the series are
  // computed only for the y within it
  std::vector<std::size_t> idx;
  std::vector<double> yin;
  for (std::size_t i = 0; i < ny; ++i) {
    if (y[i] < ymin) {
      out[i] = 0.0;
    } else if (y[i] >= ymax) {
      out[i] = mass;
    } else {
      idx.push_back(i);
      yin.push_back(y[i]);
    }
  }
  const std::size_t nin = yin.size();
  if (nin == 0) {
    return;
  }
  std::vector<double> v(nin, 0.0);
  std::vector<LowTerm> lt;
  bool rest;
  low_terms(cf, lt, rest);
  double low_m = 0.0;
  for (std::size_t t = 0; t < lt.size(); ++t) {
    low_m += low_mass(lt[t]);
    for (std::size_t i = 0; i < nin; ++i) {
      v[i] += low_cdf(lt[t], yin[i]);
    }
  }
  const double rem_m = mass - low_m;
  if (rest && rem_m > 0.0 && ymax > ymin) {
    const double delta = 2.0 * kPi / (1.0001 * (ymax - ymin));
    std::vector<double> sum;
    remainder_series(cf, lt, delta, yin, sum, dg, stop);
    for (std::size_t i = 0; i < nin; ++i) {
      v[i] += 0.5 * rem_m - sum[i] / kPi;
    }
  }
  for (std::size_t i = 0; i < nin; ++i) {
    out[idx[i]] = std::min(std::max(v[i], 0.0), mass);
  }
}

// ------------------------------------------------------------- criteria
// A half-line of beta_t (the posterior rate of the treatment hazard):
// {beta_t >= v} if upper, {beta_t <= v} otherwise.
struct Half {
  double v;
  bool upper;
};

struct Model {
  int effect;       // 0 = milestone survival difference, 1 = hazard ratio
  int control;      // 0 = concurrent, 1 = external or hypothetical, 2 = fixed
  bool less;        // direction = "less"
  double t0;        // milestone
  double fixed;     // fixed control hazard (ratio) or milestone survival
  double q_go;
  double q_nogo;
  // Criteria of the plug-in estimates of a future study (fixed control
  // only): the posterior mean of the hazard in place of its quantile
  bool plugin;
};

// Ends of the half-lines (kappa) of the hazard ratio with a concurrent
// control, kept by (pair of thresholds, criterion, d_t, d_c)
typedef std::tuple<int, int, int, int> HalfKey;
typedef std::map<HalfKey, Half> HalfCache;

// tail = 0: P(theta <= q) >= p; tail = 1: P(theta > q) >= p
// (with P(theta < q) = P(theta <= q), the distributions being continuous)
// for a fixed control or a control with known posterior (a_c, b_c).
Half half_line(const Model &md, double q, int tail, double p, double a_t,
               double a_c, double b_c, Diag &dg) {
  Half h;
  if (p <= 0.0) {
    // Always met
    h.v = 0.0;
    h.upper = true;
    return h;
  }
  if (md.effect == 1) {
    // P(HR <= q) increases with beta_t
    if (md.control == 2) {
      const double lam0 = md.fixed;
      h.upper = tail == 0;
      h.v = (md.plugin ? a_t : R::qgamma(p, a_t, 1.0, tail == 0 ? 1 : 0, 0)) /
        (q * lam0);
    } else {
      h.upper = tail == 0;
      h.v = R::qf(p, 2.0 * a_t, 2.0 * a_c, tail == 0 ? 1 : 0, 0) * a_t *
        b_c / (q * a_c);
    }
    return h;
  }
  // Milestone survival: P(theta <= q) decreases with beta_t
  h.upper = tail == 1;
  if (md.control == 2) {
    const double x = q + md.fixed;
    if (x <= 0.0 || x >= 1.0) {
      // P(theta <= q) is 0 (x <= 0) or 1 (x >= 1)
      const bool met = (tail == 0) == (x >= 1.0);
      h.upper = true;
      h.v = met ? 0.0 : kInf;
      return h;
    }
    const double c = -std::log(x) / md.t0;
    h.v = (md.plugin ? a_t : R::qgamma(p, a_t, 1.0, tail == 1 ? 1 : 0, 0)) /
      c;
    return h;
  }
  // Control with known posterior: root finding with psurvdiff in log
  // beta_t, starting from the treatment rate that gives the treatment the
  // posterior mean hazard of the control
  auto f = [&](double lb) {
    const double b = std::exp(lb);
    const double v = tail == 1 ?
      psurvdiff_upper_one(q, md.t0, a_t, b, a_c, b_c, dg.max_abserr,
                          dg.max_ier) :
      psurvdiff_upper_one(-q, md.t0, a_c, b_c, a_t, b, dg.max_abserr,
                          dg.max_ier);
    return v - p;
  };
  // f increases with beta_t for tail = 1 and decreases for tail = 0
  const bool inc = tail == 1;
  const double centre = std::log(a_t * b_c / a_c);
  const double lim_lo = centre - 60.0;
  const double lim_hi = centre + 60.0;
  double width = 0.25;
  double lo = centre - width;
  double hi = centre + width;
  double flo = f(lo);
  double fhi = f(hi);
  // The root is below lo if f(lo) is already on the far side
  while ((flo > 0.0) == (fhi > 0.0) && flo != 0.0 && fhi != 0.0) {
    const bool root_above = inc ? fhi < 0.0 : fhi > 0.0;
    width *= 2.0;
    if (root_above) {
      if (hi >= lim_hi) {
        break;
      }
      lo = hi;
      flo = fhi;
      hi = std::min(lim_hi, hi + width);
      fhi = f(hi);
    } else {
      if (lo <= lim_lo) {
        break;
      }
      hi = lo;
      fhi = flo;
      lo = std::max(lim_lo, lo - width);
      flo = f(lo);
    }
  }
  if ((flo > 0.0) == (fhi > 0.0) && flo != 0.0 && fhi != 0.0) {
    // No sign change within the limits: always or never met
    h.upper = true;
    h.v = flo > 0.0 ? 0.0 : kInf;
    return h;
  }
  h.v = std::exp(brent_root(f, lo, hi, flo, fhi));
  return h;
}

// The Go and NoGo half-lines are of opposite types (or degenerate: always
// or never met); both criteria are met where they overlap, and then their
// union is everything, so that P(both) = P(Go) + P(NoGo) - mass.
bool overlaps(const Half &hg, const Half &hn, double pg, double pn) {
  if (hg.upper && !hn.upper) {
    return hg.v <= hn.v;
  }
  if (!hg.upper && hn.upper) {
    return hn.v <= hg.v;
  }
  return pg > 0.0 && pn > 0.0;
}

// Probability of a half-line of E_t = beta_t - b_t given P(E_t <= y)
double prob_half(const Half &h, double cdf_at, double mass, double b_t) {
  const double y = h.v - b_t;
  if (h.upper) {
    if (!std::isfinite(h.v)) {
      return 0.0;
    }
    return y <= 0.0 ? mass : mass - cdf_at;
  }
  if (!std::isfinite(h.v)) {
    return mass;
  }
  return y < 0.0 ? 0.0 : cdf_at;
}

// P(at least k events among the subjects at calendar time s), from the
// probabilities of an event of a subject of each group (independent
// binomial numbers of events)
double prob_events_at_least(int n_t, double p_t, int n_c, double p_c, int k) {
  std::vector<double> ft(n_t + 1);
  std::vector<double> fc(n_c + 1);
  for (int d = 0; d <= n_t; ++d) {
    ft[d] = R::dbinom(d, n_t, std::min(1.0, std::max(0.0, p_t)), 0);
  }
  for (int d = 0; d <= n_c; ++d) {
    fc[d] = R::dbinom(d, n_c, std::min(1.0, std::max(0.0, p_c)), 0);
  }
  double below = 0.0;
  for (int a = 0; a <= n_t; ++a) {
    for (int b = 0; b <= n_c && a + b < k; ++b) {
      below += ft[a] * fc[b];
    }
  }
  return std::max(0.0, 1.0 - below);
}

double event_prob(const Conduct &cd, double lam, double tau) {
  Comp ev;
  Comp ce;
  double atom;
  build_subject(cd, lam, tau, ev, ce, NULL, atom);
  return ev.mass;
}

// Gauss-Kronrod rule with 21 points and the embedded Gauss rule with 10
// points (QUADPACK qk21): abscissae on [0, 1] of the Kronrod rule (the
// odd-numbered ones, from 0, are those of the Gauss rule) and weights.
const double kXgk[11] = {
  0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
  0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
  0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
  0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
  0.294392862701460198131126603103866, 0.148874338981631210884826001129720,
  0.0};
const double kWgk[11] = {
  0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
  0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
  0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
  0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
  0.142775938577060080797094273138717, 0.147739104901338491374841515972068,
  0.149445554002916905664936468389821};
const double kWg[5] = {
  0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
  0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
  0.295524224714752870173892994651338};

// Analysis at the k-th event: integral over its calendar time s, and the
// complete follow-up when fewer than k events occur. add(cf, d_t, d_c, w)
// adds a configuration with weight w to the current accumulators;
// start() makes zeroed accumulators current, take(v) copies them to v and
// makes the accumulators of the result current again, and put(v) adds v to
// the latter. The integral over s is computed by adaptive Gauss-Kronrod
// quadrature (bisection of the interval with the largest error estimate
// until the sum of the estimates is below tol): the probabilities given s
// change smoothly with s except at points that depend on the bounds of the
// criteria, which are not known in advance.
template <class Add, class Start, class Take, class Put>
void add_cut_events(const Conduct &cd, int n_t, int n_c, double lam_t,
                    double lam_c, int k, double tol, Add &add, Start &start,
                    Take &take, Put &put, Diag &dg) {
  const bool conc = n_c > 0;
  // P(S <= s) and P(S < infinity)
  auto cdf_s = [&](double s) {
    return prob_events_at_least(n_t, event_prob(cd, lam_t, s), n_c,
                                conc ? event_prob(cd, lam_c, s) : 0.0, k);
  };
  const double p_fin = cdf_s(kInf);
  // Range of s outside which the probability is negligible
  double hi = cd.acc_time.back() + 1.0;
  for (int it = 0; it < 200 && p_fin - cdf_s(hi) > 1e-15; ++it) {
    hi *= 2.0;
  }
  double lo = 0.0;
  {
    double a = 0.0;
    double b = hi;
    for (int it = 0; it < 100; ++it) {
      const double m = 0.5 * (a + b);
      if (cdf_s(m) < 1e-16) {
        a = m;
      } else {
        b = m;
      }
    }
    lo = a;
  }
  {
    double a = lo;
    double b = hi;
    for (int it = 0; it < 100; ++it) {
      const double m = 0.5 * (a + b);
      if (p_fin - cdf_s(m) > 1e-15) {
        a = m;
      } else {
        b = m;
      }
    }
    hi = b;
  }
  // Breakpoints of the integrand: accrual boundaries plus dropout
  // breakpoints
  std::vector<double> cut;
  cut.push_back(lo);
  cut.push_back(hi);
  for (std::size_t i = 0; i < cd.acc_time.size(); ++i) {
    for (std::size_t j = 0; j < cd.drop_start.size(); ++j) {
      const double v = cd.acc_time[i] + cd.drop_start[j];
      if (v > lo && v < hi) {
        cut.push_back(v);
      }
    }
  }
  for (int i = 1; i < 4; ++i) {
    cut.push_back(lo + (hi - lo) * i / 4.0);
  }
  std::sort(cut.begin(), cut.end());
  cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
  Comp ev_t;
  Comp ce_t;
  Comp sp_t;
  Comp ev_c;
  Comp ce_c;
  Comp sp_c;
  double at_t = 0.0;
  double at_c = 0.0;
  const double cc = -1.0;
  // Probabilities given that the k-th event is at s, times its density
  auto f_at = [&](double s, std::vector<double> &val) {
    build_subject(cd, lam_t, s, ev_t, ce_t, &sp_t, at_t);
    if (conc) {
      build_subject(cd, lam_c, s, ev_c, ce_c, &sp_c, at_c);
    }
    start();
    for (int d_t = std::max(0, k - n_c); d_t <= std::min(k, n_t); ++d_t) {
      const int d_c = k - d_t;
      for (int grp = 0; grp < 2; ++grp) {
        // The subject with the event at s is in the treatment group
        // (grp = 0) or the control group (grp = 1)
        if ((grp == 0 && d_t == 0) || (grp == 1 && d_c == 0)) {
          continue;
        }
        Config cf;
        if (grp == 0) {
          cf.logw = std::log(static_cast<double>(n_t)) +
            lchoose(n_t - 1, d_t - 1) + (conc ? lchoose(n_c, d_c) : 0.0);
          cf.slots.push_back(Slot{&sp_t, 1.0, 1});
          cf.slots.push_back(Slot{&ev_t, 1.0, d_t - 1});
        } else {
          cf.logw = std::log(static_cast<double>(n_c)) +
            lchoose(n_t, d_t) + lchoose(n_c - 1, d_c - 1);
          cf.slots.push_back(Slot{&ev_t, 1.0, d_t});
        }
        cf.cens.push_back(CensSlot{&ce_t, at_t, 1.0, n_t - d_t});
        if (conc) {
          if (grp == 1) {
            cf.slots.push_back(Slot{&sp_c, cc, 1});
            cf.slots.push_back(Slot{&ev_c, cc, d_c - 1});
          } else {
            cf.slots.push_back(Slot{&ev_c, cc, d_c});
          }
          cf.cens.push_back(CensSlot{&ce_c, at_c, cc, n_c - d_c});
        }
        if (config_mass(cf) < kMassMin) {
          continue;
        }
        add(cf, d_t, d_c, 1.0);
      }
    }
    take(val);
  };
  // Gauss-Kronrod rule on [a, b]: the integral (Kronrod) and the largest
  // difference from the Gauss rule over the probabilities
  struct Piece {
    double a;
    double b;
    double err;
    std::vector<double> val;
  };
  std::vector<double> f1;
  std::vector<double> f2;
  auto gk21 = [&](double a, double b, Piece &pc) {
    const double c = 0.5 * (a + b);
    const double h = 0.5 * (b - a);
    f_at(c, f1);
    const std::size_t m = f1.size();
    std::vector<double> rk(m);
    std::vector<double> rg(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      rk[i] = kWgk[10] * f1[i];
    }
    for (int j = 0; j < 10; ++j) {
      f_at(c - h * kXgk[j], f1);
      f_at(c + h * kXgk[j], f2);
      for (std::size_t i = 0; i < m; ++i) {
        const double sum = f1[i] + f2[i];
        rk[i] += kWgk[j] * sum;
        if (j % 2 == 1) {
          rg[i] += kWg[j / 2] * sum;
        }
      }
    }
    pc.a = a;
    pc.b = b;
    pc.err = 0.0;
    pc.val.assign(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      pc.val[i] = h * rk[i];
      pc.err = std::max(pc.err, std::fabs(h * (rk[i] - rg[i])));
    }
  };
  std::vector<Piece> pieces(cut.size() - 1);
  double err = 0.0;
  for (std::size_t seg = 0; seg + 1 < cut.size(); ++seg) {
    gk21(cut[seg], cut[seg + 1], pieces[seg]);
    err += pieces[seg].err;
  }
  // At most 500 pieces (10500 points); pieces shorter than 1e-9 of the
  // range are not bisected
  const double min_len = 1e-9 * (hi - lo);
  while (err > tol && pieces.size() < 500) {
    std::size_t worst = pieces.size();
    double e_max = -1.0;
    for (std::size_t i = 0; i < pieces.size(); ++i) {
      if (pieces[i].b - pieces[i].a > min_len && pieces[i].err > e_max) {
        e_max = pieces[i].err;
        worst = i;
      }
    }
    if (worst == pieces.size()) {
      break;  // # nocov
    }
    const double a = pieces[worst].a;
    const double b = pieces[worst].b;
    const double m = 0.5 * (a + b);
    Piece left;
    Piece right;
    gk21(a, m, left);
    gk21(m, b, right);
    pieces[worst] = left;
    pieces.push_back(right);
    err = 0.0;
    for (std::size_t i = 0; i < pieces.size(); ++i) {
      err += pieces[i].err;
    }
  }
  if (err > tol) {
    dg.s_unconverged = true;  // # nocov
  }
  for (std::size_t i = 0; i < pieces.size(); ++i) {
    put(pieces[i].val);
  }
  if (1.0 - p_fin > 1e-15) {
    // Fewer than k events: all subjects followed to their event or dropout
    build_subject(cd, lam_t, kInf, ev_t, ce_t, NULL, at_t);
    if (conc) {
      build_subject(cd, lam_c, kInf, ev_c, ce_c, NULL, at_c);
    }
    for (int d_t = 0; d_t <= n_t && d_t < k; ++d_t) {
      for (int d_c = 0; d_c <= n_c && d_t + d_c < k; ++d_c) {
        Config cf;
        cf.logw = lchoose(n_t, d_t) + (conc ? lchoose(n_c, d_c) : 0.0);
        cf.slots.push_back(Slot{&ev_t, 1.0, d_t});
        cf.cens.push_back(CensSlot{&ce_t, at_t, 1.0, n_t - d_t});
        if (conc) {
          cf.slots.push_back(Slot{&ev_c, cc, d_c});
          cf.cens.push_back(CensSlot{&ce_c, at_c, cc, n_c - d_c});
        }
        if (config_mass(cf) < kMassMin) {
          continue;
        }
        add(cf, d_t, d_c, 1.0);
      }
    }
  }
}

// ------------------------ milestone survival with a concurrent control
// With a concurrent control group, a criterion on the difference of the
// milestone survival probabilities is met on a set {beta_t >= B(beta_c)}
// (upper) or {beta_t <= B(beta_c)} (lower) of the posterior rates of the
// hazards, with B increasing in beta_c. With q = 0 it is the criterion on
// the hazard ratio with threshold 1, and B is linear. Otherwise B is found
// by root finding with psurvdiff() and interpolated by Chebyshev
// polynomials in log beta_c on the range where both groups have
// non-negligible probability. Given the numbers of events, the probability
// is the integral over the total observed time E_c of the control group of
// its density times the probability of the set for the treatment group,
// computed by adaptive Gauss-Kronrod quadrature.

// In-place discrete Fourier transform a_j <- sum_k a_k exp(-2 pi i j k / n)
// (radix 2, n a power of 2; twiddle factors computed directly)
// Unit complex numbers exp(i t (j0 + j)), j = 0, ..., n - 1, into re and im:
// by the recurrence of a rotation, recomputed exactly every 32 steps (error
// of a few units in the last place)
void rotations(double t, double j0, std::size_t n, double *re, double *im) {
  const double cs = std::cos(t);
  const double sn = std::sin(t);
  double r = 1.0;
  double q = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    if (j % 32 == 0) {
      r = std::cos(t * (j0 + j));
      q = std::sin(t * (j0 + j));
    } else {
      const double r1 = r * cs - q * sn;
      q = r * sn + q * cs;
      r = r1;
    }
    re[j] = r;
    im[j] = q;
  }
}

// In-place radix-2 FFT, sum_k a_k exp(-2 pi i j k / n), of n (a power of
// 2) complex numbers given as interleaved real and imaginary parts, with
// plain arithmetic (the operators of std::complex are slow without
// optimization and check for infinite values)
void fft(std::vector<cplx> &a) {
  const std::size_t n = a.size();
  double *x = reinterpret_cast<double *>(a.data());
  for (std::size_t i = 1, j = 0; i < n; ++i) {
    std::size_t bit = n >> 1;
    for (; j & bit; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) {
      std::swap(x[2 * i], x[2 * j]);
      std::swap(x[2 * i + 1], x[2 * j + 1]);
    }
  }
  std::vector<double> wr(n / 2);
  std::vector<double> wi(n / 2);
  rotations(-2.0 * kPi / n, 0.0, n / 2, wr.data(), wi.data());
  for (std::size_t len = 2; len <= n; len <<= 1) {
    const std::size_t half = len / 2;
    const std::size_t stride = n / len;
    for (std::size_t i = 0; i < n; i += len) {
      double *u = x + 2 * i;
      double *v = x + 2 * (i + half);
      for (std::size_t j = 0; j < half; ++j) {
        const double c = wr[j * stride];
        const double d = wi[j * stride];
        const double vr = v[2 * j] * c - v[2 * j + 1] * d;
        const double vi = v[2 * j] * d + v[2 * j + 1] * c;
        const double ur = u[2 * j];
        const double ui = u[2 * j + 1];
        u[2 * j] = ur + vr;
        u[2 * j + 1] = ui + vi;
        v[2 * j] = ur - vr;
        v[2 * j + 1] = ui - vi;
      }
    }
  }
}

// Distribution of Y = the total observed time of a configuration with all
// coefficients 1, for evaluation at many points: the terms with at most
// two continuous components directly, the series of the remainder (to
// terms below 1e-13) summed directly (few terms) or computed on a grid by
// the FFT and interpolated by the 8-point Lagrange formula (the truncated
// series is a trigonometric polynomial, sampled at 4 points per period of
// its highest frequency).
struct ConfigTab {
  double mass;
  double ymin;
  double ymax;
  double delta;
  double rem_m;
  std::vector<LowTerm> lt;
  bool rest;
  std::vector<cplx> phi;
  bool grid;
  bool density;
  double h;
  std::vector<double> sc;
  std::vector<double> sd;
};

void tab_init(ConfigTab &tb, const Config &cf, bool density, Diag &dg) {
  tb.mass = config_mass(cf);
  tb.grid = false;
  tb.density = density;
  tb.phi.clear();
  tb.sc.clear();
  tb.sd.clear();
  tb.rem_m = 0.0;
  config_support(cf, tb.ymin, tb.ymax);
  low_terms(cf, tb.lt, tb.rest);
  if (!(tb.mass > 0.0)) {
    return;
  }
  double low_m = 0.0;
  for (std::size_t t = 0; t < tb.lt.size(); ++t) {
    low_m += low_mass(tb.lt[t]);
  }
  tb.rem_m = tb.mass - low_m;
  if (!(tb.rest && tb.rem_m > 0.0 && tb.ymax > tb.ymin)) {
    tb.rem_m = 0.0;
    return;
  }
  tb.delta = 2.0 * kPi / (1.0001 * (tb.ymax - tb.ymin));
  auto sink = [&](int, const cplx &v) { tb.phi.push_back(v); };
  remainder_loop(cf, tb.lt, tb.delta, sink, dg, 1e-13);
  const std::size_t nk = tb.phi.size();
  if (nk <= 16) {
    return;
  }
  std::size_t n = 1024;
  while (n < 4 * nk) {
    n <<= 1;
  }
  tb.grid = true;
  tb.h = 2.0 * kPi / tb.delta / n;
  // Coefficients phi_k exp(-i (k + 1/2) delta ymin), divided by k + 1/2 for
  // the distribution function
  std::vector<double> rr(std::max(nk, n));
  std::vector<double> ri(std::max(nk, n));
  rotations(-tb.delta * tb.ymin, 0.5, nk, rr.data(), ri.data());
  std::vector<cplx> ac(n, cplx(0.0, 0.0));
  std::vector<cplx> ad;
  if (density) {
    ad.assign(n, cplx(0.0, 0.0));
  }
  for (std::size_t k = 0; k < nk; ++k) {
    const double pr = tb.phi[k].real();
    const double pi = tb.phi[k].imag();
    const double vr = pr * rr[k] - pi * ri[k];
    const double vi = pr * ri[k] + pi * rr[k];
    const double kh = k + 0.5;
    ac[k] = cplx(vr / kh, vi / kh);
    if (density) {
      ad[k] = cplx(vr, vi);
    }
  }
  fft(ac);
  if (density) {
    fft(ad);
  }
  // Factors exp(-i pi j / n) of the grid points
  rotations(-kPi / n, 0.0, n, rr.data(), ri.data());
  tb.sc.resize(n);
  if (density) {
    tb.sd.resize(n);
  }
  for (std::size_t j = 0; j < n; ++j) {
    tb.sc[j] = rr[j] * ac[j].imag() + ri[j] * ac[j].real();
    if (density) {
      tb.sd[j] = rr[j] * ad[j].real() - ri[j] * ad[j].imag();
    }
  }
  tb.phi.clear();
}

// Sums of the series (distribution function: Im / (k + 1/2); density: Re)
// at the points y
void tab_sums(const ConfigTab &tb, const std::vector<double> &y,
              bool density, std::vector<double> &out) {
  const std::size_t ny = y.size();
  out.assign(ny, 0.0);
  if (tb.grid) {
    if (density && !tb.density) {
      // # nocov start
      Rcpp::stop("Internal error: the density of a configuration was not "
                 "tabulated.");
      // # nocov end
    }
    const std::vector<double> &s = density ? tb.sd : tb.sc;
    const int n = static_cast<int>(s.size());
    // Barycentric weights of 8 equispaced points
    const double bw[8] = {1.0, -7.0, 21.0, -35.0, 35.0, -21.0, 7.0, -1.0};
    for (std::size_t i = 0; i < ny; ++i) {
      const double x = (y[i] - tb.ymin) / tb.h;
      const int j0 = static_cast<int>(std::floor(x)) - 3;
      double num = 0.0;
      double den = 0.0;
      bool exact = false;
      for (int m = 0; m < 8; ++m) {
        int j = j0 + m;
        double sg = 1.0;
        while (j < 0) {
          j += n;
          sg = -sg;
        }
        while (j >= n) {
          j -= n;
          sg = -sg;
        }
        const double d = x - (j0 + m);
        if (d == 0.0) {
          out[i] = sg * s[j];
          exact = true;
          break;
        }
        num += bw[m] / d * sg * s[j];
        den += bw[m] / d;
      }
      if (!exact) {
        out[i] = num / den;
      }
    }
    return;
  }
  const double delta = tb.delta;
  for (std::size_t i = 0; i < ny; ++i) {
    const cplx step = std::polar(1.0, -delta * y[i]);
    cplx rot(0.0, 0.0);
    double sum = 0.0;
    for (std::size_t k = 0; k < tb.phi.size(); ++k) {
      const double kh = k + 0.5;
      if (k % 64 == 0) {
        rot = std::polar(1.0, -kh * delta * y[i]);
      } else {
        rot *= step;
      }
      const cplx v = tb.phi[k] * rot;
      sum += density ? v.real() : v.imag() / kh;
    }
    out[i] = sum;
  }
}

// P(Y <= y) at the points y
void tab_cdf(const ConfigTab &tb, const std::vector<double> &y,
             std::vector<double> &out) {
  const std::size_t ny = y.size();
  out.assign(ny, 0.0);
  if (!(tb.mass > 0.0)) {
    return;
  }
  for (std::size_t t = 0; t < tb.lt.size(); ++t) {
    for (std::size_t i = 0; i < ny; ++i) {
      out[i] += low_cdf(tb.lt[t], y[i]);
    }
  }
  if (tb.rem_m > 0.0) {
    std::vector<double> sum;
    tab_sums(tb, y, false, sum);
    for (std::size_t i = 0; i < ny; ++i) {
      out[i] += 0.5 * tb.rem_m - sum[i] / kPi;
    }
  }
  for (std::size_t i = 0; i < ny; ++i) {
    if (y[i] < tb.ymin) {
      out[i] = 0.0;
    } else if (y[i] >= tb.ymax) {
      out[i] = tb.mass;
    } else {
      out[i] = std::min(std::max(out[i], 0.0), tb.mass);
    }
  }
}

// Density of one component at x
double comp_density(const Comp &cp, double x) {
  double out = 0.0;
  for (std::size_t i = 0; i < cp.p.size(); ++i) {
    if (x > cp.p[i].a && x < cp.p[i].b) {
      out += piece_density(cp.p[i], x);
    }
  }
  return out;
}

// Density of x1 + x2 at y for two independent components
double two_density(const Comp &c1, const Comp &c2, double y) {
  const std::vector<double> &gx = gl_nodes(24, false);
  const std::vector<double> &gw = gl_nodes(24, true);
  double out = 0.0;
  for (std::size_t i = 0; i < c1.p.size(); ++i) {
    const Piece &p1 = c1.p[i];
    for (std::size_t j = 0; j < c2.p.size(); ++j) {
      const Piece &p2 = c2.p[j];
      const double lo = std::max(p1.a, y - p2.b);
      const double hi = std::min(p1.b, y - p2.a);
      if (!(hi > lo)) {
        continue;
      }
      const double half = 0.5 * (hi - lo);
      const double mid = 0.5 * (hi + lo);
      for (std::size_t g = 0; g < gx.size(); ++g) {
        const double x = mid + half * gx[g];
        out += half * gw[g] * piece_density(p1, x) * piece_density(p2, y - x);
      }
    }
  }
  return out;
}

// Density of the continuous part of Y at the points y
void tab_density(const ConfigTab &tb, const std::vector<double> &y,
                 std::vector<double> &out) {
  const std::size_t ny = y.size();
  out.assign(ny, 0.0);
  if (!(tb.mass > 0.0)) {
    return;
  }
  for (std::size_t t = 0; t < tb.lt.size(); ++t) {
    const LowTerm &lt = tb.lt[t];
    if (lt.comp.size() == 1) {
      for (std::size_t i = 0; i < ny; ++i) {
        out[i] += lt.w * comp_density(*lt.comp[0], y[i]);
      }
    } else if (lt.comp.size() == 2) {
      for (std::size_t i = 0; i < ny; ++i) {
        out[i] += lt.w * two_density(*lt.comp[0], *lt.comp[1], y[i]);
      }
    }
  }
  if (tb.rem_m > 0.0) {
    std::vector<double> sum;
    tab_sums(tb, y, true, sum);
    for (std::size_t i = 0; i < ny; ++i) {
      out[i] += tb.delta / kPi * sum[i];
    }
  }
  for (std::size_t i = 0; i < ny; ++i) {
    out[i] = (y[i] <= tb.ymin || y[i] >= tb.ymax) ? 0.0 :
      std::max(out[i], 0.0);
  }
}

// Range [lo, hi] of [0, top] outside of which the distribution function
// (from off to off + mass) is within eps * mass of its limits
void quantile_range(const ConfigTab &tb, double off, double mass, double top,
                    double eps, double &lo, double &hi) {
  const int ng = 32;
  std::vector<double> g(ng + 1);
  for (int i = 0; i <= ng; ++i) {
    g[i] = top * i / ng;
  }
  std::vector<double> v;
  tab_cdf(tb, g, v);
  const double v_lo = off + eps * mass;
  const double v_hi = off + (1.0 - eps) * mass;
  int i_lo = -1;
  int i_hi = ng;
  for (int i = 0; i <= ng; ++i) {
    if (v[i] <= v_lo) {
      i_lo = i;
    }
  }
  for (int i = ng; i >= 0; --i) {
    if (v[i] >= v_hi) {
      i_hi = i;
    }
  }
  std::vector<double> one(1);
  std::vector<double> w;
  if (i_lo < 0) {
    lo = 0.0;
  } else if (i_lo == ng) {
    lo = top;  // # nocov
  } else {
    double a = g[i_lo];
    double b = g[i_lo + 1];
    for (int it = 0; it < 60 && b - a > 1e-12 * top; ++it) {
      one[0] = 0.5 * (a + b);
      tab_cdf(tb, one, w);
      if (w[0] <= v_lo) {
        a = one[0];
      } else {
        b = one[0];
      }
    }
    lo = a;
  }
  if (i_hi == 0) {
    hi = 0.0;
  } else {
    double a = g[i_hi - 1];
    double b = g[i_hi];
    for (int it = 0; it < 60 && b - a > 1e-12 * top; ++it) {
      one[0] = 0.5 * (a + b);
      tab_cdf(tb, one, w);
      if (w[0] >= v_hi) {
        b = one[0];
      } else {
        a = one[0];
      }
    }
    hi = b;
  }
  hi = std::max(hi, lo);
}

// A criterion of a configuration: B(beta_c) = kappa beta_c (linear) or the
// root in beta_t of P(theta > q) = p (tail = 1, upper) or P(theta <= q) = p
// (tail = 0, lower) with posterior shapes a_t and a_c.
struct MsCrit {
  bool linear;
  bool upper;
  double kappa;
  double q;
  int tail;
  double p;
  double a_t;
  double a_c;
};

// Chebyshev interpolant on [lo, hi] (log beta_c) of R = B / (B + s)
// (inv = false) or of V = s / B (inv = true, used near a value of beta_c
// where B becomes infinite and V vanishes linearly)
struct MsCheb {
  double lo;
  double hi;
  double s;
  bool inv;
  std::vector<double> c;
};

// The criterion is met at (b_t, b_c) if the value is >= 0
double ms_f(const Model &md, const MsCrit &cr, double b_t, double b_c,
            Diag &dg) {
  const double v = cr.tail == 1 ?
    psurvdiff_upper_one(cr.q, md.t0, cr.a_t, b_t, cr.a_c, b_c,
                        dg.max_abserr, dg.max_ier) :
    psurvdiff_upper_one(-cr.q, md.t0, cr.a_c, b_c, cr.a_t, b_t,
                        dg.max_abserr, dg.max_ier);
  return v - cr.p;
}

// B(b_c) in [lo, hi], where it is known to lie, from the guess g with an
// error of about dx in log beta_t; slope: the derivative of ms_f() in log
// beta_t near the root (0 if unknown), updated on return. Secant steps
// (the first with the slope) are taken while they stay within the known
// bracket and stop when the estimated distance to the root is below 1e-12;
// otherwise the root is bracketed and found by Brent's method.
double ms_root_t(const Model &md, const MsCrit &cr, double b_c, double lo,
                 double hi, double g, double dx, double &slope, Diag &dg) {
  auto f = [&](double lb) { return ms_f(md, cr, std::exp(lb), b_c, dg); };
  const double a = std::log(lo);
  const double b = std::log(hi);
  if (!(b > a)) {
    return lo;
  }
  const double xtol = 1e-12;
  double x0 = std::min(std::max(std::log(g), a), b);
  double f0 = f(x0);
  if (f0 == 0.0) {
    return std::exp(x0);
  }
  // f increases with log beta_t (upper) or decreases (lower); the bracket
  // [xa, xb] of the root, with f(xa) and f(xb) of opposite signs when known
  const double sg = cr.upper ? 1.0 : -1.0;
  double xa = a;
  double xb = b;
  bool fa_known = false;
  bool fb_known = false;
  double fa = 0.0;
  double fb = 0.0;
  auto narrow = [&](double x, double fx) {
    if (sg * fx < 0.0) {
      if (!fa_known || x > xa) {
        xa = x;
        fa = fx;
        fa_known = true;
      }
    } else if (!fb_known || x < xb) {
      xb = x;
      fb = fx;
      fb_known = true;
    }
  };
  narrow(x0, f0);
  if (sg * slope > 0.0) {
    double xp = x0;
    double fp = f0;
    double sl = slope;
    for (int it = 0; it < 10; ++it) {
      const double x1 = xp - fp / sl;
      if (!(x1 > xa && x1 < xb)) {
        break;
      }
      const double f1 = f(x1);
      narrow(x1, f1);
      if (f1 == 0.0) {
        return std::exp(x1);
      }
      if (f1 == fp) {
        break;
      }
      // Secant slope through the last two points: the distance to the
      // root is estimated with it
      sl = (f1 - fp) / (x1 - xp);
      if (!(sg * sl > 0.0)) {
        break;
      }
      if (std::fabs(f1 / sl) < xtol) {
        slope = sl;
        return std::exp(x1);
      }
      xp = x1;
      fp = f1;
    }
  }
  // Bracket by steps growing from dx from the known end, then Brent
  if (!(fa_known && fb_known)) {
    const bool above = fa_known;
    double xs = above ? xa : xb;
    double fs = above ? fa : fb;
    double step = std::max(dx, 1e-12 * (1.0 + std::fabs(x0)));
    for (int it = 0; it < 200; ++it) {
      const double x1 = above ? std::min(b, xs + step) : std::max(a, xs - step);
      const double f1 = f(x1);
      if ((f1 > 0.0) != (fs > 0.0) || f1 == 0.0) {
        narrow(x1, f1);
        narrow(xs, fs);
        break;
      }
      if (x1 == a || x1 == b) {
        return std::exp(x1);
      }
      narrow(x1, f1);
      xs = x1;
      fs = f1;
      step *= 8.0;
    }
    if (!(fa_known && fb_known)) {
      return std::exp(xs);  // # nocov
    }
  }
  if (xb != xa) {
    slope = (fb - fa) / (xb - xa);
  }
  return std::exp(brent_root(f, xa, xb, fa, fb, xtol));
}

// beta_c with B(beta_c) = b_t in [lo, hi], with the values fa and fb of
// ms_f() at the ends (of opposite signs)
double ms_root_c(const Model &md, const MsCrit &cr, double b_t, double lo,
                 double hi, double fa, double fb, Diag &dg) {
  auto f = [&](double lc) { return ms_f(md, cr, b_t, std::exp(lc), dg); };
  return std::exp(brent_root(f, std::log(lo), std::log(hi), fa, fb));
}

double cheb_eval(const MsCheb &ch, double w) {
  const double t = std::min(1.0, std::max(-1.0,
    (2.0 * w - ch.lo - ch.hi) / (ch.hi - ch.lo)));
  double b1 = 0.0;
  double b2 = 0.0;
  for (int k = static_cast<int>(ch.c.size()) - 1; k >= 1; --k) {
    const double b0 = 2.0 * t * b1 - b2 + ch.c[k];
    b2 = b1;
    b1 = b0;
  }
  const double v = t * b1 - b2 + ch.c[0];
  if (ch.inv) {
    return ch.s / std::max(v, 1e-300);
  }
  const double r = std::min(std::max(v, 1e-300), 1.0 - 1e-16);
  return ch.s * r / (1.0 - r);
}

// The value interpolated (R or V) for B, and B for the value
double cheb_value(const MsCheb &ch, double b) {
  return ch.inv ? ch.s / b : b / (b + ch.s);
}

double cheb_b(const MsCheb &ch, double v) {
  if (ch.inv) {
    return ch.s / std::max(v, 1e-300);
  }
  const double r = std::min(std::max(v, 1e-300), 1.0 - 1e-16);
  return ch.s * r / (1.0 - r);
}

// Chebyshev coefficients of the values at the Lobatto points
// cos(pi j / n), j = 0..n
void cheb_coef(const std::vector<double> &v, std::vector<double> &c) {
  const int n = static_cast<int>(v.size()) - 1;
  c.assign(n + 1, 0.0);
  for (int k = 0; k <= n; ++k) {
    double sum = 0.0;
    for (int j = 0; j <= n; ++j) {
      const double w = (j == 0 || j == n) ? 0.5 : 1.0;
      sum += w * v[j] * std::cos(kPi * ((j * k) % (2 * n)) / n);
    }
    c[k] = 2.0 * sum / n;
  }
  c[0] *= 0.5;
  c[n] *= 0.5;
}

// beta_c beyond which the criterion is never met (upper) or always met
// (lower), where B becomes infinite (q > 0), or infinity
double ms_pole(const Model &md, const MsCrit &cr) {
  if (!(cr.q > 0.0 && cr.q < 1.0)) {
    return kInf;
  }
  // As beta_t increases, S_t tends to 1 and the criterion to
  // P(S_c < 1 - q) >= p (upper) or P(S_c >= 1 - q) >= p (lower), that is
  // P(lambda_c > c) >= p or P(lambda_c <= c) >= p, c = -log(1 - q) / t0
  const double c = -std::log1p(-cr.q) / md.t0;
  return R::qgamma(cr.p, cr.a_c, 1.0, cr.upper ? 0 : 1, 0) / c;
}

// Interpolants of B on [w_lo, w_hi] (log beta_c) with B(exp(w_lo)) = B_lo
// and B(exp(w_hi)) = B_hi, appended to out in increasing order: Lobatto
// points of degree 8, 16 and 32 until the last two coefficients are below
// tol (relative to B); otherwise the interval is halved.
void ms_build(const Model &md, const MsCrit &cr, double w_lo, double w_hi,
              double B_lo, double B_hi, double tol, std::vector<MsCheb> &out,
              Diag &dg, int depth) {
  MsCheb ch;
  ch.lo = w_lo;
  ch.hi = w_hi;
  // V = s / B when the pole is closer to the interval than its length
  ch.inv = std::log(ms_pole(md, cr)) - w_hi < w_hi - w_lo;
  ch.s = ch.inv ? B_lo : std::sqrt(B_lo * B_hi);
  // Tolerance for the interpolated value
  const double tv = ch.inv ? tol * B_lo / B_hi : 0.25 * tol;
  const double mid = 0.5 * (w_lo + w_hi);
  const double half = 0.5 * (w_hi - w_lo);
  // Values at the Lobatto points of degree n (index j: w = mid + half
  // cos(pi j / n), from w_hi to w_lo)
  int n = 8;
  std::vector<double> bv(n + 1, 0.0);
  bv[0] = B_hi;
  bv[n] = B_lo;
  double slope = 0.0;
  // First pass: points in increasing order of w, guessed by the polynomial
  // through the points known so far (in the interpolated value)
  {
    std::vector<double> kw;
    std::vector<double> kv;
    kw.push_back(w_lo);
    kv.push_back(cheb_value(ch, B_lo));
    kw.push_back(w_hi);
    kv.push_back(cheb_value(ch, B_hi));
    for (int j = n - 1; j >= 1; --j) {
      const double w = mid + half * std::cos(kPi * j / n);
      // Lagrange interpolation through the known points, and the change
      // when the last added point is left out (an error estimate)
      double g = 0.0;
      double g0 = 0.0;
      const std::size_t nk = kw.size();
      for (std::size_t a = 0; a < nk; ++a) {
        double la = 1.0;
        double la0 = 1.0;
        for (std::size_t b = 0; b < nk; ++b) {
          if (b != a) {
            la *= (w - kw[b]) / (kw[a] - kw[b]);
            if (b != nk - 1) {
              la0 *= (w - kw[b]) / (kw[a] - kw[b]);
            }
          }
        }
        g += la * kv[a];
        if (a != nk - 1) {
          g0 += la0 * kv[a];
        }
      }
      const double bg = cheb_b(ch, g);
      const double dx = nk > 2 ?
        std::min(0.1, std::fabs(std::log(cheb_b(ch, g0)) - std::log(bg))) :
        0.05;
      bv[j] = ms_root_t(md, cr, std::exp(w), bv[j + 1], B_hi,
                        std::min(std::max(bg, bv[j + 1]), B_hi),
                        std::max(dx, 1e-10), slope, dg);
      kw.push_back(w);
      kv.push_back(cheb_value(ch, bv[j]));
    }
  }
  std::vector<double> rv;
  for (;;) {
    rv.resize(n + 1);
    for (int j = 0; j <= n; ++j) {
      rv[j] = cheb_value(ch, bv[j]);
    }
    cheb_coef(rv, ch.c);
    const double err = std::fabs(ch.c[n]) + std::fabs(ch.c[n - 1]);
    if (err <= tv) {
      out.push_back(ch);
      return;
    }
    if (n >= 32) {
      break;
    }
    // Nested points of degree 2n: the new ones are at the odd indices
    std::vector<double> nb(2 * n + 1, 0.0);
    for (int j = 0; j <= n; ++j) {
      nb[2 * j] = bv[j];
    }
    const double dx = std::max(1e-12, 20.0 * err / tv * tol);
    for (int j = 2 * n - 1; j >= 1; j -= 2) {
      const double w = mid + half * std::cos(kPi * j / (2 * n));
      const double g = cheb_eval(ch, w);
      nb[j] = ms_root_t(md, cr, std::exp(w), nb[j + 1], nb[j - 1],
                        std::min(std::max(g, nb[j + 1]), nb[j - 1]), dx,
                        slope, dg);
    }
    bv.swap(nb);
    n *= 2;
  }
  if (depth >= 10) {
    dg.s_unconverged = true;  // # nocov
    out.push_back(ch);        // # nocov
    return;                   // # nocov
  }
  // Halves, with the value at the midpoint (index n / 2)
  ms_build(md, cr, w_lo, mid, B_lo, bv[n / 2], tol, out, dg, depth + 1);
  ms_build(md, cr, mid, w_hi, bv[n / 2], B_hi, tol, out, dg, depth + 1);
}

double ms_curve_eval(const std::vector<MsCheb> &cv, double w) {
  std::size_t lo = 0;
  std::size_t hi = cv.size();
  while (hi - lo > 1) {
    const std::size_t m = (lo + hi) / 2;
    if (cv[m].lo <= w) {
      lo = m;
    } else {
      hi = m;
    }
  }
  return cheb_eval(cv[lo], w);
}

// Interpolants of B kept for an analysis at an event, where the same
// criterion (numbers of events and thresholds) is needed at many analysis
// times: [wlo, whi] (log beta_c) is divided into leaves of width about 1/4,
// built when first needed. Beyond whi (q > 0) the bound is infinite or
// beyond any total time; below wlo it is not needed (beta_c >= b_c0).
struct MsCache {
  double wlo;
  double whi;
  double h;
  std::vector<std::vector<MsCheb> > leaf;
  std::vector<double> bnd;
  std::vector<char> bnd_known;
  double tol;
};

void ms_cache_init(const Model &md, const MsCrit &cr, double b_c0,
                   double ec_max, double tol, MsCache &cc) {
  cc.wlo = std::log(b_c0);
  double end = b_c0 + ec_max;
  const double pole = ms_pole(md, cr);
  if (std::isfinite(pole)) {
    end = std::min(end, pole * (1.0 - 1e-6));
  }
  cc.whi = std::max(std::log(end), cc.wlo);
  const int nb = std::max(1, static_cast<int>(std::ceil((cc.whi - cc.wlo) /
                                                        0.25)));
  cc.h = (cc.whi - cc.wlo) / nb;
  cc.leaf.assign(nb, std::vector<MsCheb>());
  cc.bnd.assign(nb + 1, 0.0);
  cc.bnd_known.assign(nb + 1, 0);
  cc.tol = tol;
}

// B at the leaf boundary i (root on a wide bracket, from the neighbour)
double ms_cache_bnd(const Model &md, const MsCrit &cr, MsCache &cc, int i,
                    Diag &dg) {
  if (!cc.bnd_known[i]) {
    const double w = cc.wlo + i * cc.h;
    double g = std::exp(w) * cr.a_t / cr.a_c;
    if (i > 0 && cc.bnd_known[i - 1]) {
      g = cc.bnd[i - 1];
    } else if (i < static_cast<int>(cc.bnd.size()) - 1 &&
               cc.bnd_known[i + 1]) {
      g = cc.bnd[i + 1];
    }
    double slope = 0.0;
    cc.bnd[i] = ms_root_t(md, cr, std::exp(w), 1e-10, 1e14, g, 0.5, slope,
                          dg);
    cc.bnd_known[i] = 1;
  }
  return cc.bnd[i];
}

double ms_cache_eval(const Model &md, const MsCrit &cr, MsCache &cc,
                     double w, Diag &dg) {
  const int nb = static_cast<int>(cc.leaf.size());
  if (!(cc.whi > cc.wlo)) {
    return ms_cache_bnd(md, cr, cc, 0, dg);  // # nocov
  }
  int i = static_cast<int>(std::floor((w - cc.wlo) / cc.h));
  i = std::min(std::max(i, 0), nb - 1);
  if (cc.leaf[i].empty()) {
    const double b0 = ms_cache_bnd(md, cr, cc, i, dg);
    const double b1 = ms_cache_bnd(md, cr, cc, i + 1, dg);
    ms_build(md, cr, cc.wlo + i * cc.h, cc.wlo + (i + 1) * cc.h, b0,
             std::max(b1, b0), cc.tol, cc.leaf[i], dg, 0);
  }
  return ms_curve_eval(cc.leaf[i], w);
}

// A criterion with its range: below e = ia, B(b_c0 + e) <= b_t0 + y_lo
// (the treatment probability of the set is that of E_t >= 0 or of none);
// above e = ib, B(b_c0 + e) >= b_t0 + y_hi; in between, B from the
// interpolants (curve) or from kappa (linear).
struct MsRange {
  MsCrit cr;
  double ia;
  double ib;
  std::vector<MsCheb> cv;
  MsCache *cache;
};

// Range of a criterion given the treatment range [y_lo, y_hi] and the
// control range [c_lo, c_hi]
void ms_range(const Model &md, MsRange &r, double b_t0, double b_c0,
              double y_lo, double y_hi, double c_lo, double c_hi,
              double tol, Diag &dg) {
  const MsCrit &cr = r.cr;
  r.cv.clear();
  if (cr.linear) {
    if (cr.kappa <= 0.0) {
      // B = 0: below everywhere
      r.ia = kInf;
      r.ib = kInf;
      return;
    }
    r.ia = (b_t0 + y_lo) / cr.kappa - b_c0;
    r.ib = (b_t0 + y_hi) / cr.kappa - b_c0;
    return;
  }
  const double t_lo = b_t0 + y_lo;
  const double t_hi = b_t0 + y_hi;
  const double c0 = b_c0 + c_lo;
  const double c1 = b_c0 + c_hi;
  if (r.cache != NULL) {
    // From the kept interpolants: B beyond the end of their range is
    // above every bound
    MsCache &cc = *r.cache;
    auto bval = [&](double bc) {
      const double w = std::log(bc);
      return w > cc.whi ? kInf : ms_cache_eval(md, cr, cc, w, dg);
    };
    const double B0 = bval(c0);
    const double B1 = bval(c1);
    if (B1 <= t_lo) {
      r.ia = kInf;
      r.ib = kInf;
      return;
    }
    if (B0 >= t_hi) {
      r.ia = -kInf;
      r.ib = -kInf;
      return;
    }
    // Bisection in log beta_c on the interpolants for the ends
    auto inv = [&](double bt) {
      double a = std::log(c0);
      double b = std::log(c1);
      for (int it = 0; it < 80 && b - a > 1e-15 * (1.0 + std::fabs(b));
           ++it) {
        const double m = 0.5 * (a + b);
        if (bval(std::exp(m)) <= bt) {
          a = m;
        } else {
          b = m;
        }
      }
      return std::exp(0.5 * (a + b));
    };
    r.ia = (B0 < t_lo ? inv(t_lo) : c0) - b_c0;
    r.ib = (B1 > t_hi ? inv(t_hi) : c1) - b_c0;
    return;
  }
  // below(b_c): B(b_c) <= t_lo; above(b_c): B(b_c) >= t_hi
  const double f_lo_c1 = ms_f(md, cr, t_lo, c1, dg);
  if (cr.upper ? f_lo_c1 >= 0.0 : f_lo_c1 < 0.0) {
    r.ia = kInf;
    r.ib = kInf;
    return;
  }
  const double f_hi_c0 = ms_f(md, cr, t_hi, c0, dg);
  if (cr.upper ? f_hi_c0 < 0.0 : f_hi_c0 >= 0.0) {
    r.ia = -kInf;
    r.ib = -kInf;
    return;
  }
  const double f_lo_c0 = ms_f(md, cr, t_lo, c0, dg);
  const bool below_c0 = cr.upper ? f_lo_c0 >= 0.0 : f_lo_c0 < 0.0;
  const double f_hi_c1 = ms_f(md, cr, t_hi, c1, dg);
  const bool above_c1 = cr.upper ? f_hi_c1 < 0.0 : f_hi_c1 >= 0.0;
  double ba = c0;
  double bb = c1;
  double B_a = t_lo;
  double B_b = t_hi;
  double slope = 0.0;
  if (below_c0) {
    ba = ms_root_c(md, cr, t_lo, c0, c1, f_lo_c0, f_lo_c1, dg);
  } else {
    B_a = ms_root_t(md, cr, c0, t_lo, t_hi, std::sqrt(t_lo * t_hi), 0.5,
                    slope, dg);
  }
  if (above_c1) {
    bb = ms_root_c(md, cr, t_hi, c0, c1, f_hi_c0, f_hi_c1, dg);
  } else {
    B_b = ms_root_t(md, cr, c1, t_lo, t_hi, std::sqrt(t_lo * t_hi), 0.5,
                    slope, dg);
  }
  r.ia = ba - b_c0;
  r.ib = bb - b_c0;
  if (bb > ba) {
    ms_build(md, cr, std::log(ba), std::log(bb), B_a, B_b, tol, r.cv, dg, 0);
  }
}

// y = B(b_c0 + e) - b_t0, or -1 / big outside the range
double ms_y(const Model &md, MsRange &r, double e, double b_t0,
            double b_c0, double big, Diag &dg) {
  if (e < r.ia) {
    return -1.0;
  }
  if (e > r.ib) {
    return big;
  }
  if (r.cr.linear) {
    return r.cr.kappa * (b_c0 + e) - b_t0;
  }
  if (r.cache != NULL) {
    const double w = std::log(b_c0 + e);
    return w > r.cache->whi ? big :
      ms_cache_eval(md, r.cr, *r.cache, w, dg) - b_t0;
  }
  if (r.cv.empty()) {
    return e <= r.ia ? -1.0 : big;  // # nocov
  }
  return ms_curve_eval(r.cv, std::log(b_c0 + e)) - b_t0;
}

// Adds the probabilities of meeting the Go criterion, the NoGo criterion
// and both for a configuration with d_t and d_c events (treatment slots
// with coefficient 1, control slots with negative coefficients).
void ms_concurrent(const Model &md, const Config &cf, int d_t, int d_c,
                   double wq, double a_t0, double b_t0, double a_c0,
                   double b_c0, const std::vector<double> &g_go,
                   const std::vector<double> &g_nogo, bool want_go,
                   bool want_nogo, bool want_both, int tail_go,
                   int tail_nogo, std::vector<double> &acc_go,
                   std::vector<double> &acc_nogo,
                   std::vector<double> &acc_both,
                   std::map<long, MsCache> *caches, double ec_max,
                   double tsc, HalfCache &hcache, Diag &dg) {
  Config ct;
  Config cc;
  ct.logw = cf.logw;
  cc.logw = 0.0;
  for (std::size_t i = 0; i < cf.slots.size(); ++i) {
    Slot sl = cf.slots[i];
    if (sl.coef > 0.0) {
      ct.slots.push_back(sl);
    } else {
      sl.coef = 1.0;
      cc.slots.push_back(sl);
    }
  }
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    CensSlot cs = cf.cens[i];
    if (cs.coef > 0.0) {
      ct.cens.push_back(cs);
    } else {
      cs.coef = 1.0;
      cc.cens.push_back(cs);
    }
  }
  const double m_t = config_mass(ct);
  const double m_c = config_mass(cc);
  const double m = m_t * m_c;
  // Configurations of negligible probability are skipped
  if (!(m > 1e-15)) {
    return;
  }
  // Point mass of E_c at 0 (no control subject enrolled)
  double atom0 = 0.0;
  {
    bool any = false;
    double la = 0.0;
    bool ok = true;
    for (std::size_t i = 0; i < cc.slots.size(); ++i) {
      any = any || cc.slots[i].count > 0;
    }
    for (std::size_t i = 0; i < cc.cens.size(); ++i) {
      if (cc.cens[i].count > 0) {
        if (cc.cens[i].atom <= 0.0) {
          ok = false;
        } else {
          la += cc.cens[i].count * std::log(cc.cens[i].atom);
        }
      }
    }
    if (!any && ok) {
      atom0 = std::exp(la);
    }
  }
  const double m_cont = std::max(0.0, m_c - atom0);
  ConfigTab tt;
  ConfigTab tc;
  // Only the distribution function of E_t is needed; E_c also needs its
  // density
  tab_init(tt, ct, false, dg);
  tab_init(tc, cc, true, dg);
  // Accuracy relative to the probability of the configuration: tails of
  // probability eps are neglected, the quadrature over E_c aims at 1e-11
  // and the interpolation of the bounds at a relative error of 1e-10, all
  // scaled by tsc (tol_s / 1e-10)
  const double eps = std::min(1e-4, (1e-12 + 1e-16 / m) * tsc);
  const double tol_i = (1e-11 * m + 1e-16) * tsc;
  const double tol_b = std::min(1e-6, (1e-10 + 1e-16 / m) * tsc);
  double y_lo;
  double y_hi;
  quantile_range(tt, 0.0, m_t, tt.ymax, eps, y_lo, y_hi);
  double c_lo = 0.0;
  double c_hi = 0.0;
  if (m_cont > eps * m_c) {
    quantile_range(tc, atom0, m_cont, tc.ymax, eps, c_lo, c_hi);
  }
  const double big = 2.0 * tt.ymax + 1.0;
  const double a_t = a_t0 + d_t;
  const double a_c = a_c0 + d_c;
  const int kg = static_cast<int>(g_go.size());
  for (int k = 0; k < kg; ++k) {
    // Criteria: 0 = Go, 1 = NoGo
    MsRange rg[2];
    const bool use[2] = {want_go || want_both, want_nogo || want_both};
    for (int w = 0; w < 2; ++w) {
      if (!use[w]) {
        continue;
      }
      MsCrit cr;
      cr.q = w == 0 ? md.q_go : md.q_nogo;
      cr.tail = w == 0 ? tail_go : tail_nogo;
      cr.p = (w == 0 ? g_go[k] : g_nogo[k]) - kTol;
      cr.a_t = a_t;
      cr.a_c = a_c;
      cr.upper = cr.tail == 1;
      cr.kappa = 0.0;
      cr.linear = false;
      if (cr.p <= 0.0) {
        // Always met
        cr.linear = true;
        cr.upper = true;
      } else if (md.effect == 1 || cr.q == 0.0) {
        // Hazard ratio, or milestone survival with threshold 0 (hazard
        // ratio 1): beta_t >= kappa beta_c (or <=), kappa from the F
        // quantile function, kept for the numbers of events
        const HalfKey key(k, w, d_t, d_c);
        HalfCache::iterator it = hcache.find(key);
        if (it == hcache.end()) {
          Half hl;
          if (md.effect == 1) {
            hl = half_line(md, cr.q, cr.tail, cr.p, a_t, a_c, 1.0, dg);
          } else {
            Model mh = md;
            mh.effect = 1;
            hl = half_line(mh, 1.0, 1 - cr.tail, cr.p, a_t, a_c, 1.0, dg);
          }
          it = hcache.insert(std::make_pair(key, hl)).first;
        }
        cr.linear = true;
        cr.upper = it->second.upper;
        cr.kappa = it->second.v;
      }
      rg[w].cr = cr;
      rg[w].cache = NULL;
      if (caches != NULL && !cr.linear) {
        // Kept interpolants (analysis at an event), with the accuracy
        // aimed at for a configuration of probability 1e-4
        const long key = ((static_cast<long>(k) * 2 + w) * 4096 + d_t) *
          4096 + d_c;
        std::map<long, MsCache>::iterator it = caches->find(key);
        if (it == caches->end()) {
          it = caches->insert(std::make_pair(key, MsCache())).first;
          ms_cache_init(md, cr, b_c0, ec_max,
                        (1e-10 + 1e-16 / 1e-4) * tsc, it->second);
        }
        rg[w].cache = &it->second;
      }
      ms_range(md, rg[w], b_t0, b_c0, y_lo, y_hi, c_lo, c_hi, tol_b, dg);
    }
    // Probabilities for the treatment group of the sets of the criteria
    // (0: Go, 1: NoGo, 2: both) at the values y of the bounds
    auto probs = [&](const double *y, const double *cdf, double *pr) {
      for (int w = 0; w < 2; ++w) {
        pr[w] = !use[w] ? 0.0 : rg[w].cr.upper ? m_t - cdf[w] : cdf[w];
      }
      pr[2] = 0.0;
      if (use[0] && use[1]) {
        double lo = -1.0;
        double hi = big;
        double f_lo = 0.0;
        double f_hi = m_t;
        for (int w = 0; w < 2; ++w) {
          if (rg[w].cr.upper) {
            if (y[w] > lo) {
              lo = y[w];
              f_lo = cdf[w];
            }
          } else if (y[w] < hi) {
            hi = y[w];
            f_hi = cdf[w];
          }
        }
        pr[2] = hi > lo ? std::max(0.0, f_hi - f_lo) : 0.0;
      }
    };
    auto values = [&](const std::vector<double> &es,
                      std::vector<double> &out) {
      const std::size_t ne = es.size();
      std::vector<double> ys(2 * ne);
      for (std::size_t i = 0; i < ne; ++i) {
        for (int w = 0; w < 2; ++w) {
          ys[2 * i + w] = use[w] ?
            ms_y(md, rg[w], es[i], b_t0, b_c0, big, dg) : -1.0;
        }
      }
      std::vector<double> cdf;
      tab_cdf(tt, ys, cdf);
      out.assign(3 * ne, 0.0);
      for (std::size_t i = 0; i < ne; ++i) {
        probs(&ys[2 * i], &cdf[2 * i], &out[3 * i]);
      }
    };
    double res[3] = {0.0, 0.0, 0.0};
    // Point mass at E_c = 0
    if (atom0 > 0.0) {
      double y[2] = {-1.0, -1.0};
      for (int w = 0; w < 2; ++w) {
        if (!use[w]) {
          continue;
        }
        const MsCrit &cr = rg[w].cr;
        if (cr.linear) {
          y[w] = cr.kappa * b_c0 - b_t0;
          continue;
        }
        const double t_lo = b_t0 + y_lo;
        const double t_hi = b_t0 + y_hi;
        const double f_lo = ms_f(md, cr, t_lo, b_c0, dg);
        const double f_hi = ms_f(md, cr, t_hi, b_c0, dg);
        if (cr.upper ? f_lo >= 0.0 : f_lo < 0.0) {
          y[w] = -1.0;
        } else if (cr.upper ? f_hi < 0.0 : f_hi >= 0.0) {
          y[w] = big;
        } else {
          double slope = 0.0;
          y[w] = ms_root_t(md, cr, b_c0, t_lo, t_hi, std::sqrt(t_lo * t_hi),
                           0.5, slope, dg) - b_t0;
        }
      }
      std::vector<double> ys(y, y + 2);
      std::vector<double> cdf;
      tab_cdf(tt, ys, cdf);
      double pr[3];
      probs(y, &cdf[0], pr);
      for (int i = 0; i < 3; ++i) {
        res[i] += atom0 * pr[i];
      }
    }
    if (m_cont > 0.0) {
      // Range [L, U] of E_c where a criterion is in play
      double L = kInf;
      double U = -kInf;
      for (int w = 0; w < 2; ++w) {
        if (!use[w]) {
          continue;
        }
        const double ia = std::max(rg[w].ia, c_lo);
        const double ib = std::min(rg[w].ib, c_hi);
        if (ib > ia) {
          L = std::min(L, ia);
          U = std::max(U, ib);
        }
      }
      std::vector<double> ev;
      std::vector<double> fv;
      if (!(U > L)) {
        ev.assign(1, 0.5 * (c_lo + c_hi));
        values(ev, fv);
        for (int i = 0; i < 3; ++i) {
          res[i] += m_cont * fv[i];
        }
      } else {
        // Outside [L, U] the probabilities are constant
        std::vector<double> ends(2);
        ends[0] = L;
        ends[1] = U;
        std::vector<double> fc;
        tab_cdf(tc, ends, fc);
        const double left = std::max(0.0, fc[0] - atom0);
        const double right = std::max(0.0, m_cont - (fc[1] - atom0));
        ev.assign(2, 0.0);
        ev[0] = std::min(c_lo, L);
        ev[1] = std::max(c_hi, U);
        values(ev, fv);
        for (int i = 0; i < 3; ++i) {
          res[i] += left * fv[i] + right * fv[3 + i];
        }
        // [L, U]: adaptive Gauss-Kronrod quadrature with breakpoints at the
        // ends of the ranges of the criteria and at the sums of at most two
        // breakpoints of the control components (kinks of the density of
        // the terms with one or two continuous components)
        std::vector<double> cut;
        cut.push_back(L);
        cut.push_back(U);
        for (int w = 0; w < 2; ++w) {
          if (use[w]) {
            const double v[2] = {rg[w].ia, rg[w].ib};
            for (int j = 0; j < 2; ++j) {
              if (v[j] > L && v[j] < U) {
                cut.push_back(v[j]);
              }
            }
          }
        }
        {
          std::vector<double> bp(1, 0.0);
          for (std::size_t i = 0; i < cc.slots.size(); ++i) {
            for (std::size_t j = 0; j < cc.slots[i].comp->p.size(); ++j) {
              bp.push_back(cc.slots[i].comp->p[j].a);
              bp.push_back(cc.slots[i].comp->p[j].b);
            }
          }
          for (std::size_t i = 0; i < cc.cens.size(); ++i) {
            for (std::size_t j = 0; j < cc.cens[i].comp->p.size(); ++j) {
              bp.push_back(cc.cens[i].comp->p[j].a);
              bp.push_back(cc.cens[i].comp->p[j].b);
            }
          }
          std::sort(bp.begin(), bp.end());
          bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
          for (std::size_t i = 0; i < bp.size(); ++i) {
            for (std::size_t j = i; j < bp.size(); ++j) {
              const double v2 = bp[i] + bp[j];
              if (std::isfinite(v2) && v2 > L && v2 < U) {
                cut.push_back(v2);
              }
            }
          }
        }
        for (int i = 1; i < 4; ++i) {
          cut.push_back(L + (U - L) * i / 4.0);
        }
        std::sort(cut.begin(), cut.end());
        cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
        struct Pan {
          double a;
          double b;
          double err;
          double val[3];
        };
        std::vector<double> xs(21);
        std::vector<double> dens;
        std::vector<double> pv;
        auto gk = [&](double a, double b, Pan &pn) {
          const double c = 0.5 * (a + b);
          const double h = 0.5 * (b - a);
          xs[0] = c;
          for (int j = 0; j < 10; ++j) {
            xs[1 + 2 * j] = c - h * kXgk[j];
            xs[2 + 2 * j] = c + h * kXgk[j];
          }
          tab_density(tc, xs, dens);
          values(xs, pv);
          double rk[3];
          double rgv[3] = {0.0, 0.0, 0.0};
          for (int i = 0; i < 3; ++i) {
            rk[i] = kWgk[10] * dens[0] * pv[i];
          }
          for (int j = 0; j < 10; ++j) {
            for (int i = 0; i < 3; ++i) {
              const double s = dens[1 + 2 * j] * pv[3 * (1 + 2 * j) + i] +
                dens[2 + 2 * j] * pv[3 * (2 + 2 * j) + i];
              rk[i] += kWgk[j] * s;
              if (j % 2 == 1) {
                rgv[i] += kWg[j / 2] * s;
              }
            }
          }
          pn.a = a;
          pn.b = b;
          pn.err = 0.0;
          for (int i = 0; i < 3; ++i) {
            pn.val[i] = h * rk[i];
            pn.err = std::max(pn.err, std::fabs(h * (rk[i] - rgv[i])));
          }
        };
        std::vector<Pan> pans(cut.size() - 1);
        double err = 0.0;
        for (std::size_t i = 0; i + 1 < cut.size(); ++i) {
          gk(cut[i], cut[i + 1], pans[i]);
          err += pans[i].err;
        }
        const double min_len = 1e-12 * (U - L);
        while (err > tol_i && pans.size() < 400) {
          std::size_t worst = pans.size();
          double e_max = -1.0;
          for (std::size_t i = 0; i < pans.size(); ++i) {
            if (pans[i].b - pans[i].a > min_len && pans[i].err > e_max) {
              e_max = pans[i].err;
              worst = i;
            }
          }
          if (worst == pans.size()) {
            break;  // # nocov
          }
          const double a = pans[worst].a;
          const double b = pans[worst].b;
          Pan pl;
          Pan pr;
          gk(a, 0.5 * (a + b), pl);
          gk(0.5 * (a + b), b, pr);
          pans[worst] = pl;
          pans.push_back(pr);
          err = 0.0;
          for (std::size_t i = 0; i < pans.size(); ++i) {
            err += pans[i].err;
          }
        }
        if (err > tol_i) {
          dg.s_unconverged = true;  // # nocov
        }
        for (std::size_t i = 0; i < pans.size(); ++i) {
          for (int j = 0; j < 3; ++j) {
            res[j] += pans[i].val[j];
          }
        }
      }
    }
    acc_go[k] += wq * res[0];
    acc_nogo[k] += wq * res[1];
    acc_both[k] += wq * res[2];
  }
}

// Half-lines of beta_t given in tables by the number of events d_t (rows)
// and the pair of thresholds (columns): {beta_t >= v} if upper, {beta_t <=
// v} otherwise (v = 0 or infinite for always or never met)
struct BoundTab {
  const Rcpp::NumericMatrix *v_go;
  const Rcpp::NumericMatrix *v_nogo;
  bool upper_go;
  bool upper_nogo;
};

// Operating characteristics (see cpp_oc_exact_tte()). With plugin, the
// criteria are those of the plug-in estimates of a future study (fixed
// control), and the series stop at kStopPred; with tab (not NULL; no
// concurrent control), the half-lines of the criteria are those of the
// tables.
Rcpp::NumericMatrix oc_exact_tte_core(
    int n_t, int n_c, int control, int effect, bool less, double t0,
    double fixed, double a_t0, double b_t0, double a_c0, double b_c0,
    double q_go, double q_nogo, Rcpp::NumericVector gamma_go,
    Rcpp::NumericVector gamma_nogo, Rcpp::NumericVector lam_t,
    Rcpp::NumericVector lam_c, Rcpp::NumericVector acc_time,
    Rcpp::NumericVector acc_cum, Rcpp::NumericVector drop_start,
    Rcpp::NumericVector drop_hazard, double cut_time, int cut_events,
    Rcpp::IntegerVector need, double tol_s, bool plugin,
    const BoundTab *tab) {
  Conduct cd;
  cd.acc_time.assign(acc_time.begin(), acc_time.end());
  cd.acc_cum.assign(acc_cum.begin(), acc_cum.end());
  cd.drop_start.assign(drop_start.begin(), drop_start.end());
  cd.drop_hazard.assign(drop_hazard.begin(), drop_hazard.end());
  Model md = {effect, control, less, t0, fixed, q_go, q_nogo, plugin};
  const double stop = plugin ? kStopPred : 1e-15;
  const int kg = gamma_go.size();
  const int n_scen = lam_t.size();
  Rcpp::NumericMatrix out(n_scen, 3 * kg);
  Diag dg = {0, false, 0.0, 0, false};
  const bool conc = control == 0;
  const std::vector<double> g_go(gamma_go.begin(), gamma_go.end());
  const std::vector<double> g_nogo(gamma_nogo.begin(), gamma_nogo.end());
  // Tails of the criteria: Go P(theta > TV) (or < TV with direction "less"),
  // NoGo P(theta <= MAV) (or >= MAV)
  const int tail_go = less ? 0 : 1;
  const int tail_nogo = less ? 1 : 0;
  for (int s = 0; s < n_scen; ++s) {
    // Outputs needed for this scenario: 1 = Go, 2 = NoGo, 4 = both
    const bool want_go = (need[s] & 5) != 0;
    const bool want_nogo = (need[s] & 6) != 0;
    const bool want_both = (need[s] & 4) != 0;
    std::vector<double> go(kg, 0.0);
    std::vector<double> nogo(kg, 0.0);
    std::vector<double> both(kg, 0.0);
    // Current accumulators: those of the result, or those of one analysis
    // time (analysis at an event)
    std::vector<double> go_s(kg, 0.0);
    std::vector<double> nogo_s(kg, 0.0);
    std::vector<double> both_s(kg, 0.0);
    std::vector<double> *acc_go = &go;
    std::vector<double> *acc_nogo = &nogo;
    std::vector<double> *acc_both = &both;
    // Adds the configuration with d_t, d_c events (the components are those
    // of the analysis time), weighted by wq
    // Interpolated bounds of the milestone survival with a concurrent
    // control kept over the analysis times (analysis at an event)
    std::map<long, MsCache> ms_caches;
    HalfCache hcache;
    // The hazard ratio with a concurrent control is computed with the
    // tables of ms_concurrent() when many pairs of thresholds are evaluated
    // (faster from about 10 pairs, and from about 50 with an analysis at
    // an event, where the configurations are many and small)
    const bool hr_tab = conc && effect == 1 &&
      kg >= (cut_events > 0 ? 50 : 10);
    auto add_config = [&](Config &cf, int d_t, int d_c, double wq) {
      const double a_t = a_t0 + d_t;
      const double a_c = conc ? a_c0 + d_c : a_c0;
      if (conc && (effect == 0 || hr_tab)) {
        ms_concurrent(md, cf, d_t, d_c, wq, a_t0, b_t0, a_c0, b_c0, g_go,
                      g_nogo, (need[s] & 1) != 0, (need[s] & 2) != 0,
                      want_both, tail_go, tail_nogo, *acc_go, *acc_nogo,
                      *acc_both, cut_events > 0 ? &ms_caches : NULL,
                      n_c * 45.0 / lam_c[s], tol_s / 1e-10, hcache, dg);
        return;
      }
      if (!conc) {
        std::vector<double> ys(2 * kg);
        std::vector<Half> hs(2 * kg);
        for (int k = 0; k < kg; ++k) {
          if (tab != NULL) {
            hs[k].v = (*tab->v_go)(d_t, k);
            hs[k].upper = tab->upper_go;
            hs[kg + k].v = (*tab->v_nogo)(d_t, k);
            hs[kg + k].upper = tab->upper_nogo;
            continue;
          }
          hs[k] = half_line(md, q_go, tail_go, gamma_go[k] - kTol, a_t, a_c,
                            b_c0, dg);
          hs[kg + k] = half_line(md, q_nogo, tail_nogo, gamma_nogo[k] - kTol,
                                 a_t, a_c, b_c0, dg);
        }
        for (int k = 0; k < 2 * kg; ++k) {
          ys[k] = std::isfinite(hs[k].v) ? hs[k].v - b_t0 : 0.0;
        }
        std::vector<double> cdf;
        double mass;
        config_cdf(cf, ys, cdf, mass, dg, stop);
        if (mass <= 0.0) {
          return;
        }
        for (int k = 0; k < kg; ++k) {
          const double pg = prob_half(hs[k], cdf[k], mass, b_t0);
          const double pn = prob_half(hs[kg + k], cdf[kg + k], mass, b_t0);
          (*acc_go)[k] += wq * pg;
          (*acc_nogo)[k] += wq * pn;
          if (overlaps(hs[k], hs[kg + k], pg, pn)) {
            (*acc_both)[k] += wq * std::max(0.0, pg + pn - mass);
          }
        }
        return;
      }
      // Concurrent control, hazard ratio: beta_t >= kappa beta_c is
      // E_t - kappa E_c >= kappa b_c - b_t
      for (int k = 0; k < kg; ++k) {
        double pr[2];
        Half hw[2];
        double mass = 0.0;
        for (int w = 0; w < 2; ++w) {
          if ((w == 0 && !want_go) || (w == 1 && !want_nogo)) {
            hw[w].v = kInf;
            hw[w].upper = true;
            pr[w] = 0.0;
            continue;
          }
          const Half h = w == 0 ?
            half_line(md, q_go, tail_go, gamma_go[k] - kTol, a_t, a_c, 1.0,
                      dg) :
            half_line(md, q_nogo, tail_nogo, gamma_nogo[k] - kTol, a_t, a_c,
                      1.0, dg);
          hw[w] = h;
          Config cw = cf;
          for (std::size_t i = 0; i < cw.slots.size(); ++i) {
            if (cw.slots[i].coef < 0.0) {
              cw.slots[i].coef = -h.v;
            }
          }
          for (std::size_t i = 0; i < cw.cens.size(); ++i) {
            if (cw.cens[i].coef < 0.0) {
              cw.cens[i].coef = -h.v;
            }
          }
          std::vector<double> ys(1, h.v * b_c0 - b_t0);
          std::vector<double> cdf;
          config_cdf(cw, ys, cdf, mass, dg, stop);
          if (!std::isfinite(h.v)) {
            pr[w] = h.upper ? 0.0 : mass;
          } else {
            pr[w] = h.upper ? mass - cdf[0] : cdf[0];
          }
        }
        if (mass <= 0.0) {
          continue;
        }
        (*acc_go)[k] += wq * pr[0];
        (*acc_nogo)[k] += wq * pr[1];
        if (overlaps(hw[0], hw[1], pr[0], pr[1])) {
          (*acc_both)[k] += wq * std::max(0.0, pr[0] + pr[1] - mass);
        }
      }
    };
    Comp ev_t;
    Comp ce_t;
    Comp sp_t;
    Comp ev_c;
    Comp ce_c;
    Comp sp_c;
    double at_t;
    double at_c;
    // Control coefficient placeholder (-1 is replaced by -kappa)
    const double cc = -1.0;
    if (cut_events <= 0) {
      build_subject(cd, lam_t[s], cut_time, ev_t, ce_t, NULL, at_t);
      if (conc) {
        build_subject(cd, lam_c[s], cut_time, ev_c, ce_c, NULL, at_c);
      }
      for (int d_t = 0; d_t <= n_t; ++d_t) {
        for (int d_c = 0; d_c <= (conc ? n_c : 0); ++d_c) {
          Config cf;
          cf.logw = lchoose(n_t, d_t) + (conc ? lchoose(n_c, d_c) : 0.0);
          cf.slots.push_back(Slot{&ev_t, 1.0, d_t});
          cf.cens.push_back(CensSlot{&ce_t, at_t, 1.0, n_t - d_t});
          if (conc) {
            cf.slots.push_back(Slot{&ev_c, cc, d_c});
            cf.cens.push_back(CensSlot{&ce_c, at_c, cc, n_c - d_c});
          }
          if (config_mass(cf) < kMassMin) {
            continue;
          }
          add_config(cf, d_t, d_c, 1.0);
        }
      }
    } else {
      auto start = [&]() {
        std::fill(go_s.begin(), go_s.end(), 0.0);
        std::fill(nogo_s.begin(), nogo_s.end(), 0.0);
        std::fill(both_s.begin(), both_s.end(), 0.0);
        acc_go = &go_s;
        acc_nogo = &nogo_s;
        acc_both = &both_s;
      };
      auto take = [&](std::vector<double> &v) {
        v.resize(3 * kg);
        for (int k = 0; k < kg; ++k) {
          v[k] = go_s[k];
          v[kg + k] = nogo_s[k];
          v[2 * kg + k] = both_s[k];
        }
        acc_go = &go;
        acc_nogo = &nogo;
        acc_both = &both;
      };
      auto put = [&](const std::vector<double> &v) {
        for (int k = 0; k < kg; ++k) {
          go[k] += v[k];
          nogo[k] += v[kg + k];
          both[k] += v[2 * kg + k];
        }
      };
      add_cut_events(cd, n_t, conc ? n_c : 0, lam_t[s], conc ? lam_c[s] : 1.0,
                     cut_events, tol_s, add_config, start, take, put, dg);
    }
    for (int k = 0; k < kg; ++k) {
      out(s, k) = std::min(1.0, std::max(0.0, go[k]));
      out(s, kg + k) = std::min(1.0, std::max(0.0, nogo[k]));
      out(s, 2 * kg + k) = std::min(1.0, std::max(0.0, both[k]));
    }
    Rcpp::checkUserInterrupt();
  }
  if (dg.truncated) {
    Rcpp::warning("The series of the exact computation was truncated.");  // # nocov
  }
  if (dg.s_unconverged) {
    Rcpp::warning("The integral over the time of the analysis did not "  // # nocov
                  "reach its tolerance.");  // # nocov
  }
  return out;
}

}  // namespace

// Operating characteristics for scenarios with treatment hazards lam_t and
// control hazards lam_c (concurrent control) and thresholds gamma_go[k],
// gamma_nogo[k]. Returns a matrix with one row per scenario and columns
// P(Go criterion met), P(NoGo criterion met) and P(both met) for each k.
// tol_s: tolerance of the quadrature over the time of an analysis at an
// event; the tolerances of the milestone survival with a concurrent control
// group are scaled by tol_s / 1e-10.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_oc_exact_tte(
    int n_t, int n_c, int control, int effect, bool less, double t0,
    double fixed, double a_t0, double b_t0, double a_c0, double b_c0,
    double q_go, double q_nogo, Rcpp::NumericVector gamma_go,
    Rcpp::NumericVector gamma_nogo, Rcpp::NumericVector lam_t,
    Rcpp::NumericVector lam_c, Rcpp::NumericVector acc_time,
    Rcpp::NumericVector acc_cum, Rcpp::NumericVector drop_start,
    Rcpp::NumericVector drop_hazard, double cut_time, int cut_events,
    Rcpp::IntegerVector need, double tol_s) {
  return oc_exact_tte_core(n_t, n_c, control, effect, less, t0, fixed, a_t0,
                           b_t0, a_c0, b_c0, q_go, q_nogo, gamma_go,
                           gamma_nogo, lam_t, lam_c, acc_time, acc_cum,
                           drop_start, drop_hazard, cut_time, cut_events,
                           need, tol_s, false, NULL);
}

// Operating characteristics of a design without a concurrent control group
// (control 1, external or hypothetical, or 2, fixed) whose criteria are met
// on half-lines of beta_t = b_t0 + E_t given by tables: v_go and v_nogo
// have one row per number of events d_t = 0, ..., n_t and one column per
// pair of thresholds, and the half-lines are {beta_t >= v} if upper_go
// (upper_nogo) and {beta_t <= v} otherwise. Used for a predictive
// criterion (pred_tte_bounds()). Returns the matrix of
// cpp_oc_exact_tte().
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_oc_exact_tte_bounds(
    int n_t, int control, double b_t0, Rcpp::NumericMatrix v_go,
    Rcpp::NumericMatrix v_nogo, bool upper_go, bool upper_nogo,
    Rcpp::NumericVector lam_t, Rcpp::NumericVector acc_time,
    Rcpp::NumericVector acc_cum, Rcpp::NumericVector drop_start,
    Rcpp::NumericVector drop_hazard, double cut_time, int cut_events,
    Rcpp::IntegerVector need, double tol_s) {
  const BoundTab tab = {&v_go, &v_nogo, upper_go, upper_nogo};
  const int kg = v_go.ncol();
  const int n_scen = lam_t.size();
  // The thresholds, effect and control posterior are not used with tables
  Rcpp::NumericVector g(kg);
  Rcpp::NumericVector lam_c(n_scen);
  for (int s = 0; s < n_scen; ++s) {
    lam_c[s] = 1.0;
  }
  return oc_exact_tte_core(n_t, 0, control, 1, false, 1.0, 1.0, 0.0, b_t0,
                           0.0, 0.0, 1.0, 1.0, g, g, lam_t, lam_c, acc_time,
                           acc_cum, drop_start, drop_hazard, cut_time,
                           cut_events, need, tol_s, false, &tab);
}

// P(future effect > q | lambda) for a future study of m subjects without a
// control group (fixed control: the milestone survival probability, or the
// hazard for the hazard ratio, is fixed) analyzed as specified by the
// conduct, for each hazard lam[i] of the group. The hazard is estimated by
// (a + d) / (b + E) with the prior (a, b) of the group; effect, t0 and
// fixed are as in cpp_oc_exact_tte().
// [[Rcpp::export]]
Rcpp::NumericVector cpp_pred_tte_h(
    int m, int effect, double t0, double fixed, double a, double b,
    double q, Rcpp::NumericVector lam, Rcpp::NumericVector acc_time,
    Rcpp::NumericVector acc_cum, Rcpp::NumericVector drop_start,
    Rcpp::NumericVector drop_hazard, double cut_time, int cut_events,
    double tol_s) {
  const int n = lam.size();
  Rcpp::NumericVector g(1);
  g[0] = 0.5;
  Rcpp::NumericVector lam_c(n);
  Rcpp::IntegerVector need(n);
  for (int i = 0; i < n; ++i) {
    lam_c[i] = 1.0;
    need[i] = 1;
  }
  // P(estimate > q): the Go criterion with direction "greater"
  Rcpp::NumericMatrix res = oc_exact_tte_core(
    m, 0, 2, effect, false, t0, fixed, a, b, 0.0, 0.0, q, q, g, g, lam,
    lam_c, acc_time, acc_cum, drop_start, drop_hazard, cut_time, cut_events,
    need, tol_s, true, NULL);
  Rcpp::NumericVector out(n);
  for (int i = 0; i < n; ++i) {
    out[i] = res(i, 0);
  }
  return out;
}

// Distribution function of U = log((a + d) / (b + E)), the log of the
// plug-in estimate of the hazard of a group of m subjects of a future study
// analyzed at the calendar time cut_time, for each hazard lam[i] (rows) and
// each u[j] (columns), without the point mass atom^m at log(a / b) of a
// group with no subject enrolled at the analysis (atom = 1 - F_A(cut_time)
// for one subject, the same for all hazards):
// P(U <= u) = sum over d of P(d events, E >= (a + d) exp(-u) - b).
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_pred_tte_table(
    int m, double a, double b, Rcpp::NumericVector lam, Rcpp::NumericVector u,
    Rcpp::NumericVector acc_time, Rcpp::NumericVector acc_cum,
    Rcpp::NumericVector drop_start, Rcpp::NumericVector drop_hazard,
    double cut_time) {
  Conduct cd;
  cd.acc_time.assign(acc_time.begin(), acc_time.end());
  cd.acc_cum.assign(acc_cum.begin(), acc_cum.end());
  cd.drop_start.assign(drop_start.begin(), drop_start.end());
  cd.drop_hazard.assign(drop_hazard.begin(), drop_hazard.end());
  Diag dg = {0, false, 0.0, 0, false};
  const int nl = lam.size();
  const int nu = u.size();
  const double u0 = std::log(a / b);
  Rcpp::NumericMatrix out(nl, nu);
  std::vector<double> f(nu);
  std::vector<double> ys(nu);
  for (int i = 0; i < nl; ++i) {
    Comp ev;
    Comp ce;
    double at;
    build_subject(cd, lam[i], cut_time, ev, ce, NULL, at);
    std::fill(f.begin(), f.end(), 0.0);
    for (int d = 0; d <= m; ++d) {
      Config cf;
      cf.logw = lchoose(m, d);
      cf.slots.push_back(Slot{&ev, 1.0, d});
      cf.cens.push_back(CensSlot{&ce, at, 1.0, m - d});
      if (config_mass(cf) < kMassMin) {
        continue;
      }
      for (int j = 0; j < nu; ++j) {
        ys[j] = (a + d) * std::exp(-u[j]) - b;
      }
      std::vector<double> cdf;
      double mass;
      config_cdf(cf, ys, cdf, mass, dg, kStopPred);
      if (mass <= 0.0) {
        continue;
      }
      // P(E >= y): all of the mass for y <= 0 (with the point mass at
      // E = 0), and the mass above y otherwise (E is continuous on y > 0)
      for (int j = 0; j < nu; ++j) {
        f[j] += mass - (ys[j] > 0.0 ? cdf[j] : 0.0);
      }
    }
    const double atom = std::pow(at, m);
    for (int j = 0; j < nu; ++j) {
      const double v = f[j] - (u[j] >= u0 ? atom : 0.0);
      out(i, j) = std::min(1.0, std::max(0.0, v));
    }
    Rcpp::checkUserInterrupt();
  }
  if (dg.truncated) {
    Rcpp::warning("The series of the exact computation was truncated.");  // # nocov
  }
  return out;
}
