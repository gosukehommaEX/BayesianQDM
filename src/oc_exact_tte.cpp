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
// milestone survival, the criterion is a curve in (E_t, E_c), and the exact
// computation is not available.
//
// With the analysis at the k-th event, the calendar time s of that event is
// integrated by adaptive Gauss-Kronrod quadrature: the subject with the
// k-th event has its event at s (density f_A(s - x) lambda exp(-lambda x)
// S_C(x) in its observed time x), and the other subjects are analyzed at s
// with k - 1 events among them. If fewer than k events can occur
// (dropout), the subjects are followed until their event or dropout
// (tau = infinity).
#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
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

double lchoose(int n, int k) {
  return R::lgammafn(n + 1.0) - R::lgammafn(k + 1.0) -
    R::lgammafn(n - k + 1.0);
}

// Brent's method for a root of f in [a, b] with f(a) and f(b) of opposite
// signs (or zero), as in oc_exact_continuous.cpp.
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
// with total mass and support [0, hi].
struct Comp {
  std::vector<Piece> p;
  double mass;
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
    out += piece_integral(q, cplx(-pc.r, 0.0)).real();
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
  // The observed time is at most tau and at most the event time, whose
  // upper tail beyond this bound is negligible
  const double hi = std::min(finite ? tau : kInf, 45.0 / lam);
  ev.mass = comp_transform(ev, 0.0).real();
  ev.hi = hi;
  ce.mass = comp_transform(ce, 0.0).real();
  ce.hi = hi;
  if (sp != NULL) {
    sp->mass = comp_transform(*sp, 0.0).real();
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
    const double v = cf.slots[i].coef * cf.slots[i].count *
      cf.slots[i].comp->hi;
    ymin += std::min(v, 0.0);
    ymax += std::max(v, 0.0);
  }
  for (std::size_t i = 0; i < cf.cens.size(); ++i) {
    const double v = cf.cens[i].coef * cf.cens[i].count *
      cf.cens[i].comp->hi;
    ymin += std::min(v, 0.0);
    ymax += std::max(v, 0.0);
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

// Series of the remainder (the terms with at least three continuous
// components): for each y, sum_k Im phi_rem(u_k) exp(-i u_k y) / (k + 1/2).
void remainder_series(const Config &cf, const std::vector<LowTerm> &lt,
                      double delta, const std::vector<double> &y,
                      std::vector<double> &sum, Diag &dg) {
  const std::size_t ny = y.size();
  sum.assign(ny, 0.0);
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
  std::vector<cplx> rot(ny);
  std::vector<cplx> step(ny);
  for (std::size_t i = 0; i < ny; ++i) {
    step[i] = std::polar(1.0, -delta * y[i]);
  }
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
    if (std::abs(phi) < 1e-15) {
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

// P(Y <= y; configuration) for several y, and the mass of the configuration
void config_cdf(const Config &cf, const std::vector<double> &y,
                std::vector<double> &out, double &mass, Diag &dg) {
  const std::size_t ny = y.size();
  out.assign(ny, 0.0);
  mass = config_mass(cf);
  if (mass <= 0.0) {
    return;
  }
  double ymin;
  double ymax;
  config_support(cf, ymin, ymax);
  std::vector<LowTerm> lt;
  bool rest;
  low_terms(cf, lt, rest);
  double low_m = 0.0;
  for (std::size_t t = 0; t < lt.size(); ++t) {
    low_m += low_mass(lt[t]);
    for (std::size_t i = 0; i < ny; ++i) {
      out[i] += low_cdf(lt[t], y[i]);
    }
  }
  const double rem_m = mass - low_m;
  if (rest && rem_m > 0.0 && ymax > ymin) {
    const double delta = 2.0 * kPi / (1.0001 * (ymax - ymin));
    std::vector<double> sum;
    remainder_series(cf, lt, delta, y, sum, dg);
    for (std::size_t i = 0; i < ny; ++i) {
      out[i] += 0.5 * rem_m - sum[i] / kPi;
    }
  }
  for (std::size_t i = 0; i < ny; ++i) {
    if (y[i] < ymin) {
      out[i] = 0.0;
    } else if (y[i] >= ymax) {
      out[i] = mass;
    } else {
      out[i] = std::min(std::max(out[i], 0.0), mass);
    }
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
};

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
      h.v = R::qgamma(p, a_t, 1.0, tail == 0 ? 1 : 0, 0) / (q * lam0);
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
    h.v = R::qgamma(p, a_t, 1.0, tail == 1 ? 1 : 0, 0) / c;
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

}  // namespace

// Operating characteristics for scenarios with treatment hazards lam_t and
// control hazards lam_c (concurrent control) and thresholds gamma_go[k],
// gamma_nogo[k]. Returns a matrix with one row per scenario and columns
// P(Go criterion met), P(NoGo criterion met) and P(both met) for each k.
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
  Conduct cd;
  cd.acc_time.assign(acc_time.begin(), acc_time.end());
  cd.acc_cum.assign(acc_cum.begin(), acc_cum.end());
  cd.drop_start.assign(drop_start.begin(), drop_start.end());
  cd.drop_hazard.assign(drop_hazard.begin(), drop_hazard.end());
  Model md = {effect, control, less, t0, fixed, q_go, q_nogo};
  const int kg = gamma_go.size();
  const int n_scen = lam_t.size();
  Rcpp::NumericMatrix out(n_scen, 3 * kg);
  Diag dg = {0, false, 0.0, 0, false};
  const bool conc = control == 0;
  if (conc && effect == 0) {
    Rcpp::stop("The exact computation is not available for the milestone "
               "survival with a concurrent control group.");
  }
  // Tails of the criteria: Go P(theta > TV) (or < TV with direction "less"),
  // NoGo P(theta <= MAV) (or >= MAV)
  const int tail_go = less ? 0 : 1;
  const int tail_nogo = less ? 1 : 0;
  for (int s = 0; s < n_scen; ++s) {
    // Outputs needed for this scenario: 1 = Go, 2 = NoGo, 4 = both
    const bool want_go = (need[s] & 5) != 0;
    const bool want_nogo = (need[s] & 6) != 0;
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
    auto add_config = [&](Config &cf, int d_t, int d_c, double wq) {
      const double a_t = a_t0 + d_t;
      const double a_c = conc ? a_c0 + d_c : a_c0;
      if (!conc) {
        std::vector<double> ys(2 * kg);
        std::vector<Half> hs(2 * kg);
        for (int k = 0; k < kg; ++k) {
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
        config_cdf(cf, ys, cdf, mass, dg);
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
          config_cdf(cw, ys, cdf, mass, dg);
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
