#ifndef RELLIPTICAL_INTERNAL_H
#define RELLIPTICAL_INTERNAL_H

#include <RcppArmadillo.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace rellip {

static constexpr double LOG2PI = 1.83787706640934548356; // log(2*pi)
static constexpr double LOG2   = 0.69314718055994530942; // log(2)
static constexpr double KAP_CAP = 1e260;

// Safe log(1 - exp(x)) for x <= 0 (Maechler, 2012)
inline double log1mexp(double x) {
  if (x >= 0.0) return -arma::datum::inf;
  return (x < -LOG2) ? std::log1p(-std::exp(x)) : std::log(-std::expm1(x));
}

// Safe log(exp(a) + exp(b))
inline double logsumexp2(double a, double b) {
  if (a < b) std::swap(a, b);
  if (!std::isfinite(a)) return a;
  return a + std::log1p(std::exp(b - a));
}

// Safe symmetric positive-definite inverse with general fallback
inline arma::mat inv_spd_safe(const arma::mat& A) {
  arma::mat invA;
  if (!arma::inv_sympd(invA, A)) {
    invA = arma::inv(A);
  }
  return 0.5 * (invA + invA.t());
}

// Prepared state for standardized elliptical slice-Gibbs sampling
struct EllipPrep {
  int p;
  bool is_identity;
  arma::vec s;
  arma::mat Rinv;
  std::vector<double> diag_Rinv;
  std::vector<double> inv_diag_Rinv;
  std::vector<double> lower;
  std::vector<double> upper;
  std::vector<double> x;
  std::vector<double> v; // v = Rinv * x
  double delta;          // delta = x' * Rinv * x
};

inline void refresh_slice_state(EllipPrep& st) {
  const int p = st.p;
  double d = 0.0;
  if (st.is_identity) {
    for (int j = 0; j < p; ++j) {
      st.v[j] = st.x[j];
      d += st.x[j] * st.x[j];
    }
  } else {
    for (int i = 0; i < p; ++i) st.v[i] = 0.0;
    for (int j = 0; j < p; ++j) {
      const double xj = st.x[j];
      const double* col_j = st.Rinv.colptr(j);
      for (int i = 0; i < p; ++i) {
        st.v[i] += col_j[i] * xj;
      }
    }
    for (int i = 0; i < p; ++i) d += st.x[i] * st.v[i];
  }
  st.delta = (d > 0.0) ? d : 0.0;
}

inline EllipPrep prep_elliptical(const arma::vec& mu,
                                 const arma::mat& Sigma,
                                 const arma::vec& a,
                                 const arma::vec& b,
                                 bool need_positive_delta = false) {
  EllipPrep st;
  const int p = static_cast<int>(Sigma.n_cols);
  st.p = p;
  st.s = arma::sqrt(arma::diagvec(Sigma));
  arma::vec inv_s = 1.0 / st.s;

  arma::mat R(p, p);
  if (p == 1) {
    R(0, 0) = 1.0;
    st.Rinv = R;
    st.is_identity = true;
  } else {
    for (int j = 0; j < p; ++j) {
      double inv_sj = inv_s[j];
      R(j, j) = 1.0;
      for (int i = j + 1; i < p; ++i) {
        double val = Sigma(i, j) * inv_s[i] * inv_sj;
        R(i, j) = val;
        R(j, i) = val;
      }
    }
    st.Rinv = inv_spd_safe(R);
    double max_off = 0.0;
    double max_diag_dev = 0.0;
    for (int j = 0; j < p; ++j) {
      max_diag_dev = std::max(max_diag_dev, std::fabs(st.Rinv(j, j) - 1.0));
      for (int i = j + 1; i < p; ++i) {
        max_off = std::max(max_off, std::fabs(st.Rinv(i, j)));
      }
    }
    st.is_identity = (max_off < 1e-14 && max_diag_dev < 1e-14);
  }

  st.diag_Rinv.resize(p);
  st.inv_diag_Rinv.resize(p);
  st.lower.resize(p);
  st.upper.resize(p);
  st.x.resize(p);
  st.v.resize(p);

  for (int j = 0; j < p; ++j) {
    st.diag_Rinv[j] = st.Rinv(j, j);
    st.inv_diag_Rinv[j] = 1.0 / st.Rinv(j, j);
    const double lj = (a[j] - mu[j]) * inv_s[j];
    const double uj = (b[j] - mu[j]) * inv_s[j];
    st.lower[j] = lj;
    st.upper[j] = uj;

    // Mode-centered safe initialization inside (lj, uj)
    if (lj < 0.0 && uj > 0.0) {
      st.x[j] = 0.0;
    } else if (lj >= 0.0) {
      if (std::isfinite(uj)) {
        st.x[j] = lj + std::min(0.25, 0.5 * (uj - lj));
      } else {
        st.x[j] = lj + 0.25;
      }
    } else {
      if (std::isfinite(lj)) {
        st.x[j] = uj - std::min(0.25, 0.5 * (uj - lj));
      } else {
        st.x[j] = uj - 0.25;
      }
    }
  }

  refresh_slice_state(st);

  if (need_positive_delta && st.delta <= 0.0) {
    const double l0 = st.lower[0];
    const double u0 = st.upper[0];
    if (u0 > 0.0) {
      st.x[0] = std::isfinite(u0) ? std::min(0.25, 0.5 * u0) : 0.25;
    } else if (l0 < 0.0) {
      st.x[0] = std::isfinite(l0) ? std::max(-0.25, 0.5 * l0) : -0.25;
    } else {
      st.x[0] = 0.5 * (l0 + u0);
    }
    refresh_slice_state(st);
  }

  return st;
}

// Zero-allocation O(p^2) (or O(p) for identity / O(1) for p=1) slice-Gibbs sweep
inline void slice_gibbs_sweep(EllipPrep& st, double kap) {
  const int p = st.p;
  if (p == 1) {
    const double tj = std::sqrt((kap > 0.0) ? kap : 0.0);
    const double lv = std::max(st.lower[0], -tj);
    const double rv = std::min(st.upper[0], tj);
    const double x_new = (rv > lv) ? (lv + (rv - lv) * R::unif_rand()) : lv;
    st.x[0] = x_new;
    st.v[0] = x_new;
    st.delta = x_new * x_new;
    return;
  }

  if (st.is_identity) {
    double delta = st.delta;
    for (int j = 0; j < p; ++j) {
      const double xj = st.x[j];
      const double rem = (kap > delta) ? (kap - delta) : 0.0;
      const double rad = xj * xj + rem;
      const double tj = (rad > 0.0) ? std::sqrt(rad) : 0.0;
      const double lv = std::max(st.lower[j], -tj);
      const double rv = std::min(st.upper[j], tj);
      const double x_new = (rv > lv) ? (lv + (rv - lv) * R::unif_rand()) : lv;
      if (x_new != xj) {
        st.x[j] = x_new;
        st.v[j] = x_new;
        delta += x_new * x_new - xj * xj;
        if (delta < 0.0) delta = 0.0;
      }
    }
    st.delta = delta;
    return;
  }

  double delta = st.delta;
  for (int j = 0; j < p; ++j) {
    const double inv_d = st.inv_diag_Rinv[j];
    const double vj = st.v[j];
    const double dj = vj * inv_d;
    const double mj = st.x[j] - dj;
    const double rem = (kap > delta) ? (kap - delta) : 0.0;
    const double rad = dj * dj + rem * inv_d;
    const double tj = (rad > 0.0) ? std::sqrt(rad) : 0.0;
    const double lv = std::max(st.lower[j], mj - tj);
    const double rv = std::min(st.upper[j], mj + tj);
    const double x_new = (rv > lv) ? (lv + (rv - lv) * R::unif_rand()) : lv;
    const double dx = x_new - st.x[j];
    if (dx != 0.0) {
      st.x[j] = x_new;
      delta += dx * (2.0 * vj + st.diag_Rinv[j] * dx);
      if (delta < 0.0) delta = 0.0;
      const double* col_j = st.Rinv.colptr(j);
      for (int l = 0; l < p; ++l) {
        st.v[l] += dx * col_j[l];
      }
    }
  }
  st.delta = delta;
}

// ---------- Overflow/underflow-safe slice-radius updates ----------

inline double kap_normal(double delta) {
  return std::min(delta + 2.0 * R::exp_rand(), KAP_CAP);
}

inline double kap_t(double delta, double nu, double c_t) {
  double z = c_t * R::exp_rand();
  if (z > 600.0) z = 600.0;
  double ez = std::expm1(z);
  double kap = delta * (1.0 + ez) + nu * ez;
  return (kap < KAP_CAP && std::isfinite(kap)) ? kap : KAP_CAP;
}

inline double kap_pvii(double delta, double nu, double inv_N) {
  double z = inv_N * R::exp_rand();
  if (z > 600.0) z = 600.0;
  double ez = std::expm1(z);
  double kap = delta * (1.0 + ez) + nu * ez;
  return (kap < KAP_CAP && std::isfinite(kap)) ? kap : KAP_CAP;
}

inline double kap_pe(double delta, double beta, double inv_beta) {
  if (beta == 1.0) {
    return std::min(delta + 2.0 * R::exp_rand(), KAP_CAP);
  }
  if (beta == 0.5) {
    double y = std::sqrt(delta > 0.0 ? delta : 0.0) + 2.0 * R::exp_rand();
    double kap = y * y;
    return (kap < KAP_CAP && std::isfinite(kap)) ? kap : KAP_CAP;
  }
  double y = ((delta > 0.0) ? std::pow(delta, beta) : 0.0) + 2.0 * R::exp_rand();
  double kap = std::pow(y, inv_beta);
  return (kap < KAP_CAP && std::isfinite(kap)) ? kap : KAP_CAP;
}

// Log-space convex Newton-Raphson for Contaminated Normal slice radius
inline double kap_cn(double delta, double rho, double log_c1, double log_c2) {
  const double E = R::exp_rand();
  const double a1d = log_c1 - 0.5 * rho * delta;
  const double a2d = log_c2 - 0.5 * delta;
  const double h_target = logsumexp2(a1d, a2d) - E;

  double lo = delta + 2.0 * E;
  double hi = delta + 2.0 * E / rho;
  double t = lo;

  for (int iter = 0; iter < 25; ++iter) {
    const double a1 = log_c1 - 0.5 * rho * t;
    const double a2 = log_c2 - 0.5 * t;
    double w1, h;
    if (a1 >= a2) {
      const double e = std::exp(a2 - a1);
      h = a1 + std::log1p(e);
      w1 = 1.0 / (1.0 + e);
    } else {
      const double e = std::exp(a1 - a2);
      h = a2 + std::log1p(e);
      w1 = e / (1.0 + e);
    }
    const double f = h - h_target;
    if (f > 0.0) {
      lo = t;
    } else {
      hi = t;
    }
    const double tol = 1e-11 * (1.0 + t);
    if (std::fabs(f) <= tol || (hi - lo) <= tol) break;

    const double fp = -0.5 * (rho * w1 + (1.0 - w1));
    double t_next = t - f / fp;
    if (!(t_next > lo && t_next < hi)) {
      t_next = 0.5 * (lo + hi);
    }
    if (std::fabs(t_next - t) <= tol) {
      t = t_next;
      break;
    }
    t = t_next;
  }
  return (t < KAP_CAP && std::isfinite(t)) ? t : KAP_CAP;
}

// Exact 3-region accept-reject sampler for TruncGamma(shape = a, rate = rate) on (0, 1)
inline double sample_trunc_gamma_01(double a, double rate) {
  if (rate <= 0.0) {
    return std::exp(-R::exp_rand() / a);
  }
  if (rate <= 1.0) {
    // Beta(a, 1) proposal, acceptance >= exp(-1) ~ 0.368 for all a > 0
    for (;;) {
      const double w = std::exp(-R::exp_rand() / a);
      if (R::exp_rand() >= rate * w) return w;
    }
  }
  if (a <= 1.0) {
    // Full Gamma(a, rate) truncated to (0, 1), acceptance >= 1 - exp(-1) ~ 0.632
    const double scale = 1.0 / rate;
    for (;;) {
      const double w = R::rgamma(a, scale);
      if (w <= 1.0) return w;
    }
  }
  if (rate >= a - 0.35 * std::sqrt(a)) {
    // Full Gamma(a, rate) truncated to (0, 1), acceptance >= ~0.36
    const double scale = 1.0 / rate;
    for (;;) {
      const double w = R::rgamma(a, scale);
      if (w <= 1.0) return w;
    }
  }
  // 1 < rate < a - 0.35 * sqrt(a): t = -log(w), propose T ~ Exp(a - rate)
  // Acceptance probability uniformly >= ~0.34 across all (a, rate)
  const double lam = a - rate;
  for (;;) {
    const double t = R::exp_rand() / lam;
    const double pen = rate * (std::expm1(-t) + t);
    if (R::exp_rand() >= pen) return std::exp(-t);
  }
}

inline double kap_slash(double delta, double a_shape) {
  const double w = sample_trunc_gamma_01(a_shape, 0.5 * delta);
  const double w_safe = (w > 1e-300) ? w : 1e-300;
  double kap = delta + 2.0 * R::exp_rand() / w_safe;
  return (kap < KAP_CAP && std::isfinite(kap)) ? kap : KAP_CAP;
}

// ---------- Log-space helpers for moments ----------

// log(I(a, x)) where I(a, x) = int_0^1 w^(a-1) exp(-x*w) dw
inline double log_slash_I(double a, double x) {
  if (x <= 1e-8) {
    double val = (1.0 / a) - x / (a + 1.0) + 0.5 * x * x / (a + 2.0);
    return std::log(val);
  }
  return R::lgammafn(a) - a * std::log(x) + R::pgamma(x, a, 1.0, 1, 1);
}

// Exact recurrence for I(a - 1, x) / I(a, x) with x = 0.5 * delta, a = q + 0.5 * p
inline double slash_ratio(double delta, double q, int p) {
  const double a = q + 0.5 * p;
  if (delta <= 1e-12) return a / (a - 1.0);
  const double x = 0.5 * delta;
  const double log_I = log_slash_I(a, x);
  const double log_term = -x - log_I;
  const double boundary = (log_term < -40.0) ? 0.0 : std::exp(log_term);
  return (x + boundary) / (a - 1.0);
}

// Accurate log(Phi(b) - Phi(a)) for all finite/infinite a < b
inline double log_pnorm_interval(double a, double b) {
  const bool fin_a = std::isfinite(a);
  const bool fin_b = std::isfinite(b);
  if (!fin_a && !fin_b) return 0.0;
  if (!fin_a) return R::pnorm(b, 0.0, 1.0, 1, 1);
  if (!fin_b) return R::pnorm(a, 0.0, 1.0, 0, 1);
  if (a > 0.0) {
    const double lp_hi = R::pnorm(a, 0.0, 1.0, 0, 1);
    const double lp_lo = R::pnorm(b, 0.0, 1.0, 0, 1);
    return lp_hi + log1mexp(lp_lo - lp_hi);
  }
  if (b < 0.0) {
    const double lp_hi = R::pnorm(b, 0.0, 1.0, 1, 1);
    const double lp_lo = R::pnorm(a, 0.0, 1.0, 1, 1);
    return lp_hi + log1mexp(lp_lo - lp_hi);
  }
  if (b - a < 1e-5) {
    return std::log(b - a) + R::dnorm(0.5 * (a + b), 0.0, 1.0, 1);
  }
  const double prob = R::pnorm(b, 0.0, 1.0, 1, 0) - R::pnorm(a, 0.0, 1.0, 1, 0);
  return (prob > 0.0) ? std::log(prob) : -arma::datum::inf;
}

// Accurate log(F_t(b; nu) - F_t(a; nu))
inline double log_pt_interval(double a, double b, double nu) {
  const bool fin_a = std::isfinite(a);
  const bool fin_b = std::isfinite(b);
  if (!fin_a && !fin_b) return 0.0;
  if (!fin_a) return R::pt(b, nu, 1, 1);
  if (!fin_b) return R::pt(a, nu, 0, 1);
  if (a > 0.0) {
    const double lp_hi = R::pt(a, nu, 0, 1);
    const double lp_lo = R::pt(b, nu, 0, 1);
    return lp_hi + log1mexp(lp_lo - lp_hi);
  }
  if (b < 0.0) {
    const double lp_hi = R::pt(b, nu, 1, 1);
    const double lp_lo = R::pt(a, nu, 1, 1);
    return lp_hi + log1mexp(lp_lo - lp_hi);
  }
  if (b - a < 1e-6) {
    return std::log(b - a) + R::dt(0.5 * (a + b), nu, 1);
  }
  const double prob = R::pt(b, nu, 1, 0) - R::pt(a, nu, 1, 0);
  return (prob > 0.0) ? std::log(prob) : -arma::datum::inf;
}

// ---------- Welford online mean & covariance accumulator ----------

struct StreamMoments {
  int p;
  int n;
  arma::vec mean;
  arma::mat M2;
  std::vector<double> delta_buf;

  explicit StreamMoments(int p_)
    : p(p_), n(0), mean(p_, arma::fill::zeros), M2(p_, p_, arma::fill::zeros), delta_buf(p_, 0.0) {}

  inline void update(const double* x) {
    ++n;
    const double inv_n = 1.0 / static_cast<double>(n);
    for (int j = 0; j < p; ++j) {
      const double d = x[j] - mean[j];
      delta_buf[j] = d;
      mean[j] += d * inv_n;
    }
    for (int c = 0; c < p; ++c) {
      const double dc_post = x[c] - mean[c];
      double* col = M2.colptr(c);
      for (int r = c; r < p; ++r) {
        col[r] += delta_buf[r] * dc_post;
      }
    }
  }

  void finalize_cov(arma::mat& cov_out) const {
    const double denom = (n > 1) ? static_cast<double>(n - 1) : 1.0;
    cov_out.set_size(p, p);
    for (int c = 0; c < p; ++c) {
      cov_out(c, c) = M2(c, c) / denom;
      for (int r = c + 1; r < p; ++r) {
        const double val = M2(r, c) / denom;
        cov_out(r, c) = val;
        cov_out(c, r) = val;
      }
    }
  }

  void finalize_rescaled(const arma::vec& mu,
                         const arma::vec& s,
                         arma::vec& mean_out,
                         arma::mat& cov_out) const {
    mean_out = mu + s % mean;
    finalize_cov(cov_out);
    for (int c = 0; c < p; ++c) {
      const double sc = s[c];
      for (int r = 0; r < p; ++r) {
        cov_out(r, c) *= s[r] * sc;
      }
    }
  }
};

// Internal streaming helpers used by moments_univariate.cpp
double stream_var_t_1d(double mu, double sigma, double nu,
                       double lower, double upper, int n, int burn, int lag);
double stream_var_pvii_1d(double mu, double sigma, double N, double nu,
                          double lower, double upper, int n, int burn, int lag);

} // namespace rellip

#endif // RELLIPTICAL_INTERNAL_H
