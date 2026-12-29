#include "relliptical_internal.h"

using namespace Rcpp;
using namespace arma;

namespace rellip {

// Write scaled draw directly into row k of X
inline void store_draw(arma::mat& X, int k, const EllipPrep& st,
                       const arma::vec& mu) {
  const int p = st.p;
  for (int j = 0; j < p; ++j) {
    double val = mu[j] + st.s[j] * st.x[j];
    X(k, j) = std::isfinite(val) ? val : arma::datum::nan;
  }
}

// Bracketed Brent root-finder for strictly decreasing f(t) - y = 0
// Given lo where f(lo) >= y (or exact bracket [lo, hi])
static double brent_decreasing(const Function& gFUN, double lo, double f_lo,
                               double y, double tol = 1e-9, int max_iter = 100) {
  if (f_lo <= 0.0) return lo;

  // Exponentially expand upper bracket until gFUN(hi) - y <= 0
  double hi = std::max(2.0 * lo, lo + 1.0);
  double f_hi = as<double>(gFUN(hi)) - y;
  int expand = 0;
  while (f_hi > 0.0 && expand < 200) {
    lo = hi;
    f_lo = f_hi;
    hi = std::max(2.0 * hi, hi + 1.0);
    if (!std::isfinite(hi) || hi > 1e100) {
      return std::min(lo, 1e100);
    }
    f_hi = as<double>(gFUN(hi)) - y;
    ++expand;
  }
  if (f_hi == 0.0) return hi;
  if (f_hi > 0.0) return hi; // Fallback if bracket could not be closed

  // Standard Brent-Dekker iteration
  double a = lo, fa = f_lo;
  double b = hi, fb = f_hi;
  double c = a,  fc = fa;
  double d = b - a, e = d;
  const double eps = std::numeric_limits<double>::epsilon();

  for (int iter = 0; iter < max_iter; ++iter) {
    if (std::fabs(fc) < std::fabs(fb)) {
      a = b; b = c; c = a;
      fa = fb; fb = fc; fc = fa;
    }
    const double tol_act = 2.0 * eps * std::fabs(b) + 0.5 * tol;
    const double m = 0.5 * (c - b);
    if (std::fabs(m) <= tol_act || fb == 0.0) return b;

    if (std::fabs(e) >= tol_act && std::fabs(fa) > std::fabs(fb)) {
      const double s = fb / fa;
      double p_val, q_val;
      if (a == c) {
        p_val = 2.0 * m * s;
        q_val = 1.0 - s;
      } else {
        q_val = fa / fc;
        const double r = fb / fc;
        p_val = s * (2.0 * m * q_val * (q_val - r) - (b - a) * (r - 1.0));
        q_val = (q_val - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p_val > 0.0) q_val = -q_val; else p_val = -p_val;
      if (2.0 * p_val < std::min(3.0 * m * q_val - std::fabs(tol_act * q_val),
                                 std::fabs(e * q_val))) {
        e = d;
        d = p_val / q_val;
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
    if (std::fabs(d) > tol_act) {
      b += d;
    } else {
      b += (m > 0.0) ? tol_act : -tol_act;
    }
    fb = as<double>(gFUN(b)) - y;
    if ((fb > 0.0 && fc > 0.0) || (fb <= 0.0 && fc <= 0.0)) {
      c = a;
      fc = fa;
      d = b - a;
      e = d;
    }
  }
  return b;
}

double stream_var_t_1d(double mu, double sigma, double nu,
                       double lower, double upper, int n, int burn, int lag) {
  arma::vec mu_v(1); mu_v[0] = mu;
  arma::mat S_m(1, 1); S_m(0, 0) = sigma;
  arma::vec a_v(1); a_v[0] = lower;
  arma::vec b_v(1); b_v[0] = upper;
  EllipPrep st = prep_elliptical(mu_v, S_m, a_v, b_v);
  const double c_t = 2.0 / (nu + 1.0);
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
  }
  StreamMoments sm(1);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
    }
    sm.update(st.x.data());
  }
  arma::mat cov_z;
  sm.finalize_cov(cov_z);
  return cov_z(0, 0) * sigma;
}

double stream_var_pvii_1d(double mu, double sigma, double N, double nu,
                          double lower, double upper, int n, int burn, int lag) {
  arma::vec mu_v(1); mu_v[0] = mu;
  arma::mat S_m(1, 1); S_m(0, 0) = sigma;
  arma::vec a_v(1); a_v[0] = lower;
  arma::vec b_v(1); b_v[0] = upper;
  EllipPrep st = prep_elliptical(mu_v, S_m, a_v, b_v);
  const double inv_N = 1.0 / N;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
  }
  StreamMoments sm(1);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
    }
    sm.update(st.x.data());
  }
  arma::mat cov_z;
  sm.finalize_cov(cov_z);
  return cov_z(0, 0) * sigma;
}

} // namespace rellip

using namespace rellip;

// [[Rcpp::export]]
arma::mat rtnormal(int n, const arma::vec& mu, const arma::mat& Sigma,
                   const arma::vec& a, const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_normal(st.delta));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_normal(st.delta));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat rttrunc(int n, double nu, const arma::vec& mu, const arma::mat& Sigma,
                  const arma::vec& a, const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  const double c_t = 2.0 / (nu + p);
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat rtPE(int n, double beta, const arma::vec& mu, const arma::mat& Sigma,
               const arma::vec& a, const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  const double inv_beta = 1.0 / beta;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_pe(st.delta, beta, inv_beta));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_pe(st.delta, beta, inv_beta));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat rtPVII(int n, double N, double nu, const arma::vec& mu,
                 const arma::mat& Sigma, const arma::vec& a,
                 const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  const double inv_N = 1.0 / N;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat rtslash(int n, double nu, const arma::vec& mu, const arma::mat& Sigma,
                  const arma::vec& a, const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  const double a_shape = nu + 0.5 * p;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_slash(st.delta, a_shape));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_slash(st.delta, a_shape));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat rtCN(int n, double nu, double rho, const arma::vec& mu,
               const arma::mat& Sigma, const arma::vec& a,
               const arma::vec& b, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b);
  const int p = st.p;
  const double log_c1 = std::log(nu) + 0.5 * p * std::log(rho);
  const double log_c2 = std::log1p(-nu);
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_cn(st.delta, rho, log_c1, log_c2));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      slice_gibbs_sweep(st, kap_cn(st.delta, rho, log_c1, log_c2));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat randomG(int n, const arma::vec& mu, const arma::mat& Sigma,
                  const arma::vec& a, const arma::vec& b,
                  Function gFUN, Function ginvFUN, int burn, int lag) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b, true);
  const int p = st.p;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    const double gval = as<double>(gFUN(st.delta));
    const double y = R::unif_rand() * gval;
    const double kap = as<double>(ginvFUN(y));
    slice_gibbs_sweep(st, kap);
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      const double gval = as<double>(gFUN(st.delta));
      const double y = R::unif_rand() * gval;
      const double kap = as<double>(ginvFUN(y));
      slice_gibbs_sweep(st, kap);
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}

// [[Rcpp::export]]
arma::mat randomG_numeric(int n, const arma::vec& mu, const arma::mat& Sigma,
                          const arma::vec& a, const arma::vec& b,
                          Function gFUN, int burn, int lag, double tol = 1e-9) {
  RNGScope scope;
  EllipPrep st = prep_elliptical(mu, Sigma, a, b, true);
  const int p = st.p;
  arma::mat X(n, p);
  int sweep = 0;

  for (int i = 0; i < burn; ++i) {
    const double gval = as<double>(gFUN(st.delta));
    const double u = R::unif_rand();
    const double y = u * gval;
    const double kap = brent_decreasing(gFUN, st.delta, (1.0 - u) * gval, y, tol);
    slice_gibbs_sweep(st, kap);
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < lag; ++l) {
      const double gval = as<double>(gFUN(st.delta));
      const double u = R::unif_rand();
      const double y = u * gval;
      const double kap = brent_decreasing(gFUN, st.delta, (1.0 - u) * gval, y, tol);
      slice_gibbs_sweep(st, kap);
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    store_draw(X, k, st, mu);
  }
  return X;
}
