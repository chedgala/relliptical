#include "relliptical_internal.h"

using namespace Rcpp;
using namespace arma;

namespace rellip {

// Forward declarations from moments_univariate.cpp
void uniNorm_cpp(double mu1, double sigma1, double a1, double b1,
                 double& meany, double& vary);
void tuniv_cpp(double mu, double sigma, double nu, double lower, double upper,
               int n2, int n, int burn, int thinning,
               double& md0, double& vr0);
void PVIIuni_cpp(double mu, double sigma, double N, double nu,
                 double lower, double upper, int n2, int n, int burn, int thinning,
                 double& md0, double& vr0);
void CNunivar_cpp(double muk, double sigma1, double nu, double rho,
                  double a1, double b1, double& meany, double& vary, double& omega1);

static inline Rcpp::List wrap_moments(const arma::vec& mean0,
                                      const arma::mat& mom20,
                                      const arma::mat& var0) {
  return Rcpp::List::create(Rcpp::Named("EY")   = mean0,
                            Rcpp::Named("EYY")  = 0.5 * (mom20 + mom20.t()),
                            Rcpp::Named("VarY") = 0.5 * (var0 + var0.t()));
}

// Streaming MC moments for Normal
static void stream_normal_moments(const arma::vec& mu, const arma::mat& Sigma,
                                  const arma::vec& lower, const arma::vec& upper,
                                  int n, int burn, int thinning,
                                  arma::vec& mean_out, arma::mat& cov_out) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_normal(st.delta));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(st.p);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_normal(st.delta));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
}

// Streaming MC moments for Student-t
static void stream_t_moments(const arma::vec& mu, const arma::mat& Sigma, double nu,
                             const arma::vec& lower, const arma::vec& upper,
                             int n, int burn, int thinning,
                             arma::vec& mean_out, arma::mat& cov_out) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  const double c_t = 2.0 / (nu + st.p);
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(st.p);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_t(st.delta, nu, c_t));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
}

// Streaming MC moments for Power Exponential
static void stream_pe_moments(const arma::vec& mu, const arma::mat& Sigma, double beta,
                              const arma::vec& lower, const arma::vec& upper,
                              int n, int burn, int thinning,
                              arma::vec& mean_out, arma::mat& cov_out) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  const double inv_beta = 1.0 / beta;
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_pe(st.delta, beta, inv_beta));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(st.p);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_pe(st.delta, beta, inv_beta));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
}

// Streaming MC moments for Pearson VII
static void stream_pvii_moments(const arma::vec& mu, const arma::mat& Sigma,
                                double N, double nu,
                                const arma::vec& lower, const arma::vec& upper,
                                int n, int burn, int thinning,
                                arma::vec& mean_out, arma::mat& cov_out) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  const double inv_N = 1.0 / N;
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(st.p);
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_pvii(st.delta, nu, inv_N));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
}

// Streaming MC moments for Slash (optional inline omega21 via slash_ratio)
static void stream_slash_moments(const arma::vec& mu, const arma::mat& Sigma, double nu,
                                 const arma::vec& lower, const arma::vec& upper,
                                 int n, int burn, int thinning, bool need_omega,
                                 arma::vec& mean_out, arma::mat& cov_out, double& omega21) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  const int p = st.p;
  const double a_shape = nu + 0.5 * p;
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_slash(st.delta, a_shape));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(p);
  double omega_sum = 0.0;
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_slash(st.delta, a_shape));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
    if (need_omega) {
      omega_sum += slash_ratio(st.delta, nu, p);
    }
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
  omega21 = need_omega ? (omega_sum / static_cast<double>(n)) : arma::datum::nan;
}

// Streaming MC moments for Contaminated Normal (optional inline omega1 via logistic)
static void stream_cn_moments(const arma::vec& mu, const arma::mat& Sigma,
                              double nu, double rho,
                              const arma::vec& lower, const arma::vec& upper,
                              int n, int burn, int thinning, bool need_omega,
                              arma::vec& mean_out, arma::mat& cov_out, double& omega1) {
  EllipPrep st = prep_elliptical(mu, Sigma, lower, upper);
  const int p = st.p;
  const double log_c1 = std::log(nu) + 0.5 * p * std::log(rho);
  const double log_c2 = std::log1p(-nu);
  const double c_logit = log_c1 - log_c2;
  const double half_1mrho = 0.5 * (1.0 - rho);
  int sweep = 0;
  for (int i = 0; i < burn; ++i) {
    slice_gibbs_sweep(st, kap_cn(st.delta, rho, log_c1, log_c2));
    if ((++sweep & 1023) == 0) refresh_slice_state(st);
  }
  StreamMoments sm(p);
  double omega_sum = 0.0;
  for (int k = 0; k < n; ++k) {
    for (int l = 0; l < thinning; ++l) {
      slice_gibbs_sweep(st, kap_cn(st.delta, rho, log_c1, log_c2));
      if ((++sweep & 1023) == 0) refresh_slice_state(st);
    }
    sm.update(st.x.data());
    if (need_omega) {
      const double eta = c_logit + half_1mrho * st.delta;
      if (eta >= 0.0) {
        omega_sum += 1.0 / (1.0 + std::exp(-eta));
      } else {
        const double e = std::exp(eta);
        omega_sum += e / (1.0 + e);
      }
    }
  }
  sm.finalize_rescaled(mu, st.s, mean_out, cov_out);
  omega1 = need_omega ? (omega_sum / static_cast<double>(n)) : arma::datum::nan;
}

} // namespace rellip

using namespace rellip;

// [[Rcpp::export]]
Rcpp::List Tmoment(const arma::vec& mu, const arma::mat& Sigma, double nu,
                   const arma::vec& lower, const arma::vec& upper,
                   int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);       mean0.fill(arma::datum::nan);
  arma::mat var0(p, p);     var0.fill(arma::datum::nan);
  arma::mat mom20(p, p);    mom20.fill(arma::datum::nan);

  if (lind == p) {
    if (nu > 1.0) {
      mean0 = mu;
      if (nu > 2.0) {
        var0 = Sigma * (nu / (nu - 2.0));
        mom20 = var0 + mean0 * mean0.t();
      }
    }
  } else {
    arma::uvec ind0 = intersect(find_finite(lower), find_finite(upper));
    const int n2 = static_cast<int>(ind0.size());

    if (lind == 0 && p == 1) {
      double md0, vr0;
      tuniv_cpp(mu[0], Sigma(0, 0), nu, lower[0], upper[0], n2, n, burn, thinning, md0, vr0);
      mean0[0] = md0;
      var0(0, 0) = vr0;
      mom20(0, 0) = vr0 + md0 * md0;
    } else if (lind == 0 && p > 1) {
      const double d = n2 + nu;
      if (d > 1.0) {
        stream_t_moments(mu, Sigma, nu, lower, upper, n, burn, thinning, mean0, var0);
        mom20 = var0 + mean0 * mean0.t();
        if (d <= 2.0) {
          if (n2 > 0) {
            arma::uvec ind3 = unique(join_vert(find_nonfinite(lower), find_nonfinite(upper)));
            arma::mat Anan(ind3.size(), ind3.size()); Anan.fill(arma::datum::nan);
            var0(ind3, ind3) = Anan;
            mom20(ind3, ind3) = Anan;
          } else {
            var0.fill(arma::datum::nan);
            mom20.fill(arma::datum::nan);
          }
        }
      }
    } else if (lind == p - 1 && p > 1) {
      const double d = n2 + nu;
      if (d > 1.0) {
        arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
        const arma::uword i1 = ind1[0];
        double mx, vx;
        tuniv_cpp(mu[i1], Sigma(i1, i1), nu, lower[i1], upper[i1], n2, n, burn, thinning, mx, vx);
        mean0[i1] = mx;
        const double inv_s11 = 1.0 / Sigma(i1, i1);
        const double diff1 = mx - mu[i1];
        mean0(ind2) = mu(ind2) + (diff1 * inv_s11) * Sigma(ind2, ind1);
        if (d > 2.0) {
          var0(i1, i1) = vx;
          const double omega21 = (nu + (vx + diff1 * diff1) * inv_s11) / (nu - 1.0);
          var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                           - ((omega21 - vx * inv_s11) * inv_s11) * Sigma(ind2, ind1) * Sigma(ind1, ind2);
          var0(ind2, ind1) = (vx * inv_s11) * Sigma(ind2, ind1);
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
        } else if (n2 > 0) {
          const arma::uword i0 = ind0[0];
          const double inv_s00 = 1.0 / Sigma(i0, i0);
          var0(i0, i0) = vx;
          var0(ind2, ind0) = (vx * inv_s00) * Sigma(ind2, ind0);
          var0(ind0, ind2) = var0(ind2, ind0).t();
          mom20 = var0 + mean0 * mean0.t();
        }
      }
    } else {
      const double d = n2 + nu;
      if (d > 1.0) {
        arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
        arma::mat S11 = Sigma(ind1, ind1);
        arma::mat sigInv = inv_spd_safe(S11);
        arma::vec m1;
        arma::mat v1;
        stream_t_moments(mu(ind1), S11, nu, lower(ind1), upper(ind1), n, burn, thinning, m1, v1);
        const arma::vec diff1 = m1 - mu(ind1);
        const arma::mat S21_inv = Sigma(ind2, ind1) * sigInv;
        mean0(ind1) = m1;
        mean0(ind2) = mu(ind2) + S21_inv * diff1;
        if (d > 2.0) {
          var0(ind1, ind1) = v1;
          const arma::mat Iden = eye(ind1.size(), ind1.size());
          const double omega21 = (nu + arma::trace(v1 * sigInv)
                                  + as_scalar(diff1.t() * sigInv * diff1))
                                 / (nu + ind1.size() - 2.0);
          var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                           - S21_inv * (omega21 * Iden - v1 * sigInv) * Sigma(ind1, ind2);
          var0(ind2, ind1) = S21_inv * v1;
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
        } else if (n2 > 0) {
          var0(ind1, ind1) = v1;
          var0(ind2, ind1) = S21_inv * v1;
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
          arma::uvec ind3 = unique(join_vert(find_nonfinite(lower), find_nonfinite(upper)));
          arma::mat Anan(ind3.size(), ind3.size()); Anan.fill(arma::datum::nan);
          var0(ind3, ind3) = Anan;
          mom20(ind3, ind3) = Anan;
        }
      }
    }
  }
  return wrap_moments(mean0, mom20, var0);
}

// [[Rcpp::export]]
Rcpp::List Nmoment(const arma::vec& mu, const arma::mat& Sigma,
                   const arma::vec& lower, const arma::vec& upper,
                   int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);
  arma::mat var0(p, p);
  arma::mat mom20(p, p);

  if (lind == p) {
    mean0 = mu;
    var0 = Sigma;
    mom20 = var0 + mean0 * mean0.t();
  } else if (lind == 0 && p == 1) {
    double md0, vr0;
    uniNorm_cpp(mu[0], Sigma(0, 0), lower[0], upper[0], md0, vr0);
    mean0[0] = md0;
    var0(0, 0) = vr0;
    mom20(0, 0) = vr0 + md0 * md0;
  } else if (lind == 0 && p > 1) {
    stream_normal_moments(mu, Sigma, lower, upper, n, burn, thinning, mean0, var0);
    mom20 = var0 + mean0 * mean0.t();
  } else {
    arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
    if (lind == p - 1 && p > 1) {
      const arma::uword i1 = ind1[0];
      double mx, vx;
      uniNorm_cpp(mu[i1], Sigma(i1, i1), lower[i1], upper[i1], mx, vx);
      const double inv_s11 = 1.0 / Sigma(i1, i1);
      mean0[i1] = mx;
      mean0(ind2) = mu(ind2) + ((mx - mu[i1]) * inv_s11) * Sigma(ind2, ind1);
      var0(i1, i1) = vx;
      var0(ind2, ind1) = (vx * inv_s11) * Sigma(ind2, ind1);
      var0(ind1, ind2) = var0(ind2, ind1).t();
      var0(ind2, ind2) = Sigma(ind2, ind2)
                       - ((1.0 - vx * inv_s11) * inv_s11) * Sigma(ind2, ind1) * Sigma(ind1, ind2);
      mom20 = var0 + mean0 * mean0.t();
    } else {
      arma::mat S11 = Sigma(ind1, ind1);
      arma::mat sigInv = inv_spd_safe(S11);
      arma::vec m1;
      arma::mat v1;
      stream_normal_moments(mu(ind1), S11, lower(ind1), upper(ind1), n, burn, thinning, m1, v1);
      const arma::mat Iden = eye(ind1.size(), ind1.size());
      const arma::mat S21_inv = Sigma(ind2, ind1) * sigInv;
      mean0(ind1) = m1;
      mean0(ind2) = mu(ind2) + S21_inv * (m1 - mu(ind1));
      var0(ind1, ind1) = v1;
      var0(ind2, ind2) = Sigma(ind2, ind2) - S21_inv * (Iden - v1 * sigInv) * Sigma(ind1, ind2);
      var0(ind2, ind1) = S21_inv * v1;
      var0(ind1, ind2) = var0(ind2, ind1).t();
      mom20 = var0 + mean0 * mean0.t();
    }
  }
  return wrap_moments(mean0, mom20, var0);
}

// [[Rcpp::export]]
Rcpp::List PEmoment(const arma::vec& mu, const arma::mat& Sigma, double beta,
                    const arma::vec& lower, const arma::vec& upper,
                    int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);
  arma::mat var0(p, p);
  arma::mat mom20(p, p);

  if (lind == p) {
    mean0 = mu;
    const double scale = std::exp((LOG2 / beta) + R::lgammafn((p + 2.0) / (2.0 * beta))
                                  - R::lgammafn(p / (2.0 * beta))) / p;
    var0 = scale * Sigma;
    mom20 = var0 + mean0 * mean0.t();
  } else {
    stream_pe_moments(mu, Sigma, beta, lower, upper, n, burn, thinning, mean0, var0);
    mom20 = var0 + mean0 * mean0.t();
  }
  return wrap_moments(mean0, mom20, var0);
}

// [[Rcpp::export]]
Rcpp::List PVIImoment(const arma::vec& mu, const arma::mat& Sigma, double N, double nu,
                      const arma::vec& lower, const arma::vec& upper,
                      int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);       mean0.fill(arma::datum::nan);
  arma::mat var0(p, p);     var0.fill(arma::datum::nan);
  arma::mat mom20(p, p);    mom20.fill(arma::datum::nan);

  if (lind == p) {
    if (N > 0.5 * (p + 1.0)) {
      mean0 = mu;
      if (N > 0.5 * (p + 2.0)) {
        var0 = (nu / (2.0 * N - p - 2.0)) * Sigma;
        mom20 = var0 + mean0 * mean0.t();
      }
    }
  } else {
    arma::uvec ind0 = intersect(find_finite(lower), find_finite(upper));
    const int n2 = static_cast<int>(ind0.size());

    if (lind == 0 && p == 1) {
      double md0, vr0;
      PVIIuni_cpp(mu[0], Sigma(0, 0), N, nu, lower[0], upper[0], n2, n, burn, thinning, md0, vr0);
      mean0[0] = md0;
      var0(0, 0) = vr0;
      mom20(0, 0) = vr0 + md0 * md0;
    } else if (lind == 0 && p > 1) {
      const double d = p - n2;
      if (N > 0.5 * (d + 1.0)) {
        stream_pvii_moments(mu, Sigma, N, nu, lower, upper, n, burn, thinning, mean0, var0);
        mom20 = var0 + mean0 * mean0.t();
        if (N <= 0.5 * (d + 2.0)) {
          if (n2 > 0) {
            arma::uvec ind3 = unique(join_vert(find_nonfinite(lower), find_nonfinite(upper)));
            arma::mat Anan(ind3.size(), ind3.size()); Anan.fill(arma::datum::nan);
            var0(ind3, ind3) = Anan;
            mom20(ind3, ind3) = Anan;
          } else {
            var0.fill(arma::datum::nan);
            mom20.fill(arma::datum::nan);
          }
        }
      }
    } else if (lind == p - 1 && p > 1) {
      const double d = p - n2;
      if (N > 0.5 * (d + 1.0)) {
        arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
        const arma::uword i1 = ind1[0];
        double mx, vx;
        PVIIuni_cpp(mu[i1], Sigma(i1, i1), N - 0.5 * lind, nu, lower[i1], upper[i1],
                    n2, n, burn, thinning, mx, vx);
        const double inv_s11 = 1.0 / Sigma(i1, i1);
        const double diff1 = mx - mu[i1];
        mean0[i1] = mx;
        mean0(ind2) = mu(ind2) + (diff1 * inv_s11) * Sigma(ind2, ind1);
        if (N > 0.5 * (d + 2.0)) {
          var0(i1, i1) = vx;
          const double omega21 = (nu + (vx + diff1 * diff1) * inv_s11) / (2.0 * N - lind - 2.0);
          var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                           - ((omega21 - vx * inv_s11) * inv_s11) * Sigma(ind2, ind1) * Sigma(ind1, ind2);
          var0(ind2, ind1) = (vx * inv_s11) * Sigma(ind2, ind1);
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
        } else if (n2 > 0) {
          const arma::uword i0 = ind0[0];
          const double inv_s00 = 1.0 / Sigma(i0, i0);
          var0(i0, i0) = vx;
          var0(ind2, ind0) = (vx * inv_s00) * Sigma(ind2, ind0);
          var0(ind0, ind2) = var0(ind2, ind0).t();
          mom20 = var0 + mean0 * mean0.t();
        }
      }
    } else {
      const double d = p - n2;
      if (N > 0.5 * (d + 1.0)) {
        arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
        arma::mat S11 = Sigma(ind1, ind1);
        arma::mat sigInv = inv_spd_safe(S11);
        arma::vec m1;
        arma::mat v1;
        stream_pvii_moments(mu(ind1), S11, N - 0.5 * lind, nu,
                            lower(ind1), upper(ind1), n, burn, thinning, m1, v1);
        const arma::vec diff1 = m1 - mu(ind1);
        const arma::mat S21_inv = Sigma(ind2, ind1) * sigInv;
        mean0(ind1) = m1;
        mean0(ind2) = mu(ind2) + S21_inv * diff1;
        if (N > 0.5 * (d + 2.0)) {
          var0(ind1, ind1) = v1;
          const arma::mat Iden = eye(ind1.size(), ind1.size());
          const double omega21 = (nu + arma::trace(v1 * sigInv)
                                  + as_scalar(diff1.t() * sigInv * diff1))
                                 / (2.0 * N - lind - 2.0);
          var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                           - S21_inv * (omega21 * Iden - v1 * sigInv) * Sigma(ind1, ind2);
          var0(ind2, ind1) = S21_inv * v1;
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
        } else if (n2 > 0) {
          var0(ind1, ind1) = v1;
          var0(ind2, ind1) = S21_inv * v1;
          var0(ind1, ind2) = var0(ind2, ind1).t();
          mom20 = var0 + mean0 * mean0.t();
          arma::uvec ind3 = unique(join_vert(find_nonfinite(lower), find_nonfinite(upper)));
          arma::mat Anan(ind3.size(), ind3.size()); Anan.fill(arma::datum::nan);
          var0(ind3, ind3) = Anan;
          mom20(ind3, ind3) = Anan;
        }
      }
    }
  }
  return wrap_moments(mean0, mom20, var0);
}

// [[Rcpp::export]]
Rcpp::List Slashmoment(const arma::vec& mu, const arma::mat& Sigma, double nu,
                       const arma::vec& lower, const arma::vec& upper,
                       int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);
  arma::mat var0(p, p);     var0.fill(arma::datum::nan);
  arma::mat mom20(p, p);    mom20.fill(arma::datum::nan);

  if (lind == p) {
    mean0 = mu;
    if (nu > 1.0) {
      var0 = (nu / (nu - 1.0)) * Sigma;
      mom20 = var0 + mean0 * mean0.t();
    }
  } else if (lind == 0) {
    double dummy = 0.0;
    arma::mat cov_tmp;
    stream_slash_moments(mu, Sigma, nu, lower, upper, n, burn, thinning, false,
                         mean0, cov_tmp, dummy);
    if (nu > 1.0) {
      var0 = cov_tmp;
      mom20 = var0 + mean0 * mean0.t();
    }
  } else {
    arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
    arma::mat S11 = Sigma(ind1, ind1);
    arma::mat sigInv = inv_spd_safe(S11);
    arma::vec m1;
    arma::mat v1;
    double omega21 = 0.0;
    stream_slash_moments(mu(ind1), S11, nu, lower(ind1), upper(ind1),
                         n, burn, thinning, (nu > 1.0), m1, v1, omega21);
    const arma::mat S21_inv = Sigma(ind2, ind1) * sigInv;
    mean0(ind1) = m1;
    mean0(ind2) = mu(ind2) + S21_inv * (m1 - mu(ind1));
    if (nu > 1.0) {
      const arma::mat Iden = eye(ind1.size(), ind1.size());
      var0(ind1, ind1) = v1;
      var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                       - S21_inv * (omega21 * Iden - v1 * sigInv) * Sigma(ind1, ind2);
      var0(ind2, ind1) = S21_inv * v1;
      var0(ind1, ind2) = var0(ind2, ind1).t();
      mom20 = var0 + mean0 * mean0.t();
    }
  }
  return wrap_moments(mean0, mom20, var0);
}

// [[Rcpp::export]]
Rcpp::List CNmoment(const arma::vec& mu, const arma::mat& Sigma, double nu, double rho,
                    const arma::vec& lower, const arma::vec& upper,
                    int n, int burn, int thinning) {
  RNGScope scope;
  const int p = static_cast<int>(mu.size());
  arma::uvec ind2 = intersect(find_nonfinite(lower), find_nonfinite(upper));
  const int lind = static_cast<int>(ind2.size());

  arma::vec mean0(p);
  arma::mat var0(p, p);
  arma::mat mom20(p, p);

  if (lind == p) {
    mean0 = mu;
    var0 = (nu / rho + 1.0 - nu) * Sigma;
    mom20 = var0 + mean0 * mean0.t();
  } else if (lind == 0 && p == 1) {
    double md0, vr0, omega1;
    CNunivar_cpp(mu[0], Sigma(0, 0), nu, rho, lower[0], upper[0], md0, vr0, omega1);
    mean0[0] = md0;
    var0(0, 0) = vr0;
    mom20(0, 0) = vr0 + md0 * md0;
  } else if (lind == 0 && p > 1) {
    double dummy = 0.0;
    stream_cn_moments(mu, Sigma, nu, rho, lower, upper, n, burn, thinning, false,
                      mean0, var0, dummy);
    mom20 = var0 + mean0 * mean0.t();
  } else {
    arma::uvec ind1 = unique(join_vert(find_finite(lower), find_finite(upper)));
    if (lind == p - 1 && p > 1) {
      const arma::uword i1 = ind1[0];
      double mx, vx, omega1;
      CNunivar_cpp(mu[i1], Sigma(i1, i1), nu, rho, lower[i1], upper[i1], mx, vx, omega1);
      const double inv_s11 = 1.0 / Sigma(i1, i1);
      const double omega21 = omega1 / rho + 1.0 - omega1;
      mean0[i1] = mx;
      mean0(ind2) = mu(ind2) + ((mx - mu[i1]) * inv_s11) * Sigma(ind2, ind1);
      var0(i1, i1) = vx;
      var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                       - ((omega21 - vx * inv_s11) * inv_s11) * Sigma(ind2, ind1) * Sigma(ind1, ind2);
      var0(ind2, ind1) = (vx * inv_s11) * Sigma(ind2, ind1);
      var0(ind1, ind2) = var0(ind2, ind1).t();
      mom20 = var0 + mean0 * mean0.t();
    } else {
      arma::mat S11 = Sigma(ind1, ind1);
      arma::mat sigInv = inv_spd_safe(S11);
      arma::vec m1;
      arma::mat v1;
      double omega1 = 0.0;
      stream_cn_moments(mu(ind1), S11, nu, rho, lower(ind1), upper(ind1),
                        n, burn, thinning, true, m1, v1, omega1);
      const double omega21 = omega1 / rho + 1.0 - omega1;
      const arma::mat Iden = eye(ind1.size(), ind1.size());
      const arma::mat S21_inv = Sigma(ind2, ind1) * sigInv;
      mean0(ind1) = m1;
      mean0(ind2) = mu(ind2) + S21_inv * (m1 - mu(ind1));
      var0(ind1, ind1) = v1;
      var0(ind2, ind2) = omega21 * Sigma(ind2, ind2)
                       - S21_inv * (omega21 * Iden - v1 * sigInv) * Sigma(ind1, ind2);
      var0(ind2, ind1) = S21_inv * v1;
      var0(ind1, ind2) = var0(ind2, ind1).t();
      mom20 = var0 + mean0 * mean0.t();
    }
  }
  return wrap_moments(mean0, mom20, var0);
}
