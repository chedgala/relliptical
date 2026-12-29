#include "relliptical_internal.h"

using namespace Rcpp;
using namespace arma;

namespace rellip {

// 16-point Gauss-Legendre nodes and weights on [-1, 1] for rare finite deep-tail TN
static const double GL16_X[8] = {
  0.09501250983763744, 0.28160355077925891, 0.45801677765722739, 0.61787624440264375,
  0.75540440835500303, 0.86563120238783174, 0.94457502307323258, 0.98940093499164993
};
static const double GL16_W[8] = {
  0.18945061045506850, 0.18260341504492359, 0.16915651939500254, 0.14959598881657673,
  0.12462897125553387, 0.09515851168249278, 0.06225352393864789, 0.02715245941175409
};

// Exact inverse Mills ratio excess: s(x) = phi(x)/(1 - Phi(x)) - x for x > 0
// Computed via backward continued fraction recurrence without cancellation
static double inv_mills_excess(double x) {
  // Continued fraction: 1 / (x + 2/(x + 3/(x + ...)))
  // Use 60 terms (converges to machine precision for x >= 5)
  double cf = 0.0;
  for (int k = 60; k >= 2; --k) {
    cf = static_cast<double>(k) / (x + cf);
  }
  return 1.0 / (x + cf);
}

// Compute standardized univariate Truncated Normal mean and variance on [a, b]
static void uni_norm_std(double a, double b, double& mean_z, double& var_z) {
  const bool fin_a = std::isfinite(a);
  const bool fin_b = std::isfinite(b);

  if (!fin_a && !fin_b) {
    mean_z = 0.0;
    var_z = 1.0;
    return;
  }

  // Deep upper tail [a, +Inf)
  if (!fin_b && a > 8.0) {
    const double s = inv_mills_excess(a);
    mean_z = a + s;
    if (a > 20.0) {
      const double inv_a2 = 1.0 / (a * a);
      var_z = inv_a2 * (1.0 - inv_a2 * (6.0 - inv_a2 * 50.0));
    } else {
      var_z = 1.0 - s * (a + s);
      if (var_z < 0.0) var_z = 0.0;
    }
    return;
  }

  // Deep lower tail (-Inf, b] by symmetry
  if (!fin_a && b < -8.0) {
    double m_pos, v_pos;
    uni_norm_std(-b, arma::datum::inf, m_pos, v_pos);
    mean_z = -m_pos;
    var_z = v_pos;
    return;
  }

  // Finite deep tail where naive variance formula cancels: shift to [0, w]
  if (fin_a && fin_b && (a > 8.0 || b < -8.0)) {
    const bool flip = (b < -8.0);
    const double lo = flip ? -b : a;
    const double hi = flip ? -a : b;
    const double w = hi - lo;
    // Density proportional to exp(-lo * u - 0.5 * u^2) on [0, w]
    // Integrate shifted moments over [0, min(w, 25 / lo)] via 16-pt GL
    const double u_max = std::min(w, 30.0 / lo);
    const double mid = 0.5 * u_max;
    const double half = 0.5 * u_max;
    double Z0 = 0.0, Z1 = 0.0, Z2 = 0.0;
    for (int i = 0; i < 8; ++i) {
      const double u1 = mid + half * GL16_X[i];
      const double u2 = mid - half * GL16_X[i];
      const double f1 = std::exp(-lo * u1 - 0.5 * u1 * u1) * GL16_W[i];
      const double f2 = std::exp(-lo * u2 - 0.5 * u2 * u2) * GL16_W[i];
      Z0 += f1 + f2;
      Z1 += u1 * f1 + u2 * f2;
      Z2 += u1 * u1 * f1 + u2 * u2 * f2;
    }
    const double mu_u = Z1 / Z0;
    const double v_u = std::max(0.0, Z2 / Z0 - mu_u * mu_u);
    mean_z = flip ? -(lo + mu_u) : (lo + mu_u);
    var_z = v_u;
    return;
  }

  // General case in log space
  const double lp = log_pnorm_interval(a, b);
  const double ra = fin_a ? std::exp(R::dnorm(a, 0.0, 1.0, 1) - lp) : 0.0;
  const double rb = fin_b ? std::exp(R::dnorm(b, 0.0, 1.0, 1) - lp) : 0.0;
  mean_z = ra - rb;
  const double term_a = fin_a ? (a * ra) : 0.0;
  const double term_b = fin_b ? (b * rb) : 0.0;
  var_z = 1.0 + term_a - term_b - mean_z * mean_z;
  if (var_z < 0.0) var_z = 0.0;
}

// Compute univariate Truncated Normal mean and variance on [a1, b1]
void uniNorm_cpp(double mu1, double sigma1, double a1, double b1,
                 double& meany, double& vary) {
  const double s11 = std::sqrt(sigma1);
  const double a = std::isfinite(a1) ? (a1 - mu1) / s11 : -arma::datum::inf;
  const double b = std::isfinite(b1) ? (b1 - mu1) / s11 :  arma::datum::inf;
  double mz, vz;
  uni_norm_std(a, b, mz, vz);
  meany = mu1 + s11 * mz;
  vary = sigma1 * vz;
}

// Univariate Truncated Student-t moments
void tuniv_cpp(double mu, double sigma, double nu, double lower, double upper,
               int n2, int n, int burn, int thinning,
               double& md0, double& vr0) {
  md0 = arma::datum::nan;
  vr0 = arma::datum::nan;

  const double s11 = std::sqrt(sigma);
  const bool fin_a = std::isfinite(lower);
  const bool fin_b = std::isfinite(upper);
  const double a = fin_a ? (lower - mu) / s11 : -arma::datum::inf;
  const double b = fin_b ? (upper - mu) / s11 :  arma::datum::inf;

  if (n2 == 1 || nu > 1.0) {
    const double lp = log_pt_interval(a, b, nu);
    double meanx = 0.0;

    if (nu == 1.0) {
      const double log_num = std::log1p(b * b) - std::log1p(a * a);
      meanx = log_num / (2.0 * M_PI * std::exp(lp));
    } else {
      const double log_c = R::lgammafn(0.5 * (nu + 1.0)) - R::lgammafn(0.5 * nu)
                         - 0.5 * std::log(nu * M_PI) - lp;
      const double ta = fin_a ? std::exp(log_c - 0.5 * (nu - 1.0) * std::log1p(a * a / nu)) : 0.0;
      const double tb = fin_b ? std::exp(log_c - 0.5 * (nu - 1.0) * std::log1p(b * b / nu)) : 0.0;
      meanx = (nu / (nu - 1.0)) * (ta - tb);
    }
    md0 = mu + s11 * meanx;

    if (nu > 2.0) {
      const double sc = std::sqrt((nu - 2.0) / nu);
      const double a2 = fin_a ? a * sc : -arma::datum::inf;
      const double b2 = fin_b ? b * sc :  arma::datum::inf;
      const double lp2 = log_pt_interval(a2, b2, nu - 2.0);
      const double ratio = std::exp(lp2 - lp);
      const double varx = (nu * (nu - 1.0) / (nu - 2.0)) * ratio - nu - meanx * meanx;
      vr0 = std::max(0.0, varx) * sigma;
    } else if (n2 == 1) {
      if (nu == 2.0) {
        const double inv_s2 = 1.0 / std::sqrt(2.0);
        const double varx = (std::asinh(b * inv_s2) - std::asinh(a * inv_s2)) / std::exp(lp)
                          - 2.0 - meanx * meanx;
        vr0 = std::max(0.0, varx) * sigma;
      } else {
        vr0 = stream_var_t_1d(mu, sigma, nu, lower, upper, n, burn, thinning);
      }
    }
  }
}

// Univariate Truncated Pearson VII moments
void PVIIuni_cpp(double mu, double sigma, double N, double nu,
                 double lower, double upper, int n2, int n, int burn, int thinning,
                 double& md0, double& vr0) {
  md0 = arma::datum::nan;
  vr0 = arma::datum::nan;

  const double s11 = std::sqrt(sigma);
  const bool fin_a = std::isfinite(lower);
  const bool fin_b = std::isfinite(upper);
  const double a = fin_a ? (lower - mu) / s11 : -arma::datum::inf;
  const double b = fin_b ? (upper - mu) / s11 :  arma::datum::inf;
  const double df1 = 2.0 * N - 1.0;

  if (n2 == 1 || N > 1.0) {
    const double nu1 = std::sqrt(df1 / nu);
    const double a1 = fin_a ? nu1 * a : -arma::datum::inf;
    const double b1 = fin_b ? nu1 * b :  arma::datum::inf;
    const double lp = log_pt_interval(a1, b1, df1);
    double meanx = 0.0;

    if (N == 1.0) {
      const double log_num = std::log(nu + b * b) - std::log(nu + a * a);
      meanx = std::sqrt(nu) / (2.0 * M_PI * std::exp(lp)) * log_num;
    } else {
      const double log_c = 0.5 * std::log(nu) + R::lgammafn(N) - R::lgammafn(N - 0.5)
                         - std::log(2.0) - 0.5 * std::log(M_PI) - lp;
      const double ta = fin_a ? std::exp(log_c + (1.0 - N) * std::log1p(a * a / nu)) : 0.0;
      const double tb = fin_b ? std::exp(log_c + (1.0 - N) * std::log1p(b * b / nu)) : 0.0;
      meanx = (ta - tb) / (N - 1.0);
    }
    md0 = mu + s11 * meanx;

    if (N > 1.5) {
      const double df2 = 2.0 * N - 3.0;
      const double nu2 = std::sqrt(df2 / nu);
      const double a2 = fin_a ? nu2 * a : -arma::datum::inf;
      const double b2 = fin_b ? nu2 * b :  arma::datum::inf;
      const double lp2 = log_pt_interval(a2, b2, df2);
      const double ratio = std::exp(lp2 - lp);
      const double varx = nu * (N - 1.0) / (N - 1.5) * ratio - nu - meanx * meanx;
      vr0 = std::max(0.0, varx) * sigma;
    } else if (n2 == 1) {
      if (N == 1.5) {
        const double inv_snu = 1.0 / std::sqrt(nu);
        const double varx = 0.5 * nu / std::exp(lp) * (std::asinh(b * inv_snu) - std::asinh(a * inv_snu))
                          - nu - meanx * meanx;
        vr0 = std::max(0.0, varx) * sigma;
      } else {
        vr0 = stream_var_pvii_1d(mu, sigma, N, nu, lower, upper, n, burn, thinning);
      }
    }
  }
}

// Univariate Truncated Contaminated Normal moments (log-space weights, zero underflow)
void CNunivar_cpp(double muk, double sigma1, double nu, double rho,
                  double a1, double b1, double& meany, double& vary, double& omega1) {
  const double s11 = std::sqrt(sigma1 / rho);
  const double s22 = std::sqrt(sigma1);
  const double a_1 = std::isfinite(a1) ? (a1 - muk) / s11 : -arma::datum::inf;
  const double b_1 = std::isfinite(b1) ? (b1 - muk) / s11 :  arma::datum::inf;
  const double a_2 = std::isfinite(a1) ? (a1 - muk) / s22 : -arma::datum::inf;
  const double b_2 = std::isfinite(b1) ? (b1 - muk) / s22 :  arma::datum::inf;

  const double ld1 = log_pnorm_interval(a_1, b_1);
  const double ld2 = log_pnorm_interval(a_2, b_2);
  const double lw1 = std::log(nu) + ld1;
  const double lw2 = std::log1p(-nu) + ld2;
  const double log_pi0 = logsumexp2(lw1, lw2);
  omega1 = std::exp(lw1 - log_pi0);
  const double omega2 = 1.0 - omega1;

  double mu1, var1, mu2, var2;
  uniNorm_cpp(muk, sigma1 / rho, a1, b1, mu1, var1);
  uniNorm_cpp(muk, sigma1,       a1, b1, mu2, var2);

  meany = omega1 * mu1 + omega2 * mu2;
  const double e2y = omega1 * (var1 + mu1 * mu1) + omega2 * (var2 + mu2 * mu2);
  vary = std::max(0.0, e2y - meany * meany);
}

} // namespace rellip
