// core/dist.h - the probability distributions the book relies on.
//   Normal         : quantiles z_c = Phi^-1(c)                       (Sec. 2.2)
//   Student-t      : t VaR/ES, unit-variance innovations (Sec. 1.3, 2.2)
//   Chi-square     : asymptotic reference for LR backtests           (Sec. 5.2)
//   Binomial       : exact small-sample exception probabilities      (Sec. 5.2)
// Implemented from scratch (Lentz continued fractions, Acklam + Halley) so the
// library has no third-party dependency.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include "core/core.h"

namespace cpp4q::mrm::dist {

namespace detail {

/// Continued fraction for the regularised incomplete beta (modified Lentz).
inline double beta_cf(double a, double b, double x) {
  constexpr int max_iter = 400;
  constexpr double eps = 1e-15, tiny = 1e-300;
  const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
  double c = 1.0, d = 1.0 - qab * x / qap;
  if (std::abs(d) < tiny) d = tiny;
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= max_iter; ++m) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < tiny) d = tiny;
    c = 1.0 + aa / c;
    if (std::abs(c) < tiny) c = tiny;
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < tiny) d = tiny;
    c = 1.0 + aa / c;
    if (std::abs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::abs(del - 1.0) < eps) break;
  }
  return h;
}

}  // namespace detail

/// Regularised incomplete beta I_x(a, b).
[[nodiscard]] inline double incomplete_beta(double a, double b, double x) {
  if (x <= 0.0) return 0.0;
  if (x >= 1.0) return 1.0;
  const double ln_front = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                          a * std::log(x) + b * std::log1p(-x);
  const double front = std::exp(ln_front);
  if (x < (a + 1.0) / (a + b + 2.0))
    return front * detail::beta_cf(a, b, x) / a;
  return 1.0 - front * detail::beta_cf(b, a, 1.0 - x) / b;
}

namespace detail {
/// Series for P(a,x), valid for x < a + 1.
inline double gamma_p_series(double a, double x) {
  double sum = 1.0 / a, term = sum;
  for (int n = 1; n < 1000; ++n) {
    term *= x / (a + n);
    sum += term;
    if (std::abs(term) < std::abs(sum) * 1e-17) break;
  }
  return sum * std::exp(a * std::log(x) - x - std::lgamma(a));
}
/// Continued fraction for Q(a,x), valid for x >= a + 1 (modified Lentz).
inline double gamma_q_cf(double a, double x) {
  constexpr double tiny = 1e-300;
  double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
  for (int i = 1; i < 1000; ++i) {
    const double an = -i * (i - a);
    b += 2.0;
    d = an * d + b;
    if (std::abs(d) < tiny) d = tiny;
    c = b + an / c;
    if (std::abs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::abs(del - 1.0) < 1e-17) break;
  }
  return std::exp(a * std::log(x) - x - std::lgamma(a)) * h;
}
}  // namespace detail

/// Regularised lower incomplete gamma P(a, x).
[[nodiscard]] inline double incomplete_gamma_p(double a, double x) {
  if (x <= 0.0) return 0.0;
  return x < a + 1.0 ? detail::gamma_p_series(a, x)
                     : 1.0 - detail::gamma_q_cf(a, x);
}

/// Regularised upper incomplete gamma Q(a, x) = 1 - P(a, x), computed directly
/// so far-tail p-values keep their relative precision.
[[nodiscard]] inline double incomplete_gamma_q(double a, double x) {
  if (x <= 0.0) return 1.0;
  return x < a + 1.0 ? 1.0 - detail::gamma_p_series(a, x)
                     : detail::gamma_q_cf(a, x);
}

// ----------------------------------------------------------------- Normal --

[[nodiscard]] inline double norm_pdf(double x) noexcept {
  return std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
}
[[nodiscard]] inline double norm_cdf(double x) noexcept {
  return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

/// Phi^-1(p): Acklam's rational approximation polished by one Halley step
/// (relative error ~1e-15 over (0,1)).
[[nodiscard]] inline double norm_ppf(double p) {
  if (!(p > 0.0 && p < 1.0)) {
    if (p == 0.0) return -std::numeric_limits<double>::infinity();
    if (p == 1.0) return std::numeric_limits<double>::infinity();
    throw std::domain_error("norm_ppf: p outside [0,1]");
  }
  // 1-p is exact for p >= 0.5 (Sterbenz), so refine in the lower tail where
  // Phi(x) - p keeps full relative precision.
  if (p > 0.5) return -norm_ppf(1.0 - p);
  static constexpr double a[] = {-3.969683028665376e+01, 2.209460984245205e+02,
                                 -2.759285104469687e+02, 1.383577518672690e+02,
                                 -3.066479806614716e+01, 2.506628277459239e+00};
  static constexpr double b[] = {-5.447609879822406e+01, 1.615858368580409e+02,
                                 -1.556989798598866e+02, 6.680131188771972e+01,
                                 -1.328068155288572e+01};
  static constexpr double c[] = {-7.784894002430293e-03, -3.223964580411365e-01,
                                 -2.400758277161838e+00, -2.549732539343734e+00,
                                 4.374664141464968e+00,  2.938163982698783e+00};
  static constexpr double d[] = {7.784695709041462e-03, 3.224671290700398e-01,
                                 2.445134137142996e+00, 3.754408661907416e+00};
  constexpr double p_low = 0.02425;
  double x;
  if (p < p_low) {
    const double q = std::sqrt(-2.0 * std::log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  } else if (p <= 1.0 - p_low) {
    const double q = p - 0.5, r = q * q;
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) *
        q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
  } else {
    const double q = std::sqrt(-2.0 * std::log1p(-p));
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  }
  const double e = norm_cdf(x) - p;
  const double u =
      e * std::sqrt(2.0 * std::numbers::pi) * std::exp(0.5 * x * x);
  return x - u / (1.0 + 0.5 * x * u);
}

// -------------------------------------------------------------- Student-t --

[[nodiscard]] inline double t_pdf(double x, double nu) {
  const double ln = std::lgamma(0.5 * (nu + 1.0)) - std::lgamma(0.5 * nu) -
                    0.5 * std::log(nu * std::numbers::pi) -
                    0.5 * (nu + 1.0) * std::log1p(x * x / nu);
  return std::exp(ln);
}

[[nodiscard]] inline double t_cdf(double x, double nu) {
  const double tail = 0.5 * incomplete_beta(0.5 * nu, 0.5, nu / (nu + x * x));
  return x >= 0.0 ? 1.0 - tail : tail;
}

/// t_nu^-1(p) by safeguarded Newton iterations started from the normal
/// quantile.
[[nodiscard]] inline double t_ppf(double p, double nu) {
  if (!(p > 0.0 && p < 1.0)) throw std::domain_error("t_ppf: p outside (0,1)");
  if (p == 0.5) return 0.0;
  if (p < 0.5) return -t_ppf(1.0 - p, nu);
  double lo = 0.0, hi = 1.0;
  while (t_cdf(hi, nu) < p) hi *= 2.0;
  double x = std::clamp(norm_ppf(p), lo, hi);
  for (int i = 0; i < 200; ++i) {
    const double f = t_cdf(x, nu) - p;
    if (f > 0.0)
      hi = x;
    else
      lo = x;
    double nx = x - f / t_pdf(x, nu);
    if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
    if (std::abs(nx - x) < 1e-14 * std::max(1.0, std::abs(x))) return nx;
    x = nx;
  }
  return x;
}

/// Scale factor that turns a standard t_nu draw into a unit-variance
/// innovation: Z = T * sqrt((nu-2)/nu), nu > 2   (Sec. 1.3).
[[nodiscard]] inline double t_unit_variance_scale(double nu) {
  if (!(nu > 2.0)) throw std::domain_error("unit-variance t needs nu > 2");
  return std::sqrt((nu - 2.0) / nu);
}

// ------------------------------------------------------------- Chi-square --

[[nodiscard]] inline double chi2_cdf(double x, double k) {
  return incomplete_gamma_p(0.5 * k, 0.5 * x);
}
[[nodiscard]] inline double chi2_sf(double x, double k) {
  return incomplete_gamma_q(0.5 * k, 0.5 * x);
}

// --------------------------------------------------------------- Binomial --

[[nodiscard]] inline double binom_pmf(int k, int n, double p) {
  if (k < 0 || k > n) return 0.0;
  const double ln = std::lgamma(n + 1.0) - std::lgamma(k + 1.0) -
                    std::lgamma(n - k + 1.0) + (k ? k * std::log(p) : 0.0) +
                    (n - k ? (n - k) * std::log1p(-p) : 0.0);
  return std::exp(ln);
}

/// P[X <= k] for X ~ Bin(n, p).
[[nodiscard]] inline double binom_cdf(int k, int n, double p) {
  if (k < 0) return 0.0;
  if (k >= n) return 1.0;
  return incomplete_beta(n - k, k + 1.0, 1.0 - p);
}

}  // namespace cpp4q::mrm::dist
