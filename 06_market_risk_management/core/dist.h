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
inline double BetaCf(double a, double b, double x) {
  constexpr int kMaxIter = 400;
  constexpr double kEps = 1e-15, kTiny = 1e-300;
  const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
  double c = 1.0, d = 1.0 - qab * x / qap;
  if (std::abs(d) < kTiny) d = kTiny;
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= kMaxIter; ++m) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < kTiny) d = kTiny;
    c = 1.0 + aa / c;
    if (std::abs(c) < kTiny) c = kTiny;
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < kTiny) d = kTiny;
    c = 1.0 + aa / c;
    if (std::abs(c) < kTiny) c = kTiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::abs(del - 1.0) < kEps) break;
  }
  return h;
}

}  // namespace detail

/// Regularised incomplete beta I_x(a, b).
[[nodiscard]] inline double IncompleteBeta(double a, double b, double x) {
  if (x <= 0.0) return 0.0;
  if (x >= 1.0) return 1.0;
  const double ln_front = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                          a * std::log(x) + b * std::log1p(-x);
  const double front = std::exp(ln_front);
  if (x < (a + 1.0) / (a + b + 2.0)) return front * detail::BetaCf(a, b, x) / a;
  return 1.0 - front * detail::BetaCf(b, a, 1.0 - x) / b;
}

namespace detail {
/// Series for P(a,x), valid for x < a + 1.
inline double GammaPSeries(double a, double x) {
  double sum = 1.0 / a, term = sum;
  for (int n = 1; n < 1000; ++n) {
    term *= x / (a + n);
    sum += term;
    if (std::abs(term) < std::abs(sum) * 1e-17) break;
  }
  return sum * std::exp(a * std::log(x) - x - std::lgamma(a));
}
/// Continued fraction for Q(a,x), valid for x >= a + 1 (modified Lentz).
inline double GammaQCf(double a, double x) {
  constexpr double kTiny = 1e-300;
  double b = x + 1.0 - a, c = 1.0 / kTiny, d = 1.0 / b, h = d;
  for (int i = 1; i < 1000; ++i) {
    const double an = -i * (i - a);
    b += 2.0;
    d = an * d + b;
    if (std::abs(d) < kTiny) d = kTiny;
    c = b + an / c;
    if (std::abs(c) < kTiny) c = kTiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::abs(del - 1.0) < 1e-17) break;
  }
  return std::exp(a * std::log(x) - x - std::lgamma(a)) * h;
}
}  // namespace detail

/// Regularised lower incomplete gamma P(a, x).
[[nodiscard]] inline double IncompleteGammaP(double a, double x) {
  if (x <= 0.0) return 0.0;
  return x < a + 1.0 ? detail::GammaPSeries(a, x)
                     : 1.0 - detail::GammaQCf(a, x);
}

/// Regularised upper incomplete gamma Q(a, x) = 1 - P(a, x), computed directly
/// so far-tail p-values keep their relative precision.
[[nodiscard]] inline double IncompleteGammaQ(double a, double x) {
  if (x <= 0.0) return 1.0;
  return x < a + 1.0 ? 1.0 - detail::GammaPSeries(a, x)
                     : detail::GammaQCf(a, x);
}

// ----------------------------------------------------------------- Normal --

[[nodiscard]] inline double NormPdf(double x) noexcept {
  return std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
}
[[nodiscard]] inline double NormCdf(double x) noexcept {
  return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

/// Phi^-1(p): Acklam's rational approximation polished by one Halley step
/// (relative error ~1e-15 over (0,1)).
[[nodiscard]] inline double NormPpf(double p) {
  if (!(p > 0.0 && p < 1.0)) {
    if (p == 0.0) return -std::numeric_limits<double>::infinity();
    if (p == 1.0) return std::numeric_limits<double>::infinity();
    throw std::domain_error("norm_ppf: p outside [0,1]");
  }
  // 1-p is exact for p >= 0.5 (Sterbenz), so refine in the lower tail where
  // Phi(x) - p keeps full relative precision.
  if (p > 0.5) return -NormPpf(1.0 - p);
  static constexpr double kA[] = {
      -3.969683028665376e+01, 2.209460984245205e+02,  -2.759285104469687e+02,
      1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
  static constexpr double kB[] = {-5.447609879822406e+01, 1.615858368580409e+02,
                                  -1.556989798598866e+02, 6.680131188771972e+01,
                                  -1.328068155288572e+01};
  static constexpr double kC[] = {
      -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
      -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
  static constexpr double kD[] = {7.784695709041462e-03, 3.224671290700398e-01,
                                  2.445134137142996e+00, 3.754408661907416e+00};
  constexpr double kPLow = 0.02425;
  double x;
  if (p < kPLow) {
    const double q = std::sqrt(-2.0 * std::log(p));
    x = (((((kC[0] * q + kC[1]) * q + kC[2]) * q + kC[3]) * q + kC[4]) * q +
         kC[5]) /
        ((((kD[0] * q + kD[1]) * q + kD[2]) * q + kD[3]) * q + 1.0);
  } else if (p <= 1.0 - kPLow) {
    const double q = p - 0.5, r = q * q;
    x = (((((kA[0] * r + kA[1]) * r + kA[2]) * r + kA[3]) * r + kA[4]) * r +
         kA[5]) *
        q /
        (((((kB[0] * r + kB[1]) * r + kB[2]) * r + kB[3]) * r + kB[4]) * r +
         1.0);
  } else {
    const double q = std::sqrt(-2.0 * std::log1p(-p));
    x = -(((((kC[0] * q + kC[1]) * q + kC[2]) * q + kC[3]) * q + kC[4]) * q +
          kC[5]) /
        ((((kD[0] * q + kD[1]) * q + kD[2]) * q + kD[3]) * q + 1.0);
  }
  const double e = NormCdf(x) - p;
  const double u =
      e * std::sqrt(2.0 * std::numbers::pi) * std::exp(0.5 * x * x);
  return x - u / (1.0 + 0.5 * x * u);
}

// -------------------------------------------------------------- Student-t --

[[nodiscard]] inline double TPdf(double x, double nu) {
  const double ln = std::lgamma(0.5 * (nu + 1.0)) - std::lgamma(0.5 * nu) -
                    0.5 * std::log(nu * std::numbers::pi) -
                    0.5 * (nu + 1.0) * std::log1p(x * x / nu);
  return std::exp(ln);
}

[[nodiscard]] inline double TCdf(double x, double nu) {
  const double tail = 0.5 * IncompleteBeta(0.5 * nu, 0.5, nu / (nu + x * x));
  return x >= 0.0 ? 1.0 - tail : tail;
}

/// t_nu^-1(p) by safeguarded Newton iterations started from the normal
/// quantile.
[[nodiscard]] inline double TPpf(double p, double nu) {
  if (!(p > 0.0 && p < 1.0)) throw std::domain_error("t_ppf: p outside (0,1)");
  if (p == 0.5) return 0.0;
  if (p < 0.5) return -TPpf(1.0 - p, nu);
  double lo = 0.0, hi = 1.0;
  while (TCdf(hi, nu) < p) hi *= 2.0;
  double x = std::clamp(NormPpf(p), lo, hi);
  for (int i = 0; i < 200; ++i) {
    const double f = TCdf(x, nu) - p;
    if (f > 0.0)
      hi = x;
    else
      lo = x;
    double nx = x - f / TPdf(x, nu);
    if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
    if (std::abs(nx - x) < 1e-14 * std::max(1.0, std::abs(x))) return nx;
    x = nx;
  }
  return x;
}

/// Scale factor that turns a standard t_nu draw into a unit-variance
/// innovation: Z = T * sqrt((nu-2)/nu), nu > 2   (Sec. 1.3).
[[nodiscard]] inline double TUnitVarianceScale(double nu) {
  if (!(nu > 2.0)) throw std::domain_error("unit-variance t needs nu > 2");
  return std::sqrt((nu - 2.0) / nu);
}

// ------------------------------------------------------------- Chi-square --

[[nodiscard]] inline double Chi2Cdf(double x, double k) {
  return IncompleteGammaP(0.5 * k, 0.5 * x);
}
[[nodiscard]] inline double Chi2Sf(double x, double k) {
  return IncompleteGammaQ(0.5 * k, 0.5 * x);
}

// --------------------------------------------------------------- Binomial --

[[nodiscard]] inline double BinomPmf(int k, int n, double p) {
  if (k < 0 || k > n) return 0.0;
  const double ln = std::lgamma(n + 1.0) - std::lgamma(k + 1.0) -
                    std::lgamma(n - k + 1.0) + (k ? k * std::log(p) : 0.0) +
                    (n - k ? (n - k) * std::log1p(-p) : 0.0);
  return std::exp(ln);
}

/// P[X <= k] for X ~ Bin(n, p).
[[nodiscard]] inline double BinomCdf(int k, int n, double p) {
  if (k < 0) return 0.0;
  if (k >= n) return 1.0;
  return IncompleteBeta(n - k, k + 1.0, 1.0 - p);
}

}  // namespace cpp4q::mrm::dist
