// m1_statistics_volatility/volatility.h - Module 1 volatility models
// (Sec. 1.5, 1.10).
//
//   Rolling    : equal weights over the last w innovations
//   EWMA       : h_{t+1} = lambda h_t + (1-lambda) eps_t^2
//   ARCH(p)    : h_{t+1} = omega + sum_j a_j eps_{t+1-j}^2
//   GARCH(1,1) : h_{t+1} = omega + a eps_t^2 + b h_t
//   GJR-GARCH  : ... + gamma eps_t^2 1[eps_t < 0]
//   EGARCH     : log h_{t+1} = omega + b log h_t + a(|z_t| - E|z_t|) + gamma
//   z_t
//
// Alignment convention (Sec. 5.1): element t of every *forecast path* is the
// variance for date t built from information up to t-1 only.
#pragma once

#include <cmath>
#include <numbers>
#include <optional>
#include <span>

#include "core/core.h"
#include "core/optimize.h"
#include "m1_statistics_volatility/stats.h"

namespace cpp4q::mrm::vol {

// ------------------------------------------------------------ Rolling -----

/// forecast[t] = sample variance (ddof 1) of eps[t-w .. t-1]; NaN during
/// warm-up.
[[nodiscard]] inline Vector RollingVariance(ConstSpan eps, std::size_t window) {
  Vector out(eps.size(), std::numeric_limits<double>::quiet_NaN());
  for (std::size_t t = window; t < eps.size(); ++t)
    out[t] = stats::Variance(eps.subspan(t - window, window));
  return out;
}

// --------------------------------------------- One-step recursions -------

/// Any one-step variance recursion h_{t+1} = f(h_t, eps_t).
template <class M>
concept OneStepModel = requires(const M m, double h, double e) {
  { m.Next(h, e) } -> std::convertible_to<double>;
};

/// Forecast path of a one-step model: element t is built from eps_0..eps_{t-1}.
template <OneStepModel M>
[[nodiscard]] Vector VariancePath(const M& model, ConstSpan eps, double h0) {
  Vector h(eps.size());
  double cur = h0;
  for (std::size_t t = 0; t < eps.size(); ++t) {
    h[t] = cur;
    cur = model.Next(cur, eps[t]);
  }
  return h;
}

/// Variance forecast for the date after the last observation.
template <OneStepModel M>
[[nodiscard]] double ForecastAfter(const M& model, ConstSpan eps, double h0) {
  double cur = h0;
  for (double e : eps) cur = model.Next(cur, e);
  return cur;
}

struct Ewma {
  double lambda{0.94};
  [[nodiscard]] double Next(double h, double eps) const {
    return lambda * h + (1.0 - lambda) * eps * eps;
  }
  /// Observations for a shock's weight to halve: log 0.5 / log lambda.
  [[nodiscard]] double HalfLife() const {
    return std::log(0.5) / std::log(lambda);
  }
};

struct Garch11 {
  double omega{}, a{}, b{};
  static constexpr std::size_t kNumParams = 3;

  [[nodiscard]] double Next(double h, double eps) const {
    return omega + a * eps * eps + b * h;
  }
  [[nodiscard]] double Persistence() const { return a + b; }
  /// hbar = omega / (1 - a - b)
  [[nodiscard]] double Unconditional() const {
    return omega / (1.0 - Persistence());
  }
  /// E[h_{t+k}] = hbar + (a+b)^{k-1} (h_{t+1} - hbar), k >= 1
  [[nodiscard]] double ExpectedVariance(double h_next, int k) const {
    return Unconditional() +
           std::pow(Persistence(), k - 1) * (h_next - Unconditional());
  }
  /// Conditional variance of a k-day innovation sum = sum of k expected daily
  /// variances (martingale-difference assumption, Sec. 1.10).
  [[nodiscard]] double HorizonVariance(double h_next, int k) const {
    double s = 0.0;
    for (int j = 1; j <= k; ++j) s += ExpectedVariance(h_next, j);
    return s;
  }
  /// EWMA is the boundary case omega = 0, a = 1 - lambda, b = lambda.
  [[nodiscard]] static Garch11 FromEwma(Ewma e) {
    return {0.0, 1.0 - e.lambda, e.lambda};
  }

  [[nodiscard]] Vector Params() const { return {omega, a, b}; }
  [[nodiscard]] static Garch11 From(ConstSpan p) { return {p[0], p[1], p[2]}; }
  [[nodiscard]] bool Admissible() const {
    return omega > 0 && a >= 0 && b >= 0 && a + b < 1;
  }
  [[nodiscard]] Garch11 Rescaled(double s2) const {
    return {omega * s2, a, b};
  }  // returns scaled by s
  [[nodiscard]] static Vector Start(double var) {
    return {0.05 * var, 0.05, 0.90};
  }
};

struct GjrGarch {
  double omega{}, a{}, gamma{}, b{};
  static constexpr std::size_t kNumParams = 4;

  [[nodiscard]] double Next(double h, double eps) const {
    return omega + (a + (eps < 0.0 ? gamma : 0.0)) * eps * eps + b * h;
  }
  /// a + b + gamma/2 under symmetric standardized innovations.
  [[nodiscard]] double Persistence() const { return a + b + 0.5 * gamma; }
  [[nodiscard]] double Unconditional() const {
    return omega / (1.0 - Persistence());
  }

  [[nodiscard]] Vector Params() const { return {omega, a, gamma, b}; }
  [[nodiscard]] static GjrGarch From(ConstSpan p) {
    return {p[0], p[1], p[2], p[3]};
  }
  [[nodiscard]] bool Admissible() const {
    return omega > 0 && a >= 0 && a + gamma >= 0 && b >= 0 && Persistence() < 1;
  }
  [[nodiscard]] GjrGarch Rescaled(double s2) const {
    return {omega * s2, a, gamma, b};
  }
  [[nodiscard]] static Vector Start(double var) {
    return {0.05 * var, 0.03, 0.04, 0.90};
  }
};

struct Egarch {
  double omega{}, a{}, gamma{}, b{};
  static constexpr std::size_t kNumParams = 4;
  static constexpr double kMeanAbsZ = std::numbers::sqrt2 /
                                      std::numbers::inv_sqrtpi /
                                      std::numbers::pi;  // sqrt(2/pi)

  [[nodiscard]] double Next(double h, double eps) const {
    const double z = eps / std::sqrt(h);
    return std::exp(omega + b * std::log(h) + a * (std::abs(z) - kMeanAbsZ) +
                    gamma * z);
  }
  [[nodiscard]] double Unconditional() const {
    return std::exp(omega / (1.0 - b));
  }  // log-variance fixed point

  [[nodiscard]] Vector Params() const { return {omega, a, gamma, b}; }
  [[nodiscard]] static Egarch From(ConstSpan p) {
    return {p[0], p[1], p[2], p[3]};
  }
  [[nodiscard]] bool Admissible() const { return std::abs(b) < 1; }
  /// returns scaled by s: log h' = log h + log s2  =>  omega' = omega + (1-b)
  /// log s2
  [[nodiscard]] Egarch Rescaled(double s2) const {
    return {omega + (1.0 - b) * std::log(s2), a, gamma, b};
  }
  [[nodiscard]] static Vector Start(double var) {
    return {0.05 * std::log(var), 0.10, 0.0, 0.95};
  }
};

/// What a likelihood-fitted conditional variance model must provide.
template <class M>
concept FittableVarianceModel =
    requires(const M m, ConstSpan p, double h, double e, double s) {
      requires OneStepModel<M>;
      { m.Params() } -> std::same_as<Vector>;
      { M::From(p) } -> std::same_as<M>;
      { m.Admissible() } -> std::same_as<bool>;
      { m.Rescaled(s) } -> std::same_as<M>;
      { M::Start(s) } -> std::same_as<Vector>;
      { M::kNumParams } -> std::convertible_to<std::size_t>;
    };

/// ARCH(p) forecast path: forecast[t] uses eps[t-1..t-p]; NaN during warm-up.
[[nodiscard]] inline Vector ArchVariance(ConstSpan eps, double omega,
                                         ConstSpan a) {
  Vector h(eps.size(), std::numeric_limits<double>::quiet_NaN());
  for (std::size_t t = a.size(); t < eps.size(); ++t) {
    double v = omega;
    for (std::size_t j = 0; j < a.size(); ++j)
      v += a[j] * Square(eps[t - 1 - j]);
    h[t] = v;
  }
  return h;
}

// ----------------------------------------------------------- Likelihood ---

enum class Innovations { kNormal, kStudentT };

/// Gaussian or standardized-t log-likelihood of eps given a variance path.
[[nodiscard]] inline double LogLikelihood(
    ConstSpan eps, ConstSpan h, Innovations dist = Innovations::kNormal,
    double nu = 0.0) {
  double ll = 0.0;
  if (dist == Innovations::kNormal) {
    for (auto [e, v] : std::views::zip(eps, h))
      ll += -0.5 * (std::log(2.0 * std::numbers::pi) + std::log(v) + e * e / v);
  } else {
    const double c = std::lgamma(0.5 * (nu + 1)) - std::lgamma(0.5 * nu) -
                     0.5 * std::log(std::numbers::pi * (nu - 2));
    for (auto [e, v] : std::views::zip(eps, h))
      ll += c - 0.5 * std::log(v) -
            0.5 * (nu + 1) * std::log1p(e * e / (v * (nu - 2)));
  }
  return ll;
}

template <class M>
struct FitResult {
  M model;                   // parameters in the units of the input (decimals)
  std::optional<double> nu;  // degrees of freedom if t innovations
  double log_likelihood;
  double h0;  // initial variance used by the recursion
  bool converged;
};

struct FitOptions {
  Innovations innovations = Innovations::kNormal;
  /// Fit on returns multiplied by this factor (100 = percent, as the book's
  /// package does) and convert back afterwards (Sec. 1.5 "data scale").
  double scale = 100.0;
};

/// Quasi-maximum likelihood fit of any FittableVarianceModel. The recursion is
/// initialised with the sample second moment of eps (same in the Python
/// reference).
template <FittableVarianceModel M>
[[nodiscard]] FitResult<M> Fit(ConstSpan eps_decimal, FitOptions o = {}) {
  Vector eps(eps_decimal.begin(), eps_decimal.end());
  for (double& e : eps) e *= o.scale;
  const double h0 =
      std::ranges::fold_left(eps, 0.0,
                             [](double s, double e) { return s + e * e; }) /
      static_cast<double>(eps.size());
  const bool t = o.innovations == Innovations::kStudentT;

  auto objective = [&](ConstSpan th) {
    const M m = M::From(th.first(M::kNumParams));
    const double nu = t ? th[M::kNumParams] : 0.0;
    if (!m.Admissible() || (t && !(nu > 2.05 && nu < 500)))
      return std::numeric_limits<double>::infinity();
    const Vector h = VariancePath(m, eps, h0);
    for (double v : h)
      if (!(v > 0) || !std::isfinite(v))
        return std::numeric_limits<double>::infinity();
    return -LogLikelihood(eps, h, o.innovations, nu);
  };
  Vector x0 = M::Start(h0);
  if (t) x0.push_back(8.0);
  opt::NelderMeadOptions no;
  no.restarts = 3;
  const auto r = opt::NelderMead(objective, x0, no);

  const double s2 = 1.0 / (o.scale * o.scale);
  const M model = M::From(ConstSpan{r.x}.first(M::kNumParams)).Rescaled(s2);
  const std::optional<double> nu =
      t ? std::optional{r.x[M::kNumParams]} : std::nullopt;
  const double h0_dec = h0 * s2;
  const double ll =
      LogLikelihood(eps_decimal, VariancePath(model, eps_decimal, h0_dec),
                    o.innovations, nu.value_or(0.0));
  return {model, nu, ll, h0_dec, r.converged};
}

// ---------------------------------------------------------- Scoring -------

/// QLIKE loss up to a constant: log h + v/h   (Sec. 1.5)
[[nodiscard]] inline double QLike(double predicted_variance,
                                  double realized_proxy) {
  return std::log(predicted_variance) + realized_proxy / predicted_variance;
}

/// Annualise a daily volatility under the stated sqrt(252) scaling
/// approximation.
[[nodiscard]] inline double AnnualizeVol(double daily_vol,
                                         double periods = kTradingDaysPerYear) {
  return daily_vol * std::sqrt(periods);
}

}  // namespace cpp4q::mrm::vol
