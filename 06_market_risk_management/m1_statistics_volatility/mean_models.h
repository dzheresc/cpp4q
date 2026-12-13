// m1_statistics_volatility/mean_models.h - Module 1 conditional-mean models
// (Sec. 1.4, 1.9).
//   phi(B) (1-B)^d y_t = a + theta(B) eps_t
// Estimated by conditional sum of squares (CSS) and scored walk-forward against
// the random-walk benchmark ARIMA(0,1,0).
#pragma once

#include <cmath>
#include <numeric>

#include "core/core.h"
#include "core/optimize.h"
#include "m1_statistics_volatility/stats.h"

namespace cpp4q::mrm::mean {

/// AR(1) around a mean: E[x_{t+k} | x_t] = mu + phi^k (x_t - mu)   (Sec. 1.9)
struct Ar1 {
  double mu;
  double phi;
  [[nodiscard]] double forecast(double last, int steps = 1) const {
    return mu + std::pow(phi, steps) * (last - mu);
  }
};

struct ArimaOrder {
  int p{0}, d{0}, q{0};
};

struct Arima {
  ArimaOrder order;
  double constant{0.0};
  Vector ar;  // phi_1..phi_p
  Vector ma;  // theta_1..theta_q

  /// Innovations of the differenced series under CSS (pre-sample eps = 0,
  /// recursion starts at t = p).
  [[nodiscard]] Vector innovations(ConstSpan w) const {
    const auto p = static_cast<std::size_t>(order.p),
               q = static_cast<std::size_t>(order.q);
    Vector eps(w.size(), 0.0);
    for (std::size_t t = p; t < w.size(); ++t) {
      double e = w[t] - constant;
      for (std::size_t i = 0; i < p; ++i) e -= ar[i] * w[t - 1 - i];
      for (std::size_t j = 0; j < q && j < t; ++j) e -= ma[j] * eps[t - 1 - j];
      eps[t] = e;
    }
    return eps;
  }

  /// Conditional sum of squares on the differenced series.
  [[nodiscard]] double css(ConstSpan w) const {
    const Vector eps = innovations(w);
    return std::transform_reduce(eps.begin() + order.p, eps.end(), 0.0,
                                 std::plus{}, [](double e) { return e * e; });
  }
};

/// Apply (1-B)^d.
[[nodiscard]] inline Vector difference(ConstSpan y, int d) {
  Vector w(y.begin(), y.end());
  for (int k = 0; k < d; ++k) w = stats::differences(w);
  return w;
}

/// CSS estimate of ARIMA(p,d,q). `with_constant=false` reproduces a driftless
/// random walk for (0,1,0).
[[nodiscard]] inline Arima fit_arima_css(ConstSpan y, ArimaOrder order,
                                         bool with_constant = true) {
  const Vector w = difference(y, order.d);
  const auto np =
      static_cast<std::size_t>(order.p + order.q) + (with_constant ? 1 : 0);
  auto unpack = [&](ConstSpan th) {
    Arima m{order, with_constant ? th[0] : 0.0, {}, {}};
    const std::size_t off = with_constant ? 1 : 0;
    const auto ar = th.subspan(off, static_cast<std::size_t>(order.p));
    const auto ma = th.subspan(off + ar.size());
    m.ar.assign(ar.begin(), ar.end());
    m.ma.assign(ma.begin(), ma.end());
    return m;
  };
  if (np == 0) return unpack({});
  // Scale-free objective: CSS relative to the variance of w keeps the simplex
  // tolerances meaningful for log-price data (variances ~1e-5).
  const double scale =
      std::max(stats::variance(w, 0) * static_cast<double>(w.size()), 1e-300);
  Vector x0(np, 0.0);
  if (with_constant) x0[0] = stats::mean(w);
  auto obj = [&](ConstSpan th) {
    const Arima m = unpack(th);
    for (double a : m.ma)
      if (std::abs(a) >= 1.0) return 1e10;  // invertibility guard
    for (double a : m.ar)
      if (std::abs(a) >= 1.0) return 1e10;  // crude stationarity guard
    return m.css(w) / scale;
  };
  opt::NelderMeadOptions o;
  o.initial_step = 0.05;
  o.f_tolerance = 1e-14;
  return unpack(opt::nelder_mead(obj, x0, o).x);
}

/// Walk-forward one-step forecasts of the *level* y for t in [start, n) with
/// parameters held fixed (the Lab 1 holdout design, Sec. 1.9). Each forecast
/// uses only y_0..y_{t-1}. Supports d in {0,1}.
[[nodiscard]] inline Vector one_step_level_forecasts(const Arima& m,
                                                     ConstSpan y,
                                                     std::size_t start) {
  if (m.order.d > 1)
    throw std::invalid_argument("one_step_level_forecasts supports d <= 1");
  const Vector w = difference(y, m.order.d);
  const Vector eps = m.innovations(w);  // eps_t depends only on w_0..w_t
  const std::size_t off = static_cast<std::size_t>(m.order.d);
  Vector out;
  out.reserve(y.size() - start);
  for (std::size_t t = start; t < y.size(); ++t) {
    const std::size_t tw = t - off;  // index of the w being predicted
    double wh = m.constant;
    for (std::size_t i = 0; i < m.ar.size(); ++i)
      wh += tw >= i + 1 ? m.ar[i] * w[tw - 1 - i] : 0.0;
    for (std::size_t j = 0; j < m.ma.size(); ++j)
      wh += tw >= j + 1 ? m.ma[j] * eps[tw - 1 - j] : 0.0;
    out.push_back(off ? y[t - 1] + wh : wh);
  }
  return out;
}

// ---------------------------------------------------- forecast scoring ----

[[nodiscard]] inline double rmse(ConstSpan actual, ConstSpan forecast) {
  double s = 0;
  for (auto [a, f] : std::views::zip(actual, forecast)) s += square(a - f);
  return std::sqrt(s / static_cast<double>(actual.size()));
}

[[nodiscard]] inline double mae(ConstSpan actual, ConstSpan forecast) {
  double s = 0;
  for (auto [a, f] : std::views::zip(actual, forecast)) s += std::abs(a - f);
  return s / static_cast<double>(actual.size());
}

}  // namespace cpp4q::mrm::mean
