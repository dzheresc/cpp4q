// m2_var_es_evt/evt.h - Module 2 extreme value theory, peaks over threshold
// (Sec. 2.4, 2.9).
//
//   Excess Y = L - u | L > u ~ GPD(xi, beta):  S(y) = (1 + xi y / beta)^(-1/xi)
//   q_c  = u + beta/xi [ (p_u / alpha)^xi - 1 ]      (xi -> 0: u + beta
//   log(p_u/alpha)) ES_c = q_c + (beta + xi (q_c - u)) / (1 - xi),   xi < 1
//   Threshold stability: beta_v = beta_u + xi (v - u)
#pragma once

#include <algorithm>
#include <cmath>

#include "core/core.h"
#include "core/optimize.h"
#include "m1_statistics_volatility/stats.h"

namespace cpp4q::mrm::evt {

struct Gpd {
  double xi;    // shape
  double beta;  // scale > 0

  [[nodiscard]] double Survival(double y) const {
    if (y < 0) return 1.0;
    if (std::abs(xi) < 1e-12) return std::exp(-y / beta);
    const double base = 1.0 + xi * y / beta;
    return base <= 0.0 ? 0.0 : std::pow(base, -1.0 / xi);
  }
  [[nodiscard]] double LogPdf(double y) const {
    if (y < 0 || beta <= 0) return -std::numeric_limits<double>::infinity();
    if (std::abs(xi) < 1e-12) return -std::log(beta) - y / beta;
    const double base = 1.0 + xi * y / beta;
    if (base <= 0.0) return -std::numeric_limits<double>::infinity();
    return -std::log(beta) - (1.0 / xi + 1.0) * std::log(base);
  }
  [[nodiscard]] double LogLikelihood(ConstSpan excesses) const {
    double s = 0;
    for (double y : excesses) s += LogPdf(y);
    return s;
  }
  /// Scale implied at a higher threshold v > u.
  [[nodiscard]] double ScaleAt(double u, double v) const {
    return beta + xi * (v - u);
  }
};

struct PotModel {
  double threshold;    // u
  double exceed_frac;  // p_u
  std::size_t n_exceed;
  Gpd gpd;

  /// P[L > l] = p_u * S(l - u) for l >= u
  [[nodiscard]] double TailProbability(double l) const {
    return exceed_frac * gpd.Survival(l - threshold);
  }

  [[nodiscard]] Result<TailRisk> Estimate(Confidence c) const {
    const double alpha = c.tail();
    if (alpha >= exceed_frac)
      return Fail(
          "POT: confidence not beyond the threshold (need alpha < p_u)");
    const double ratio = exceed_frac / alpha;
    const double q =
        std::abs(gpd.xi) < 1e-12
            ? threshold + gpd.beta * std::log(ratio)
            : threshold + gpd.beta / gpd.xi * (std::pow(ratio, gpd.xi) - 1.0);
    if (gpd.xi >= 1.0)
      return Fail(
          "POT: xi >= 1, ES is infinite - a material modelling finding");
    return TailRisk{q,
                    q + (gpd.beta + gpd.xi * (q - threshold)) / (1.0 - gpd.xi)};
  }
};

/// Maximum likelihood GPD fit to excesses (all > 0).
[[nodiscard]] inline Result<Gpd> FitGpd(ConstSpan excesses) {
  if (excesses.size() < 5) return Fail("fit_gpd: need at least 5 excesses");
  // Method-of-moments starting point.
  const double m = stats::Mean(excesses), v = stats::Variance(excesses);
  const double xi0 = std::clamp(0.5 * (1.0 - m * m / v), -0.4, 0.8);
  const double b0 = std::max(0.5 * m * (m * m / v + 1.0), 1e-12);
  auto nll = [&](ConstSpan th) {
    const Gpd g{th[0], std::exp(th[1])};
    if (g.xi < -0.95 || g.xi > 2.0)
      return std::numeric_limits<double>::infinity();
    return -g.LogLikelihood(excesses);
  };
  opt::NelderMeadOptions o;
  o.initial_step = 0.2;
  o.restarts = 4;
  const auto r = opt::NelderMead(nll, {xi0, std::log(b0)}, o);
  if (!std::isfinite(r.value)) return Fail("fit_gpd: likelihood not finite");
  return Gpd{r.x[0], std::exp(r.x[1])};
}

/// Peaks over threshold on a loss sample at a given threshold.
[[nodiscard]] inline Result<PotModel> FitPot(ConstSpan losses,
                                             double threshold) {
  Vector ex;
  for (double l : losses)
    if (l > threshold) ex.push_back(l - threshold);
  auto g = FitGpd(ex);
  if (!g) return std::unexpected(g.error());
  return PotModel{
      threshold,
      static_cast<double>(ex.size()) / static_cast<double>(losses.size()),
      ex.size(), *g};
}

/// Mean-excess function e(u) = E[L - u | L > u] for a threshold-selection plot.
[[nodiscard]] inline double MeanExcess(ConstSpan losses, double u) {
  double s = 0;
  std::size_t n = 0;
  for (double l : losses)
    if (l > u) {
      s += l - u;
      ++n;
    }
  return n ? s / static_cast<double>(n)
           : std::numeric_limits<double>::quiet_NaN();
}

}  // namespace cpp4q::mrm::evt
