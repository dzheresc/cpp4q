// m6_risk_control/capital.h - Module 6 risk controlling, capital and fund
// metrics.
//
//   Limit utilisation = measure / limit; watch in [80%,100%], breach > 100%
//   (Sec. 6.2) RAROC = risk-adjusted income / economic capital (Sec. 6.3, 6.11)
//   Sharpe = sqrt(252) Mean(excess)/sd;  max drawdown from wealth peaks
//   Tracking error = sd(active) sqrt(252);  IR = annual active / TE
//   FRTB bucket K = sqrt(WS' R WS) (Sec. 6.4, 6.9) Liquidity-horizon ES = sqrt(
//   ES_T^2 + sum_j (ES_j sqrt((LH_j - LH_{j-1})/T))^2 )  (Sec. 6.10) UCITS
//   absolute VaR / NAV; relative VaR / reference VaR (Sec. 6.6)
#pragma once

#include <algorithm>
#include <cmath>
#include <optional>

#include "core/core.h"
#include "core/linalg.h"
#include "m1_statistics_volatility/stats.h"

namespace cpp4q::mrm::capital {

enum class LimitStatus { kOk, kWatch, kBreach };

struct LimitCheck {
  double utilisation;
  LimitStatus status;
};

[[nodiscard]] inline LimitCheck CheckLimit(double measure, double limit,
                                           double watch_from = 0.80) {
  const double u = measure / limit;
  return {u, u > 1.0
                 ? LimitStatus::kBreach
                 : (u >= watch_from ? LimitStatus::kWatch : LimitStatus::kOk)};
}

[[nodiscard]] constexpr double Raroc(double income, double costs,
                                     double economic_capital) {
  return (income - costs) / economic_capital;
}

/// Internal economic capital as a quantile (or ES) minus expected loss.
[[nodiscard]] constexpr double EconomicCapital(double tail_measure,
                                               double expected_loss) {
  return tail_measure - expected_loss;
}

[[nodiscard]] inline double SharpeRatio(ConstSpan daily_excess_returns,
                                        double periods = kTradingDaysPerYear) {
  return std::sqrt(periods) * stats::Mean(daily_excess_returns) /
         stats::Stdev(daily_excess_returns);
}

/// Worst fractional drop from a running wealth peak (returned as a positive
/// number).
[[nodiscard]] inline double MaxDrawdown(ConstSpan simple_returns) {
  double wealth = 1.0, peak = 1.0, mdd = 0.0;
  for (double r : simple_returns) {
    wealth *= 1.0 + r;
    peak = std::max(peak, wealth);
    mdd = std::max(mdd, 1.0 - wealth / peak);
  }
  return mdd;
}

[[nodiscard]] inline double TrackingError(
    ConstSpan portfolio, ConstSpan benchmark,
    double periods = kTradingDaysPerYear) {
  Vector a(portfolio.size());
  for (std::size_t i = 0; i < a.size(); ++i) a[i] = portfolio[i] - benchmark[i];
  return stats::Stdev(a) * std::sqrt(periods);
}

[[nodiscard]] constexpr double InformationRatio(double annual_active_return,
                                                double annual_tracking_error) {
  return annual_active_return / annual_tracking_error;
}

/// Simplified FRTB delta bucket aggregation (illustrative; prescribed scenarios
/// and cross-bucket rules come from MAR21).
[[nodiscard]] inline double FrtbBucketCharge(ConstSpan weighted_sensitivities,
                                             const Matrix& correlation) {
  return std::sqrt(
      std::max(0.0, QuadraticForm(correlation, weighted_sensitivities)));
}

/// Liquidity-horizon-adjusted ES. es_by_subset[j] is base-horizon ES computed
/// shocking only factors with liquidity horizon >= horizons[j]; horizons
/// ascending with horizons[0] == base (10 days).
[[nodiscard]] inline double LiquidityAdjustedEs(ConstSpan es_by_subset,
                                                ConstSpan horizons) {
  const double base = horizons[0];
  double s = Square(es_by_subset[0]);
  for (std::size_t j = 1; j < es_by_subset.size(); ++j)
    s += Square(es_by_subset[j]) * (horizons[j] - horizons[j - 1]) / base;
  return std::sqrt(s);
}

/// UCITS absolute VaR as a fraction of NAV (conventional 20% limit at 99%/20d).
[[nodiscard]] constexpr double UcitsAbsoluteVar(double var, double nav) {
  return var / nav;
}
/// UCITS relative VaR multiple of the reference portfolio (conventional 2x
/// ceiling).
[[nodiscard]] constexpr double UcitsRelativeVar(double var,
                                                double reference_var) {
  return var / reference_var;
}
/// AIFMD-style leverage ratio exposure / NAV under a stipulated method.
[[nodiscard]] constexpr double LeverageRatio(double exposure, double nav) {
  return exposure / nav;
}

/// Day-by-day liquidity ladder (Sec. 5.9, 6.13): closing balance per day and
/// the first day with a gap. Later resources cannot cure an earlier due-date
/// failure.
struct LadderDay {
  double obligations;
  double resources;
};
struct LadderResult {
  Vector closing;
  std::optional<std::size_t> first_shortfall_day;
};

[[nodiscard]] inline LadderResult LiquidityLadder(
    double opening, std::span<const LadderDay> days) {
  LadderResult r;
  double bal = opening;
  for (std::size_t d = 0; d < days.size(); ++d) {
    bal += days[d].resources - days[d].obligations;
    r.closing.push_back(bal);
    if (bal < 0 && !r.first_shortfall_day) r.first_shortfall_day = d;
  }
  return r;
}

}  // namespace cpp4q::mrm::capital
