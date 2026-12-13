// m5_backtesting_stress/backtest.h - Module 5 backtesting and comparative
// scoring.
//
//   I_t = 1[L_t > VaR_t]
//   Kupiec   LR_UC  = 2[l(p_hat) - l(alpha)],  l(p) = x log p + (n-x) log(1-p)
//   ~ chi2(1)   (Sec. 5.2) Christoffersen LR_IND = 2[l_Markov(p01,p11) -
//   l_iid(p)] ~ chi2(1);  LR_CC = UC + IND ~ chi2(2) ES residual g_t = q_t -
//   e_t + (L_t - q_t)^+ / (1-c)          (Sec. 5.3, 5.8) Pinball  (c - 1[L <
//   q]) (L - q) FZ0 joint VaR-ES score (Fissler-Ziegel family, Patton et al.),
//   loss-sign version Basel traffic light (250 obs, 99%): 0-4 green, 5-9 amber,
//   >= 10 red   (Sec. 6.4)
#pragma once

#include <cmath>
#include <ranges>

#include "core/core.h"
#include "core/dist.h"

namespace cpp4q::mrm::backtest {

[[nodiscard]] inline std::vector<int> Exceptions(ConstSpan losses,
                                                 ConstSpan var) {
  std::vector<int> hits(losses.size());
  for (std::size_t t = 0; t < losses.size(); ++t)
    hits[t] = losses[t] > var[t] ? 1 : 0;
  return hits;
}

struct LrTest {
  double statistic;
  double p_value;
  double dof;
};

namespace detail {
/// x log p + (n-x) log(1-p) with the continuous 0 log 0 = 0 limit.
[[nodiscard]] inline double BernoulliLl(double x, double n, double p) {
  double l = 0.0;
  if (x > 0) l += x * std::log(p);
  if (n - x > 0) l += (n - x) * std::log1p(-p);
  return l;
}
}  // namespace detail

[[nodiscard]] inline LrTest Kupiec(int n, int x, Confidence c) {
  const double nn = n, xx = x, p_hat = xx / nn;
  const double lr = 2.0 * (detail::BernoulliLl(xx, nn, p_hat) -
                           detail::BernoulliLl(xx, nn, c.tail()));
  return {lr, dist::Chi2Sf(lr, 1.0), 1.0};
}

struct Transitions {
  int n00{}, n01{}, n10{}, n11{};
};

[[nodiscard]] inline Transitions CountTransitions(std::span<const int> hits) {
  Transitions t;
  for (auto [a, b] : AdjacentPairs(hits)) {
    if (a == 0 && b == 0)
      ++t.n00;
    else if (a == 0)
      ++t.n01;
    else if (b == 0)
      ++t.n10;
    else
      ++t.n11;
  }
  return t;
}

[[nodiscard]] inline LrTest ChristoffersenIndependence(
    std::span<const int> hits) {
  const Transitions t = CountTransitions(hits);
  const double n0 = t.n00 + t.n01, n1 = t.n10 + t.n11;
  const double p01 = n0 > 0 ? t.n01 / n0 : 0.0, p11 = n1 > 0 ? t.n11 / n1 : 0.0;
  const double p = (t.n01 + t.n11) / (n0 + n1);
  const double l_markov =
      detail::BernoulliLl(t.n01, n0, p01) + detail::BernoulliLl(t.n11, n1, p11);
  const double l_iid = detail::BernoulliLl(t.n01 + t.n11, n0 + n1, p);
  const double lr = 2.0 * (l_markov - l_iid);
  return {lr, dist::Chi2Sf(lr, 1.0), 1.0};
}

/// Conditional coverage on a common contiguous sample: LR_UC + LR_IND ~
/// chi2(2).
[[nodiscard]] inline LrTest ConditionalCoverage(std::span<const int> hits,
                                                Confidence c) {
  int x = 0;
  for (int h : hits) x += h;
  const double lr = Kupiec(static_cast<int>(hits.size()), x, c).statistic +
                    ChristoffersenIndependence(hits).statistic;
  return {lr, dist::Chi2Sf(lr, 2.0), 2.0};
}

/// P[X >= x] under Bin(n, alpha): exact small-sample companion to Kupiec.
[[nodiscard]] inline double BinomialUpperTail(int n, int x, Confidence c) {
  return 1.0 - dist::BinomCdf(x - 1, n, c.tail());
}

/// Probability that a calibrated model records zero exceptions: c^n.
[[nodiscard]] inline double ProbNoExceptions(int n, Confidence c) {
  return std::pow(c.level(), n);
}

// --------------------------------------------------- Scoring (5.3, 5.8) --

[[nodiscard]] inline double Pinball(double loss, double var, Confidence c) {
  return (c.level() - (loss < var ? 1.0 : 0.0)) * (loss - var);
}

[[nodiscard]] inline double EsResidual(double loss, double var, double es,
                                       Confidence c) {
  return var - es + std::max(loss - var, 0.0) / c.tail();
}

/// FZ0 score for positive losses with 0 < VaR <= ES (lower is better):
///   S = 1[L > q](L - q)/(alpha e) + q/e + log(e) - 1
[[nodiscard]] inline double Fz0(double loss, double var, double es,
                                Confidence c) {
  return (loss > var ? (loss - var) / (c.tail() * es) : 0.0) + var / es +
         std::log(es) - 1.0;
}

enum class TrafficLight { kGreen, kAmber, kRed };

/// Basel MAR32 bank-wide zones for 250 observations of 99% VaR.
[[nodiscard]] constexpr TrafficLight BaselZone(int exceptions_250) {
  if (exceptions_250 <= 4) return TrafficLight::kGreen;
  if (exceptions_250 <= 9) return TrafficLight::kAmber;
  return TrafficLight::kRed;
}

}  // namespace cpp4q::mrm::backtest
