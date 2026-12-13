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

[[nodiscard]] inline std::vector<int> exceptions(ConstSpan losses,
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
[[nodiscard]] inline double bernoulli_ll(double x, double n, double p) {
  double l = 0.0;
  if (x > 0) l += x * std::log(p);
  if (n - x > 0) l += (n - x) * std::log1p(-p);
  return l;
}
}  // namespace detail

[[nodiscard]] inline LrTest kupiec(int n, int x, Confidence c) {
  const double nn = n, xx = x, p_hat = xx / nn;
  const double lr = 2.0 * (detail::bernoulli_ll(xx, nn, p_hat) -
                           detail::bernoulli_ll(xx, nn, c.tail()));
  return {lr, dist::chi2_sf(lr, 1.0), 1.0};
}

struct Transitions {
  int n00{}, n01{}, n10{}, n11{};
};

[[nodiscard]] inline Transitions transitions(std::span<const int> hits) {
  Transitions t;
  for (auto [a, b] : adjacent_pairs(hits)) {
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

[[nodiscard]] inline LrTest christoffersen_independence(
    std::span<const int> hits) {
  const Transitions t = transitions(hits);
  const double n0 = t.n00 + t.n01, n1 = t.n10 + t.n11;
  const double p01 = n0 > 0 ? t.n01 / n0 : 0.0, p11 = n1 > 0 ? t.n11 / n1 : 0.0;
  const double p = (t.n01 + t.n11) / (n0 + n1);
  const double l_markov = detail::bernoulli_ll(t.n01, n0, p01) +
                          detail::bernoulli_ll(t.n11, n1, p11);
  const double l_iid = detail::bernoulli_ll(t.n01 + t.n11, n0 + n1, p);
  const double lr = 2.0 * (l_markov - l_iid);
  return {lr, dist::chi2_sf(lr, 1.0), 1.0};
}

/// Conditional coverage on a common contiguous sample: LR_UC + LR_IND ~
/// chi2(2).
[[nodiscard]] inline LrTest conditional_coverage(std::span<const int> hits,
                                                 Confidence c) {
  int x = 0;
  for (int h : hits) x += h;
  const double lr = kupiec(static_cast<int>(hits.size()), x, c).statistic +
                    christoffersen_independence(hits).statistic;
  return {lr, dist::chi2_sf(lr, 2.0), 2.0};
}

/// P[X >= x] under Bin(n, alpha): exact small-sample companion to Kupiec.
[[nodiscard]] inline double binomial_upper_tail(int n, int x, Confidence c) {
  return 1.0 - dist::binom_cdf(x - 1, n, c.tail());
}

/// Probability that a calibrated model records zero exceptions: c^n.
[[nodiscard]] inline double prob_no_exceptions(int n, Confidence c) {
  return std::pow(c.level(), n);
}

// --------------------------------------------------- Scoring (5.3, 5.8) --

[[nodiscard]] inline double pinball(double loss, double var, Confidence c) {
  return (c.level() - (loss < var ? 1.0 : 0.0)) * (loss - var);
}

[[nodiscard]] inline double es_residual(double loss, double var, double es,
                                        Confidence c) {
  return var - es + std::max(loss - var, 0.0) / c.tail();
}

/// FZ0 score for positive losses with 0 < VaR <= ES (lower is better):
///   S = 1[L > q](L - q)/(alpha e) + q/e + log(e) - 1
[[nodiscard]] inline double fz0(double loss, double var, double es,
                                Confidence c) {
  return (loss > var ? (loss - var) / (c.tail() * es) : 0.0) + var / es +
         std::log(es) - 1.0;
}

enum class TrafficLight { green, amber, red };

/// Basel MAR32 bank-wide zones for 250 observations of 99% VaR.
[[nodiscard]] constexpr TrafficLight basel_zone(int exceptions_250) {
  if (exceptions_250 <= 4) return TrafficLight::green;
  if (exceptions_250 <= 9) return TrafficLight::amber;
  return TrafficLight::red;
}

}  // namespace cpp4q::mrm::backtest
