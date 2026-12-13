// m1_statistics_volatility/stats.h - Module 1: returns, distribution
// diagnostics, long-run variance and resampling.
#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <ranges>

#include "core/core.h"
#include "core/dist.h"

namespace cpp4q::mrm::stats {

// ------------------------------------------------------- Sec. 1.2 Returns --

/// R_t = S_t / S_{t-1} - 1
[[nodiscard]] inline Vector simple_returns(ConstSpan prices) {
  Vector r;
  r.reserve(prices.size() ? prices.size() - 1 : 0);
  for (auto [a, b] : adjacent_pairs(prices)) r.push_back(b / a - 1.0);
  return r;
}

/// r_t = log S_t - log S_{t-1}
[[nodiscard]] inline Vector log_returns(ConstSpan prices) {
  Vector r;
  r.reserve(prices.size() ? prices.size() - 1 : 0);
  for (auto [a, b] : adjacent_pairs(prices)) r.push_back(std::log(b / a));
  return r;
}

/// Absolute differences: the right transform for yields that approach or cross
/// zero (Sec. 1.2: "Use absolute yield changes").
[[nodiscard]] inline Vector differences(ConstSpan x) {
  Vector d;
  d.reserve(x.size() ? x.size() - 1 : 0);
  for (auto [a, b] : adjacent_pairs(x)) d.push_back(b - a);
  return d;
}

/// Buy-and-hold compounding over a horizon: prod(1 + R_j) - 1   (Sec. 2.7)
[[nodiscard]] inline double compound(ConstSpan simple) {
  return std::ranges::fold_left(
             simple, 1.0,
             [](double acc, double r) { return acc * (1.0 + r); }) -
         1.0;
}

/// Loss on a long FX cash position of N foreign units at spot S0 after a log
/// shock r:  L = -N S0 (e^r - 1)   (Sec. 1.2)
[[nodiscard]] inline double fx_cash_loss(double notional_foreign, double spot,
                                         double log_shock) {
  return -notional_foreign * spot * std::expm1(log_shock);
}

// ---------------------------------------------- Sec. 1.3 Moments, tests --

[[nodiscard]] inline double mean(ConstSpan x) {
  if (x.empty()) throw std::invalid_argument("mean of empty sample");
  return std::ranges::fold_left(x, 0.0, std::plus{}) /
         static_cast<double>(x.size());
}

/// Sample variance with ddof (1 = unbiased).
[[nodiscard]] inline double variance(ConstSpan x, int ddof = 1) {
  const double m = mean(x);
  const double ss = std::ranges::fold_left(
      x, 0.0, [m](double a, double v) { return a + square(v - m); });
  return ss / static_cast<double>(x.size() - static_cast<std::size_t>(ddof));
}

[[nodiscard]] inline double stdev(ConstSpan x, int ddof = 1) {
  return std::sqrt(variance(x, ddof));
}

/// Population (moment) skewness  m3 / m2^1.5
[[nodiscard]] inline double skewness(ConstSpan x) {
  const double m = mean(x);
  double m2 = 0, m3 = 0;
  for (double v : x) {
    const double d = v - m;
    m2 += d * d;
    m3 += d * d * d;
  }
  const double n = static_cast<double>(x.size());
  return (m3 / n) / std::pow(m2 / n, 1.5);
}

/// Population excess kurtosis  m4 / m2^2 - 3
[[nodiscard]] inline double excess_kurtosis(ConstSpan x) {
  const double m = mean(x);
  double m2 = 0, m4 = 0;
  for (double v : x) {
    const double d2 = square(v - m);
    m2 += d2;
    m4 += d2 * d2;
  }
  const double n = static_cast<double>(x.size());
  return (m4 / n) / square(m2 / n) - 3.0;
}

struct TestResult {
  double statistic;
  double p_value;
};

/// Jarque-Bera: n/6 (S^2 + K^2/4), asymptotically chi2(2)   (Sec. 1.3)
[[nodiscard]] inline TestResult jarque_bera(ConstSpan x) {
  const double n = static_cast<double>(x.size());
  const double s = skewness(x), k = excess_kurtosis(x);
  const double jb = n / 6.0 * (s * s + 0.25 * k * k);
  return {jb, dist::chi2_sf(jb, 2.0)};
}

/// Sample autocovariance gamma_k with 1/n normalisation.
[[nodiscard]] inline double autocovariance(ConstSpan x, std::size_t k) {
  const double m = mean(x);
  double s = 0.0;
  for (std::size_t t = k; t < x.size(); ++t) s += (x[t] - m) * (x[t - k] - m);
  return s / static_cast<double>(x.size());
}

[[nodiscard]] inline double autocorrelation(ConstSpan x, std::size_t k) {
  return autocovariance(x, k) / autocovariance(x, 0);
}

/// Ljung-Box Q = n(n+2) sum_{k<=m} rho_k^2/(n-k), chi2(m - fitted_params).
/// Apply to residuals for serial dependence, to squared residuals for leftover
/// volatility clustering   (Sec. 1.3)
[[nodiscard]] inline TestResult ljung_box(ConstSpan x, std::size_t lags,
                                          std::size_t fitted_params = 0) {
  const double n = static_cast<double>(x.size());
  double q = 0.0;
  for (std::size_t k = 1; k <= lags; ++k)
    q += square(autocorrelation(x, k)) / (n - static_cast<double>(k));
  q *= n * (n + 2.0);
  return {q, dist::chi2_sf(q, static_cast<double>(lags - fitted_params))};
}

// ------------------------------------- Sec. 1.8 Estimation uncertainty --

/// Bartlett (Newey-West) long-run variance
///   LRV = g0 + 2 sum_{k=1}^{m} (1 - k/(m+1)) g_k
[[nodiscard]] inline double long_run_variance(ConstSpan x,
                                              std::size_t max_lag) {
  double lrv = autocovariance(x, 0);
  for (std::size_t k = 1; k <= max_lag; ++k)
    lrv += 2.0 *
           (1.0 - static_cast<double>(k) / static_cast<double>(max_lag + 1)) *
           autocovariance(x, k);
  return lrv;
}

/// HAC standard error of the mean: sqrt(LRV / n)
[[nodiscard]] inline double hac_standard_error(ConstSpan x,
                                               std::size_t max_lag) {
  return std::sqrt(long_run_variance(x, max_lag) /
                   static_cast<double>(x.size()));
}

/// One circular moving-block resample built from explicit block start indices.
/// Deterministic so it can be cross-checked; see `block_bootstrap_mean_ci`.
[[nodiscard]] inline Vector circular_block_resample(
    ConstSpan x, std::size_t block, std::span<const std::size_t> starts) {
  Vector out;
  out.reserve(x.size());
  for (std::size_t s : starts)
    for (std::size_t j = 0; j < block && out.size() < x.size(); ++j)
      out.push_back(x[(s + j) % x.size()]);
  return out;
}

struct Interval {
  double lower;
  double upper;
};

/// Percentile interval for the mean under a circular moving-block bootstrap
/// (Sec. 1.8 and the ES-residual diagnostic of Sec. 5.3).
template <std::uniform_random_bit_generator G>
[[nodiscard]] Interval block_bootstrap_mean_ci(ConstSpan x, std::size_t block,
                                               std::size_t resamples,
                                               double level, G& rng) {
  const std::size_t n_blocks = (x.size() + block - 1) / block;
  std::uniform_int_distribution<std::size_t> pick(0, x.size() - 1);
  std::vector<std::size_t> starts(n_blocks);
  Vector means(resamples);
  for (auto& m : means) {
    std::ranges::generate(starts, [&] { return pick(rng); });
    m = mean(circular_block_resample(x, block, starts));
  }
  std::ranges::sort(means);
  auto q = [&](double p) {  // linear-interpolated percentile
    const double h = p * static_cast<double>(resamples - 1);
    const auto i = static_cast<std::size_t>(h);
    return i + 1 < resamples ? means[i] + (h - static_cast<double>(i)) *
                                              (means[i + 1] - means[i])
                             : means.back();
  };
  return {q(0.5 * (1.0 - level)), q(0.5 * (1.0 + level))};
}

}  // namespace cpp4q::mrm::stats
