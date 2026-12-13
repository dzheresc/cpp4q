// m2_var_es_evt/risk_measures.h - Module 2: VaR and ES estimators.
//
//   VaR_c(L) = inf{ l : F_L(l) >= c }                              (Sec. 2.1)
//   ES_c(L)  = 1/(1-c) * integral_c^1 VaR_u(L) du                  (Sec. 2.1)
//   Normal   : VaR = mu + sigma z_c,  ES = mu + sigma phi(z_c)/(1-c) (Sec. 2.2)
//   Student-t: VaR = mu + s z,  ES = mu + s (nu + z^2) f(z) / ((nu-1)(1-c))
//   Delta-normal: mu_L = -w'mu_x, sigma_L = sqrt(w' Sigma w)
//   FHS      : r^(j) = m_{t+1} + sqrt(h_{t+1}) z_j                  (Sec. 2.3)
//   Weighted HS: w_i ~ lambda^(n-i), ESS = 1/sum w_i^2              (Sec. 2.7)
#pragma once

#include <algorithm>
#include <numeric>
#include <random>
#include <ranges>

#include "core/core.h"
#include "core/dist.h"
#include "core/linalg.h"

namespace cpp4q::mrm::risk {

// --------------------------------------------- Empirical (Sec. 2.1, 2.7) --

/// Tail-mass estimator on a discrete loss distribution with probabilities.
/// VaR is the lower inverse CDF; ES averages exactly (1-c) of probability mass,
/// taking only the needed fraction of the boundary atom. Ties are handled.
[[nodiscard]] inline TailRisk empirical_tail(ConstSpan losses, ConstSpan probs,
                                             Confidence c) {
  if (losses.size() != probs.size() || losses.empty())
    throw std::invalid_argument("empirical_tail: size mismatch");
  std::vector<std::size_t> idx(losses.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::ranges::sort(idx, {}, [&](std::size_t i) { return losses[i]; });
  const double total = std::ranges::fold_left(probs, 0.0, std::plus{});
  constexpr double tol =
      1e-12;  // so that "exactly 2/3" behaves as the book's Sec. 4.7 example

  double cum = 0.0, var = losses[idx.back()];
  for (std::size_t i : idx) {
    cum += probs[i] / total;
    if (cum >= c.level() - tol) {
      var = losses[i];
      break;
    }
  }
  double above_mass = 0.0, above_sum = 0.0;
  for (std::size_t i : idx)
    if (losses[i] > var) {
      above_mass += probs[i] / total;
      above_sum += probs[i] / total * losses[i];
    }
  const double boundary = std::max(0.0, c.tail() - above_mass);
  return {var, (above_sum + boundary * var) / c.tail()};
}

/// Equal-probability historical / Monte Carlo sample.
[[nodiscard]] inline TailRisk empirical_tail(ConstSpan losses, Confidence c) {
  const Vector p(losses.size(), 1.0);
  return empirical_tail(losses, p, c);
}

/// The "introductory helper" convention: linearly interpolated quantile and the
/// mean of the sample at or above it. Kept for comparison; report which one you
/// use.
[[nodiscard]] inline TailRisk interpolated_tail(ConstSpan losses,
                                                Confidence c) {
  Vector s(losses.begin(), losses.end());
  std::ranges::sort(s);
  const double h = c.level() * static_cast<double>(s.size() - 1);
  const auto i = static_cast<std::size_t>(h);
  const double q = i + 1 < s.size()
                       ? s[i] + (h - static_cast<double>(i)) * (s[i + 1] - s[i])
                       : s.back();
  double sum = 0.0;
  std::size_t n = 0;
  for (double l : s)
    if (l >= q) {
      sum += l;
      ++n;
    }
  return {q, sum / static_cast<double>(n)};
}

/// Exponential scenario weights, oldest first: w_i proportional to
/// lambda^(n-1-i).
[[nodiscard]] inline Vector exponential_weights(std::size_t n, double lambda) {
  Vector w(n);
  for (std::size_t i = 0; i < n; ++i)
    w[i] = std::pow(lambda, static_cast<double>(n - 1 - i));
  const double s = std::ranges::fold_left(w, 0.0, std::plus{});
  for (double& v : w) v /= s;
  return w;
}

/// Effective sample size 1 / sum w_i^2 for normalised weights.
[[nodiscard]] inline double effective_sample_size(ConstSpan w) {
  const double s = std::ranges::fold_left(w, 0.0, std::plus{});
  return 1.0 / std::ranges::fold_left(w, 0.0, [s](double a, double v) {
           return a + square(v / s);
         });
}

// ------------------------------------------------ Parametric (Sec. 2.2) --

[[nodiscard]] inline TailRisk normal_tail(double mu_loss, double sigma_loss,
                                          Confidence c) {
  const double z = dist::norm_ppf(c.level());
  return {mu_loss + sigma_loss * z,
          mu_loss + sigma_loss * dist::norm_pdf(z) / c.tail()};
}

/// Student-t loss with location mu and *scale* s (not standard deviation).
[[nodiscard]] inline TailRisk student_t_tail(double mu, double scale, double nu,
                                             Confidence c) {
  if (!(nu > 1.0)) throw std::domain_error("t ES requires nu > 1");
  const double z = dist::t_ppf(c.level(), nu);
  return {mu + scale * z, mu + scale * (nu + z * z) * dist::t_pdf(z, nu) /
                                   ((nu - 1.0) * c.tail())};
}

/// Scale of a t distribution with a given standard deviation: s = sd
/// sqrt((nu-2)/nu).
[[nodiscard]] inline double t_scale_for_stdev(double sd, double nu) {
  return sd * dist::t_unit_variance_scale(nu);
}

/// Variance-covariance (delta-normal) on signed exposures w to factor changes
/// x.
[[nodiscard]] inline TailRisk delta_normal(ConstSpan w, ConstSpan mu_x,
                                           const Matrix& cov_x, Confidence c) {
  return normal_tail(-dot(w, mu_x), std::sqrt(quadratic_form(cov_x, w)), c);
}

// --------------------------------------- Filtered HS / MC (Sec. 2.3, 2.8) --

/// Standardised residuals z_i = (r_i - m_i)/sqrt(h_i); entries with h_i <=
/// floor are dropped explicitly (Sec. 2.7: "explicit handling rule").
[[nodiscard]] inline Vector standardize(ConstSpan r, ConstSpan m, ConstSpan h,
                                        double variance_floor = 0.0) {
  Vector z;
  for (std::size_t i = 0; i < r.size(); ++i)
    if (std::isfinite(h[i]) && h[i] > variance_floor)
      z.push_back((r[i] - m[i]) / std::sqrt(h[i]));
  return z;
}

/// FHS one-day losses on a linear exposure: L_j = -exposure * (m + sqrt(h_next)
/// z_j).
[[nodiscard]] inline Vector fhs_losses(ConstSpan z, double h_next,
                                       double exposure, double m_next = 0.0) {
  Vector out(z.size());
  std::ranges::transform(z, out.begin(), [&](double zi) {
    return -exposure * (m_next + std::sqrt(h_next) * zi);
  });
  return out;
}

/// Correlated Gaussian draws: each row of `normals` (independent N(0,1)) is
/// mapped through the Cholesky factor of `cov`. Deterministic given the input.
[[nodiscard]] inline Matrix correlate(const Matrix& normals,
                                      const Matrix& cov) {
  const auto l = cholesky(cov);
  if (!l) throw std::domain_error(l.error().what);
  return normals * l->transpose();
}

/// Matrix of iid N(0,1) draws; `antithetic` appends -Z rows (Sec. 2.8).
template <std::uniform_random_bit_generator G>
[[nodiscard]] Matrix standard_normals(std::size_t rows, std::size_t cols,
                                      G& rng, bool antithetic = false) {
  std::normal_distribution<double> nd;
  const std::size_t base = antithetic ? (rows + 1) / 2 : rows;
  Matrix z(antithetic ? 2 * base : rows, cols);
  for (std::size_t i = 0; i < base; ++i)
    for (std::size_t j = 0; j < cols; ++j) {
      z[i, j] = nd(rng);
      if (antithetic) z[base + i, j] = -z[i, j];
    }
  return z;
}

/// Expected number of tail scenarios M(1-c)   (Sec. 2.3, 2.8)
[[nodiscard]] constexpr double expected_tail_count(std::size_t draws,
                                                   Confidence c) {
  return static_cast<double>(draws) * c.tail();
}

// ---------------------------------------------- Horizon (Sec. 1.10, 2.7) --

/// Square-root-of-time scaling: valid only for a stable, linear, independent
/// diffusion. Provided because policies cite it; prefer explicit paths.
[[nodiscard]] inline double sqrt_time_scale(double one_day, double days) {
  return one_day * std::sqrt(days);
}

/// Non-overlapping h-period sums of log returns.
[[nodiscard]] inline Vector aggregate_nonoverlapping(ConstSpan log_returns,
                                                     std::size_t h) {
  Vector out;
  for (std::size_t i = 0; i + h <= log_returns.size(); i += h)
    out.push_back(
        std::ranges::fold_left(log_returns.subspan(i, h), 0.0, std::plus{}));
  return out;
}

/// Overlapping h-period sums (mechanically serially dependent!).
[[nodiscard]] inline Vector aggregate_overlapping(ConstSpan log_returns,
                                                  std::size_t h) {
  Vector out;
  for (std::size_t i = 0; i + h <= log_returns.size(); ++i)
    out.push_back(
        std::ranges::fold_left(log_returns.subspan(i, h), 0.0, std::plus{}));
  return out;
}

}  // namespace cpp4q::mrm::risk
