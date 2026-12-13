// m5_backtesting_stress/stress.h - Module 5 stress testing tools and Module 4
// attribution bridges.
//
//   Reverse stress along a direction: smallest s with loss(s d) >= trigger
//   (Sec. 5.4, 5.9) Mahalanobis size of a shock: sqrt(x' Sigma^-1 x) Sequential
//   (waterfall) attribution, optionally averaged over both orders
//   (Sec. 4.5, 4.8)
#pragma once

#include <cmath>
#include <optional>
#include <vector>

#include "core/core.h"
#include "core/linalg.h"
#include "core/optimize.h"

namespace cpp4q::mrm::stress {

/// Scan `loss(scale)` on a uniform grid in (0, max_scale] and refine the first
/// crossing of `trigger` by root finding. Returns nullopt if never crossed.
/// Scanning first matters: non-linear books can cross a trigger more than once.
template <RealFunction F>
[[nodiscard]] std::optional<double> reverse_stress_scale(F&& loss,
                                                         double trigger,
                                                         double max_scale,
                                                         int grid = 200) {
  double prev_s = 0.0, prev_l = loss(0.0);
  if (prev_l >= trigger) return 0.0;
  for (int i = 1; i <= grid; ++i) {
    const double s = max_scale * i / grid, l = loss(s);
    if (l >= trigger) {
      auto r = opt::find_root([&](double x) { return loss(x) - trigger; },
                              prev_s, s, 1e-12);
      return r ? std::optional{*r} : std::optional{s};
    }
    prev_s = s;
    prev_l = l;
  }
  return std::nullopt;
}

[[nodiscard]] inline Result<double> mahalanobis(ConstSpan shock,
                                                const Matrix& cov) {
  auto s = solve(cov, Vector(shock.begin(), shock.end()));
  if (!s) return std::unexpected(s.error());
  return std::sqrt(dot(shock, s->x));
}

/// Waterfall from `from` to `to`, switching one block of coordinates at a time
/// in the given order; contribution k = f(after block k) - f(before block k).
template <std::regular_invocable<ConstSpan> F>
[[nodiscard]] Vector sequential_attribution(
    F&& f, ConstSpan from, ConstSpan to,
    const std::vector<std::vector<std::size_t>>& blocks) {
  Vector state(from.begin(), from.end());
  Vector out;
  double prev = f(ConstSpan{state});
  for (const auto& b : blocks) {
    for (std::size_t i : b) state[i] = to[i];
    const double cur = f(ConstSpan{state});
    out.push_back(cur - prev);
    prev = cur;
  }
  return out;
}

/// Average of the forward-order and reverse-order waterfalls, so interaction is
/// not allocated arbitrarily to whichever block runs last.
template <std::regular_invocable<ConstSpan> F>
[[nodiscard]] Vector symmetric_attribution(
    F&& f, ConstSpan from, ConstSpan to,
    const std::vector<std::vector<std::size_t>>& blocks) {
  const Vector fwd = sequential_attribution(f, from, to, blocks);
  std::vector<std::vector<std::size_t>> rev(blocks.rbegin(), blocks.rend());
  Vector bwd = sequential_attribution(f, from, to, rev);
  std::ranges::reverse(bwd);
  Vector avg(fwd.size());
  for (std::size_t i = 0; i < avg.size(); ++i) avg[i] = 0.5 * (fwd[i] + bwd[i]);
  return avg;
}

}  // namespace cpp4q::mrm::stress
