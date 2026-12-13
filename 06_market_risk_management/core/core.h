// core/core.h - vocabulary types shared by every module.
//
// Book conventions (Handbook, "Notation and units"):
//   L = -dV is a loss; positive L means money lost.
//   c is the confidence level, alpha = 1 - c the tail probability.
//   Rates and vols are decimals: 1 bp = 1e-4, 1 vol point = 0.01.
#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <expected>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace cpp4q::mrm {

using Vector = std::vector<double>;
using ConstSpan = std::span<const double>;

inline constexpr double basis_point = 1e-4;
inline constexpr double vol_point = 1e-2;
inline constexpr double trading_days_per_year = 252.0;

/// Confidence level c in (0, 1). Construction validates the range, so every
/// function taking a Confidence can rely on it.
class Confidence {
 public:
  constexpr explicit Confidence(double c) : c_{c} {
    if (!(c > 0.0 && c < 1.0))
      throw std::domain_error("confidence must lie in (0,1)");
  }
  [[nodiscard]] constexpr double level() const noexcept { return c_; }
  [[nodiscard]] constexpr double tail() const noexcept {
    return 1.0 - c_;
  }  // alpha
  constexpr auto operator<=>(const Confidence&) const = default;

 private:
  double c_;
};

namespace literals {
/// 99.0_conf  ->  Confidence{0.99}
consteval Confidence operator""_conf(long double pct) {
  return Confidence{static_cast<double>(pct) / 100.0};
}
consteval Confidence operator""_conf(unsigned long long pct) {
  return Confidence{static_cast<double>(pct) / 100.0};
}
}  // namespace literals

/// A VaR / ES pair, both expressed as positive losses.
struct TailRisk {
  double var{};
  double es{};
};

/// Error returned by estimators that can legitimately fail (non-convergence,
/// insufficient data, parameters outside the model's domain).
struct Error {
  std::string what;
};

template <class T>
using Result = std::expected<T, Error>;

[[nodiscard]] inline std::unexpected<Error> fail(std::string msg) {
  return std::unexpected<Error>{Error{std::move(msg)}};
}

/// Any callable that maps a real number to a real number.
template <class F>
concept RealFunction =
    std::regular_invocable<F, double> &&
    std::convertible_to<std::invoke_result_t<F, double>, double>;

/// Any callable that maps a span of reals to a real number (objective
/// functions).
template <class F>
concept Objective =
    std::regular_invocable<F, ConstSpan> &&
    std::convertible_to<std::invoke_result_t<F, ConstSpan>, double>;

[[nodiscard]] constexpr double square(double x) noexcept { return x * x; }

/// Consecutive pairs (x[i], x[i+1]). Equivalent to views::adjacent<2>, spelled
/// with zip + drop because libc++ 18 does not ship adjacent yet.
template <std::ranges::viewable_range R>
[[nodiscard]] constexpr auto adjacent_pairs(R&& r) {
  auto v = std::views::all(std::forward<R>(r));
  return std::views::zip(v, v | std::views::drop(1));
}

}  // namespace cpp4q::mrm
