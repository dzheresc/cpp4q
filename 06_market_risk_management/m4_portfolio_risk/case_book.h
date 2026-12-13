// m4_portfolio_risk/case_book.h - the handbook's recurring USD teaching book
// ("The recurring case", Sec. 4.1, 4.7) as a full-repricing scenario engine.
//
//   * USD 5m five-year bond, 4% semiannual coupon
//   * USD 4m ten-year bond, 4.5% semiannual coupon
//   * EUR 2m cash
//   * short EUR 1m six-month EUR/USD put, K = 1.15, base implied vol 10%
//   The USD bonds are discounted on a continuous zero proxy curve with nodes at
//   2, 5 and 10 years; the option uses the 2y node as USD rate and a 2% EUR
//   proxy.
//
// Factor contract (Sec. 4.7): additive decimal rate shocks, log FX shock,
// additive decimal vol shock. Market levels are inputs - the book's FRED
// snapshot is not part of the PDF.
#pragma once

#include <array>
#include <cmath>

#include "core/linalg.h"
#include "m3_fixed_income_derivatives/options.h"
#include "m3_fixed_income_derivatives/rates.h"

namespace cpp4q::mrm::cases {

struct MarketState {
  std::array<double, 3> zeros;  // USD 2y, 5y, 10y continuous zero proxies
  double eurusd;                // USD per EUR
  double put_vol;               // implied vol of the put
};

struct Shock {
  std::array<double, 3> dz{};  // decimal rate changes
  double dlog_fx{};            // log change of EUR/USD
  double dvol{};               // decimal vol change
  [[nodiscard]] static Shock From(ConstSpan s) {
    return {{s[0], s[1], s[2]}, s[3], s[4]};
  }
  [[nodiscard]] Shock Scaled(double k) const {
    return {{k * dz[0], k * dz[1], k * dz[2]}, k * dlog_fx, k * dvol};
  }
};

inline constexpr std::size_t kNumFactors = 5;
inline constexpr std::size_t kNumPositions = 4;
inline constexpr std::array<const char*, kNumPositions> kPositionNames{
    "5y bond", "10y bond", "EUR cash", "short EUR put"};

struct TeachingBook {
  rates::FixedBond bond5{5'000'000, 0.04, 5.0, 2};
  rates::FixedBond bond10{4'000'000, 0.045, 10.0, 2};
  double eur_cash = 2'000'000;
  options::European put{options::Kind::kPut, 1.15, 0.5};
  double put_notional = 1'000'000;  // EUR; the book is short this amount
  double eur_rate = 0.02;

  [[nodiscard]] static MarketState Apply(const MarketState& m, const Shock& s) {
    return {{m.zeros[0] + s.dz[0], m.zeros[1] + s.dz[1], m.zeros[2] + s.dz[2]},
            m.eurusd * std::exp(s.dlog_fx),
            m.put_vol + s.dvol};
  }

  /// USD value of each position.
  [[nodiscard]] std::array<double, kNumPositions> Values(
      const MarketState& m) const {
    const rates::ZeroCurve usd({2.0, 5.0, 10.0},
                               {m.zeros[0], m.zeros[1], m.zeros[2]});
    const options::MarketInputs fx{m.eurusd, m.zeros[0], eur_rate, m.put_vol};
    return {bond5.Price(usd), bond10.Price(usd), eur_cash * m.eurusd,
            -put_notional * options::Price(put, fx)};
  }

  /// Positive = loss, one entry per position, positions frozen.
  [[nodiscard]] std::array<double, kNumPositions> Losses(
      const MarketState& base, const Shock& s) const {
    const auto v0 = Values(base), v1 = Values(Apply(base, s));
    std::array<double, kNumPositions> l{};
    for (std::size_t i = 0; i < kNumPositions; ++i) l[i] = v0[i] - v1[i];
    return l;
  }

  /// Full repricing of a scenario matrix (rows = scenarios, cols = 5 factors)
  /// into a (scenarios x positions) loss table for VaR/ES and attribution.
  [[nodiscard]] Matrix LossTable(const MarketState& base,
                                 const Matrix& shocks) const {
    Matrix out(shocks.rows(), kNumPositions);
    for (std::size_t i = 0; i < shocks.rows(); ++i) {
      const auto l = Losses(base, Shock::From(shocks.row(i)));
      std::ranges::copy(l, out.row(i).begin());
    }
    return out;
  }

  [[nodiscard]] double TotalLoss(const MarketState& base,
                                 const Shock& s) const {
    const auto l = Losses(base, s);
    return l[0] + l[1] + l[2] + l[3];
  }
};

}  // namespace cpp4q::mrm::cases
