// m3_fixed_income_derivatives/options.h - Module 3 derivatives
// (Sec. 3.4, 3.5, 3.8).
//
//   d1 = [log(S/K) + (r - q + sigma^2/2) tau] / (sigma sqrt(tau)),  d2 = d1 -
//   sigma sqrt(tau) C = S e^{-q tau} Phi(d1) - K e^{-r tau} Phi(d2);   C - P =
//   S e^{-q tau} - K e^{-r tau} dV ~ grad V' dx + 1/2 dx' H dx;  one factor:
//   Delta dS + 1/2 Gamma dS^2
// For FX (Garman-Kohlhagen) r is the domestic and q the foreign rate.
#pragma once

#include <cmath>

#include "core/core.h"
#include "core/dist.h"
#include "core/linalg.h"
#include "core/optimize.h"

namespace cpp4q::mrm::options {

enum class Kind { call, put };

struct European {
  Kind kind;
  double strike;
  double expiry;  // tau in years
};

struct MarketInputs {
  double spot;
  double r;  // domestic / discount rate, continuous
  double q;  // dividend or foreign rate, continuous
  double vol;
};

/// Raw (unscaled) Greeks of one unit of the option.
struct Greeks {
  double price, delta, gamma, vega, theta, rho, rho_foreign, vanna;
  /// Reporting conventions (Sec. 3.5 table): vega per vol point, rho per bp,
  /// theta per day on a 365-day calendar.
  [[nodiscard]] double vega_per_vol_point() const { return vega * vol_point; }
  [[nodiscard]] double rho_per_bp() const { return rho * basis_point; }
  [[nodiscard]] double theta_per_day(double days = 365.0) const {
    return theta / days;
  }
};

[[nodiscard]] inline Greeks black_scholes(const European& o,
                                          const MarketInputs& m) {
  const double st = std::sqrt(o.expiry);
  const double d1 = (std::log(m.spot / o.strike) +
                     (m.r - m.q + 0.5 * m.vol * m.vol) * o.expiry) /
                    (m.vol * st);
  const double d2 = d1 - m.vol * st;
  const double dq = std::exp(-m.q * o.expiry), dr = std::exp(-m.r * o.expiry);
  const double pdf = dist::norm_pdf(d1);
  const double sgn = o.kind == Kind::call ? 1.0 : -1.0;
  const double nd1 = dist::norm_cdf(sgn * d1), nd2 = dist::norm_cdf(sgn * d2);

  Greeks g{};
  g.price = sgn * (m.spot * dq * nd1 - o.strike * dr * nd2);
  g.delta = sgn * dq * nd1;
  g.gamma = dq * pdf / (m.spot * m.vol * st);
  g.vega = m.spot * dq * pdf * st;
  g.theta = -m.spot * dq * pdf * m.vol / (2 * st) +
            sgn * (m.q * m.spot * dq * nd1 - m.r * o.strike * dr * nd2);
  g.rho = sgn * o.strike * o.expiry * dr * nd2;
  g.rho_foreign = -sgn * m.spot * o.expiry * dq * nd1;
  g.vanna = -dq * pdf * d2 / m.vol;
  return g;
}

[[nodiscard]] inline double price(const European& o, const MarketInputs& m) {
  return black_scholes(o, m).price;
}

/// Implied volatility by bracketing root search.
[[nodiscard]] inline Result<double> implied_vol(const European& o,
                                                MarketInputs m, double target) {
  return opt::find_root(
      [&](double v) {
        m.vol = v;
        return price(o, m) - target;
      },
      1e-6, 5.0, 1e-14);
}

// ------------------------------------------- Local P&L approximations ----

struct TaylorPnl {
  double delta_only;
  double delta_gamma;
};

/// One-factor spot approximations for a position of `quantity` options.
[[nodiscard]] inline TaylorPnl spot_taylor(const Greeks& g, double quantity,
                                           double ds) {
  const double d = quantity * g.delta * ds;
  return {d, d + 0.5 * quantity * g.gamma * ds * ds};
}

/// Second-order multi-factor approximation dV ~ grad' dx + 1/2 dx' H dx.
[[nodiscard]] inline double second_order_pnl(ConstSpan gradient,
                                             const Matrix& hessian,
                                             ConstSpan dx) {
  return dot(gradient, dx) + 0.5 * quadratic_form(hessian, dx);
}

/// Full repricing P&L of `quantity` options between two market states.
[[nodiscard]] inline double full_pnl(const European& o, double quantity,
                                     const MarketInputs& before,
                                     const MarketInputs& after) {
  return quantity * (price(o, after) - price(o, before));
}

// ------------------------------------------------ Hedge design (3.8) -----

struct GammaVegaHedge {
  double qty_a, qty_b;
  double determinant;  // small => the two instruments have similar ratios,
                       // large opposing sizes
};

/// Quantities of instruments A and B that neutralise the book's gamma and vega:
///   [gA gB; vA vB] [qA; qB] = -[gamma_book; vega_book]
[[nodiscard]] inline Result<GammaVegaHedge> gamma_vega_hedge(
    const Greeks& a, const Greeks& b, double book_gamma, double book_vega,
    double min_abs_det = 1e-12) {
  auto s = solve(Matrix{{a.gamma, b.gamma}, {a.vega, b.vega}},
                 Vector{-book_gamma, -book_vega});
  if (!s) return std::unexpected(s.error());
  if (std::abs(s->determinant) < min_abs_det)
    return fail("gamma_vega_hedge: ill-conditioned hedge matrix");
  return GammaVegaHedge{s->x[0], s->x[1], s->determinant};
}

}  // namespace cpp4q::mrm::options
