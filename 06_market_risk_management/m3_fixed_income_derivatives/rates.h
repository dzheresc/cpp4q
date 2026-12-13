// m3_fixed_income_derivatives/rates.h - Module 3 fixed income
// (Sec. 3.1-3.3, 3.7, 3.9, 3.10).
//
//   P = sum C_i D(0,t_i),   D(0,t) = exp(-t z(t))
//   f(s,t) = -log[D(t)/D(s)] / (t-s)
//   D_mod = -(1/P) dP/dy,  C = (1/P) d2P/dy2,  dP ~ -P D_mod dy + 1/2 P C dy^2
//   Swap par rate (single curve) = (D(t0) - D(tn)) / sum delta_i D(t_i)
//   Vasicek  dr = kappa(theta - r)dt + sigma dW
//   CIR      dr = kappa(theta - r)dt + sigma sqrt(r) dW
#pragma once

#include <algorithm>
#include <cmath>
#include <random>
#include <ranges>
#include <utility>

#include "core/core.h"
#include "core/linalg.h"
#include "core/optimize.h"

namespace cpp4q::mrm::rates {

// --------------------------------------------------------------- Curves ---

/// Anything that returns discount factors.
template <class C>
concept YieldCurve = requires(const C c, double t) {
  { c.df(t) } -> std::convertible_to<double>;
};

/// Continuously-compounded zero-rate curve, linear in zero rate between nodes,
/// flat beyond. Nodes are the key-rate buckets (Sec. 3.2, 3.7).
class ZeroCurve {
 public:
  ZeroCurve(Vector tenors, Vector zeros)
      : t_{std::move(tenors)}, z_{std::move(zeros)} {
    if (t_.size() != z_.size() || t_.empty())
      throw std::invalid_argument("ZeroCurve: size mismatch");
    if (!std::ranges::is_sorted(t_))
      throw std::invalid_argument("ZeroCurve: tenors must be increasing");
  }
  [[nodiscard]] double zero(double t) const {
    if (t <= t_.front()) return z_.front();
    if (t >= t_.back()) return z_.back();
    const auto hi =
        static_cast<std::size_t>(std::ranges::upper_bound(t_, t) - t_.begin());
    const std::size_t lo = hi - 1;
    const double w = (t - t_[lo]) / (t_[hi] - t_[lo]);
    return z_[lo] + w * (z_[hi] - z_[lo]);
  }
  [[nodiscard]] double df(double t) const { return std::exp(-zero(t) * t); }

  [[nodiscard]] ZeroCurve bumped(std::size_t node, double shift) const {
    ZeroCurve c = *this;
    c.z_.at(node) += shift;
    return c;
  }
  [[nodiscard]] ZeroCurve shifted(ConstSpan shifts) const {
    ZeroCurve c = *this;
    for (std::size_t i = 0; i < z_.size(); ++i) c.z_[i] += shifts[i];
    return c;
  }
  [[nodiscard]] ZeroCurve parallel(double shift) const {
    ZeroCurve c = *this;
    for (double& z : c.z_) z += shift;
    return c;
  }
  [[nodiscard]] const Vector& tenors() const noexcept { return t_; }
  [[nodiscard]] const Vector& zeros() const noexcept { return z_; }

 private:
  Vector t_, z_;
};

/// Discount-factor curve interpolated log-linearly (piecewise-constant
/// instantaneous forward between knots, Sec. 3.7). D(0) = 1.
class DiscountCurve {
 public:
  DiscountCurve(Vector times, Vector dfs)
      : t_{std::move(times)}, d_{std::move(dfs)} {
    if (t_.size() != d_.size() || t_.empty())
      throw std::invalid_argument("DiscountCurve: size mismatch");
    if (t_.front() != 0.0) {
      t_.insert(t_.begin(), 0.0);
      d_.insert(d_.begin(), 1.0);
    }
  }
  [[nodiscard]] double df(double t) const {
    if (t <= 0.0) return 1.0;
    if (t >= t_.back()) {  // flat forward extrapolation from the last segment
      const std::size_t n = t_.size();
      const double f =
          -std::log(d_[n - 1] / d_[n - 2]) / (t_[n - 1] - t_[n - 2]);
      return d_.back() * std::exp(-f * (t - t_.back()));
    }
    const auto hi =
        static_cast<std::size_t>(std::ranges::upper_bound(t_, t) - t_.begin());
    const std::size_t lo = hi - 1;
    const double w = (t - t_[lo]) / (t_[hi] - t_[lo]);
    return std::exp((1.0 - w) * std::log(d_[lo]) + w * std::log(d_[hi]));
  }
  [[nodiscard]] const Vector& factors() const noexcept { return d_; }

 private:
  Vector t_, d_;
};

/// Continuously compounded zero rate -log D(t)/t
template <YieldCurve C>
[[nodiscard]] double zero_rate(const C& c, double t) {
  return -std::log(c.df(t)) / t;
}

/// Continuously compounded forward rate between s and t.
template <YieldCurve C>
[[nodiscard]] double forward_rate(const C& c, double s, double t) {
  return -std::log(c.df(t) / c.df(s)) / (t - s);
}

/// Simple-compounded forward over [s,t]: (D(s)/D(t) - 1)/(t-s)
template <YieldCurve C>
[[nodiscard]] double simple_forward(const C& c, double s, double t) {
  return (c.df(s) / c.df(t) - 1.0) / (t - s);
}

/// Annual-coupon instrument quote for bootstrapping: price per 100 and coupon
/// per 100.
struct AnnualQuote {
  int maturity_years;
  double coupon;
  double price;
};

/// Sequential bootstrap of D(1), D(2), ... from annual-coupon quotes of
/// consecutive maturities 1..n (classroom set-up of Sec. 3.7).
[[nodiscard]] inline Result<Vector> bootstrap_annual(
    std::span<const AnnualQuote> quotes) {
  Vector d;
  for (const auto& [n, c, p] : quotes) {
    if (n != static_cast<int>(d.size()) + 1)
      return fail("bootstrap_annual: maturities must be 1,2,...,n");
    const double pv_known = c * std::ranges::fold_left(d, 0.0, std::plus{});
    const double dn = (p - pv_known) / (100.0 + c);
    if (!(dn > 0.0))
      return fail("bootstrap_annual: non-positive discount factor");
    d.push_back(dn);
  }
  return d;
}

// ---------------------------------------------------- Fixed-rate bonds ---

struct Cashflow {
  double time;
  double amount;
};

struct FixedBond {
  double face;
  double coupon_rate;  // annual, decimal
  double maturity;     // years, multiple of 1/frequency
  int frequency = 2;   // coupons per year

  [[nodiscard]] std::vector<Cashflow> cashflows() const {
    const int n = static_cast<int>(std::lround(maturity * frequency));
    std::vector<Cashflow> cf;
    cf.reserve(static_cast<std::size_t>(n));
    for (int i = 1; i <= n; ++i)
      cf.push_back({static_cast<double>(i) / frequency,
                    face * coupon_rate / frequency + (i == n ? face : 0.0)});
    return cf;
  }

  /// P(y) = sum C_i (1 + y/m)^(-m t_i)
  [[nodiscard]] double price(double y) const {
    double p = 0;
    for (auto [t, c] : cashflows())
      p += c * std::pow(1.0 + y / frequency, -frequency * t);
    return p;
  }
  template <YieldCurve C>
  [[nodiscard]] double price(const C& curve) const {
    double p = 0;
    for (auto [t, c] : cashflows()) p += c * curve.df(t);
    return p;
  }
  [[nodiscard]] Result<double> yield(double target_price) const {
    return opt::find_root([&](double y) { return price(y) - target_price; },
                          -0.5, 2.0, 1e-14);
  }
  [[nodiscard]] double macaulay_duration(double y) const {
    double p = 0, tw = 0;
    for (auto [t, c] : cashflows()) {
      const double pv = c * std::pow(1.0 + y / frequency, -frequency * t);
      p += pv;
      tw += t * pv;
    }
    return tw / p;
  }
  [[nodiscard]] double modified_duration(double y) const {
    return macaulay_duration(y) / (1.0 + y / frequency);
  }
  [[nodiscard]] double convexity(double y) const {
    const double m = frequency;
    double s = 0;
    for (auto [t, c] : cashflows())
      s += c * t * (t + 1.0 / m) * std::pow(1.0 + y / m, -m * t - 2.0);
    return s / price(y);
  }
  /// Signed P&L for a +1bp yield move (negative for a long bond).
  [[nodiscard]] double dv01(double y) const {
    return price(y + basis_point) - price(y);
  }
  /// Duration-only and duration+convexity P&L approximations.
  [[nodiscard]] std::pair<double, double> taylor_pnl(double y,
                                                     double dy) const {
    const double p = price(y), dm = modified_duration(y), cx = convexity(y);
    const double first = -p * dm * dy;
    return {first, first + 0.5 * p * cx * dy * dy};
  }
};

/// Signed key-rate DV01 ladder: value change for +bump on each zero node,
/// others held, linear interpolation retained (Sec. 3.2, 3.7).
template <std::invocable<const ZeroCurve&> Pricer>
[[nodiscard]] Vector key_rate_dv01(Pricer&& value, const ZeroCurve& curve,
                                   double bump = basis_point) {
  const double base = value(curve);
  Vector out(curve.tenors().size());
  for (std::size_t i = 0; i < out.size(); ++i)
    out[i] = value(curve.bumped(i, bump)) - base;
  return out;
}

// ------------------------------------------------- Swaps and forwards ----

/// Fixed-leg annuity sum delta_i D(t_i) for a regular schedule.
template <YieldCurve C>
[[nodiscard]] double annuity(const C& c, double maturity, int frequency = 1) {
  const int n = static_cast<int>(std::lround(maturity * frequency));
  double a = 0;
  for (int i = 1; i <= n; ++i)
    a += c.df(static_cast<double>(i) / frequency) / frequency;
  return a;
}

/// Single-curve spot-start par swap rate (1 - D(T)) / A   (Sec. 3.4, 3.7)
template <YieldCurve C>
[[nodiscard]] double par_swap_rate(const C& c, double maturity,
                                   int frequency = 1) {
  return (1.0 - c.df(maturity)) / annuity(c, maturity, frequency);
}

/// Value of a receive-fixed swap: N (K A - (1 - D(T))). Pay-fixed is the
/// negative.
template <YieldCurve C>
[[nodiscard]] double receive_fixed_swap_value(const C& c, double notional,
                                              double fixed_rate,
                                              double maturity,
                                              int frequency = 1) {
  return notional * (fixed_rate * annuity(c, maturity, frequency) -
                     (1.0 - c.df(maturity)));
}

/// Covered-interest-parity forward F = S D_foreign / D_domestic (Sec. 3.4).
[[nodiscard]] inline double fx_forward_rate(double spot, double df_foreign,
                                            double df_domestic) {
  return spot * df_foreign / df_domestic;
}

/// Domestic value of a long foreign-currency forward: N D_dom (F - K).
[[nodiscard]] inline double fx_forward_value(double notional, double forward,
                                             double strike,
                                             double df_domestic) {
  return notional * df_domestic * (forward - strike);
}

// --------------------------------------------- Short-rate models (3.3) ---

struct Vasicek {
  double kappa, theta, sigma;

  [[nodiscard]] double conditional_mean(double r, double dt) const {
    return theta + (r - theta) * std::exp(-kappa * dt);
  }
  [[nodiscard]] double conditional_variance(double dt) const {
    return sigma * sigma * (-std::expm1(-2 * kappa * dt)) / (2 * kappa);
  }

  /// Exact Gaussian transition driven by supplied N(0,1) shocks.
  [[nodiscard]] Vector path(double r0, double dt, ConstSpan normals) const {
    Vector r{r0};
    const double sd = std::sqrt(conditional_variance(dt));
    for (double z : normals)
      r.push_back(conditional_mean(r.back(), dt) + sd * z);
    return r;
  }

  /// Zero-coupon price A(tau) exp(-B(tau) r) under constant risk-neutral
  /// parameters (Sec. 3.9).
  [[nodiscard]] double zero_coupon_price(double r, double tau) const {
    const double b = -std::expm1(-kappa * tau) / kappa;
    const double ln_a =
        (theta - sigma * sigma / (2 * kappa * kappa)) * (b - tau) -
        sigma * sigma * b * b / (4 * kappa);
    return std::exp(ln_a - b * r);
  }

  /// Recover (kappa, theta, sigma) from the exact AR(1): r' = a + b r + e,
  /// sd(e) = s.
  [[nodiscard]] static Result<Vasicek> from_ar1(double intercept, double slope,
                                                double resid_sd, double dt) {
    if (!(slope > 0.0 && slope < 1.0))
      return fail("Vasicek::from_ar1: slope must lie in (0,1)");
    const double k = -std::log(slope) / dt;
    return Vasicek{k, intercept / (1.0 - slope),
                   resid_sd * std::sqrt(2.0 * k / (1.0 - slope * slope))};
  }

  /// OLS of r_{t+1} on r_t, then `from_ar1`.
  [[nodiscard]] static Result<Vasicek> calibrate(ConstSpan r, double dt) {
    const std::size_t n = r.size() - 1;
    Matrix x(n, 2);
    Vector y(n);
    for (std::size_t i = 0; i < n; ++i) {
      x[i, 0] = 1.0;
      x[i, 1] = r[i];
      y[i] = r[i + 1];
    }
    auto beta = least_squares(x, y);
    if (!beta) return std::unexpected(beta.error());
    double ss = 0;
    for (std::size_t i = 0; i < n; ++i)
      ss += square(y[i] - (*beta)[0] - (*beta)[1] * r[i]);
    return from_ar1((*beta)[0], (*beta)[1],
                    std::sqrt(ss / static_cast<double>(n - 2)), dt);
  }
};

struct Cir {
  double kappa, theta, sigma;

  [[nodiscard]] double conditional_mean(double r, double dt) const {
    return theta + (r - theta) * std::exp(-kappa * dt);
  }
  [[nodiscard]] double conditional_variance(double r, double dt) const {
    const double e = std::exp(-kappa * dt);
    return r * sigma * sigma / kappa * (e - e * e) +
           theta * sigma * sigma / (2 * kappa) * square(1 - e);
  }
  /// 2 kappa theta >= sigma^2 keeps zero unattainable.
  [[nodiscard]] bool feller() const {
    return 2 * kappa * theta >= sigma * sigma;
  }

  /// Exact step: r' = c * chi'^2(df, lambda), sampled as a Poisson mixture of
  /// central chi-squares (no Euler bias, never negative).
  template <std::uniform_random_bit_generator G>
  [[nodiscard]] double step(double r, double dt, G& rng) const {
    const double c = sigma * sigma * (-std::expm1(-kappa * dt)) / (4 * kappa);
    const double df = 4 * kappa * theta / (sigma * sigma);
    const double lambda = r * std::exp(-kappa * dt) / c;
    const auto n = std::poisson_distribution<int>{0.5 * lambda}(rng);
    return c * std::gamma_distribution<double>{0.5 * df + n, 2.0}(rng);
  }
  template <std::uniform_random_bit_generator G>
  [[nodiscard]] Vector path(double r0, double dt, std::size_t steps,
                            G& rng) const {
    Vector r{r0};
    for (std::size_t i = 0; i < steps; ++i)
      r.push_back(step(r.back(), dt, rng));
    return r;
  }
};

// ------------------------------------- Banking book (Sec. 3.10, IRRBB) ---

/// EVE change ~ -(A D_A - L D_L) dy  (duration approximation, no optionality)
[[nodiscard]] constexpr double eve_change(double assets, double dur_assets,
                                          double liabilities,
                                          double dur_liabilities, double dy) {
  return -(assets * dur_assets - liabilities * dur_liabilities) * dy;
}
/// One-year NII change from repricing gaps: (repricing assets - repricing
/// liabilities) dy
[[nodiscard]] constexpr double nii_change(double repricing_assets,
                                          double repricing_liabilities,
                                          double dy) {
  return (repricing_assets - repricing_liabilities) * dy;
}

}  // namespace cpp4q::mrm::rates
