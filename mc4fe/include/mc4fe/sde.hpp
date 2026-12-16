// Chapter 6: discretisation methods for dX = a(t,X) dt + b(t,X) dW.
//   6.1.1 Euler (strong order 1/2, weak order 1)
//   6.2.1 Milstein (strong order 1) and the simplified weak second-order scheme (6.36)
//   6.2.4 Richardson extrapolation: 2 E f(X^{h/2}) - E f(X^{h}) removes the O(h) bias
//   6.4   Brownian-interpolation correction for barrier crossing between monitoring dates
//   6.5   change of variables: simulate log S instead of S
#pragma once

#include <cmath>
#include <concepts>
#include <span>

#include "normal.hpp"
#include "rng.hpp"

namespace mc4fe::sde {

/// A scalar SDE: drift a, diffusion b and the derivatives the higher-order schemes need.
template <class M>
concept ScalarSde = requires(const M& m, double t, double x) {
    { m.a(t, x) } -> std::convertible_to<double>;
    { m.b(t, x) } -> std::convertible_to<double>;
};
template <class M>
concept ScalarSde2 = ScalarSde<M> && requires(const M& m, double t, double x) {
    { m.a_x(t, x) } -> std::convertible_to<double>;
    { m.a_xx(t, x) } -> std::convertible_to<double>;
    { m.b_x(t, x) } -> std::convertible_to<double>;
    { m.b_xx(t, x) } -> std::convertible_to<double>;
};

/// Euler (6.2): X += a h + b dW.
template <ScalarSde M>
[[nodiscard]] double euler_step(const M& m, double t, double x, double h, double dw) {
    return x + m.a(t, x) * h + m.b(t, x) * dw;
}

/// Milstein (6.10): adds 1/2 b b_x (dW^2 - h), from the Ito expansion of b(X).
template <ScalarSde2 M>
[[nodiscard]] double milstein_step(const M& m, double t, double x, double h, double dw) {
    const double b = m.b(t, x);
    return x + m.a(t, x) * h + b * dw + 0.5 * b * m.b_x(t, x) * (dw * dw - h);
}

/// Simplified second-order weak scheme (6.36), time-homogeneous coefficients:
///   X += a h + b dW + 1/2 b b' (dW^2 - h) + 1/2 (a' b + a b' + 1/2 b'' b^2) dW h + 1/2 (a a' + 1/2 a'' b^2) h^2.
/// dW may be replaced by a three-point variable with matching moments without losing order.
template <ScalarSde2 M>
[[nodiscard]] double weak2_step(const M& m, double t, double x, double h, double dw) {
    const double a = m.a(t, x), b = m.b(t, x), ax = m.a_x(t, x), axx = m.a_xx(t, x), bx = m.b_x(t, x), bxx = m.b_xx(t, x);
    return x + a * h + b * dw + 0.5 * b * bx * (dw * dw - h) + 0.5 * (ax * b + a * bx + 0.5 * bxx * b * b) * dw * h +
           0.5 * (a * ax + 0.5 * axx * b * b) * h * h;
}

enum class Scheme { Euler, Milstein, Weak2 };

/// Simulate X(T) with n equal steps from n normals.
template <Scheme S, class M>
[[nodiscard]] double terminal(const M& m, double x0, double T, std::span<const double> z) {
    const std::size_t n = z.size();
    const double h = T / static_cast<double>(n), sq = std::sqrt(h);
    double x = x0, t = 0.0;
    for (std::size_t i = 0; i < n; ++i, t += h) {
        const double dw = sq * z[i];
        if constexpr (S == Scheme::Euler) x = euler_step(m, t, x, h, dw);
        else if constexpr (S == Scheme::Milstein) x = milstein_step(m, t, x, h, dw);
        else x = weak2_step(m, t, x, h, dw);
    }
    return x;
}

/// Coarse/fine pair driven by the same Brownian path: fine uses 2n steps with normals zf (size 2n),
/// coarse uses the summed increments. Returns {X_h(T), X_{h/2}(T)}; their combination
/// 2 f(X_{h/2}) - f(X_h) is the Richardson-extrapolated estimator (6.2.4).
template <Scheme S, class M>
[[nodiscard]] std::pair<double, double> coarse_fine(const M& m, double x0, double T, std::span<const double> zf) {
    const std::size_t nf = zf.size(), nc = nf / 2;
    const double hf = T / static_cast<double>(nf), hc = 2 * hf;
    double xf = x0, xc = x0, t = 0.0;
    for (std::size_t i = 0; i < nc; ++i, t += hc) {
        const double dw1 = std::sqrt(hf) * zf[2 * i], dw2 = std::sqrt(hf) * zf[2 * i + 1];
        auto step = [&](double tt, double x, double h, double dw) {
            if constexpr (S == Scheme::Euler) return euler_step(m, tt, x, h, dw);
            else if constexpr (S == Scheme::Milstein) return milstein_step(m, tt, x, h, dw);
            else return weak2_step(m, tt, x, h, dw);
        };
        xf = step(t, xf, hf, dw1);
        xf = step(t + hf, xf, hf, dw2);
        xc = step(t, xc, hc, dw1 + dw2);
    }
    return {xc, xf};
}

/// GBM written as an SDE in S (for testing schemes against the exact solution).
struct GbmSde {
    double mu, sigma;
    [[nodiscard]] double a(double, double x) const noexcept { return mu * x; }
    [[nodiscard]] double b(double, double x) const noexcept { return sigma * x; }
    [[nodiscard]] double a_x(double, double) const noexcept { return mu; }
    [[nodiscard]] double a_xx(double, double) const noexcept { return 0.0; }
    [[nodiscard]] double b_x(double, double) const noexcept { return sigma; }
    [[nodiscard]] double b_xx(double, double) const noexcept { return 0.0; }
};

/// CEV-type model dS = mu S dt + sigma S^beta dW (no closed form for most payoffs; Section 6.5 example).
struct CevSde {
    double mu, sigma, beta;
    [[nodiscard]] double a(double, double x) const noexcept { return mu * x; }
    [[nodiscard]] double b(double, double x) const noexcept { return sigma * std::pow(std::max(x, 0.0), beta); }
    [[nodiscard]] double a_x(double, double) const noexcept { return mu; }
    [[nodiscard]] double a_xx(double, double) const noexcept { return 0.0; }
    [[nodiscard]] double b_x(double, double x) const noexcept { return x > 0 ? sigma * beta * std::pow(x, beta - 1) : 0.0; }
    [[nodiscard]] double b_xx(double, double x) const noexcept {
        return x > 0 ? sigma * beta * (beta - 1) * std::pow(x, beta - 2) : 0.0;
    }
};

// --------------------------------------------------------------------- 6.4 Brownian interpolation
/// Probability that a Brownian motion with volatility sigma, conditioned on log-values x and y at
/// the ends of an interval of length h, stays above a lower barrier log-level c (both x,y > c):
///   P(no crossing) = 1 - exp(-2 (x - c)(y - c) / (sigma^2 h))   (Section 6.4, from the law of the bridge maximum)
[[nodiscard]] inline double bridge_survival_lower(double x, double y, double c, double sigma, double h) noexcept {
    if (x <= c || y <= c) return 0.0;
    return 1.0 - std::exp(-2.0 * (x - c) * (y - c) / (sigma * sigma * h));
}

/// Down-and-out call under GBM monitored continuously, simulated on a grid with the bridge
/// correction: payoff (S_T - K)^+ * prod_i P(survive step i). Removes the O(sqrt(h)) monitoring bias.
[[nodiscard]] inline double down_out_call_bridge(double S0, double K, double H, double r, double sigma, double T,
                                                 std::span<const double> z) {
    const std::size_t n = z.size();
    const double h = T / static_cast<double>(n), sq = std::sqrt(h), c = std::log(H);
    double x = std::log(S0), w = 1.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double y = x + (r - 0.5 * sigma * sigma) * h + sigma * sq * z[i];
        w *= bridge_survival_lower(x, y, c, sigma, h);
        if (w == 0.0) return 0.0;
        x = y;
    }
    return std::exp(-r * T) * std::max(std::exp(x) - K, 0.0) * w;
}

/// Same option with naive discrete monitoring only at grid dates (biased high for a knock-out).
[[nodiscard]] inline double down_out_call_discrete(double S0, double K, double H, double r, double sigma, double T,
                                                   std::span<const double> z) {
    const std::size_t n = z.size();
    const double h = T / static_cast<double>(n), sq = std::sqrt(h), c = std::log(H);
    double x = std::log(S0);
    for (std::size_t i = 0; i < n; ++i) {
        x += (r - 0.5 * sigma * sigma) * h + sigma * sq * z[i];
        if (x <= c) return 0.0;
    }
    return std::exp(-r * T) * std::max(std::exp(x) - K, 0.0);
}

/// Broadie-Glasserman-Kou continuity correction: discrete barrier ~ continuous barrier shifted by
/// exp(+/- 0.5826 sigma sqrt(h)) (see the remarks after Section 6.4).
inline constexpr double bgk_beta = 0.5825971579390106;  // -zeta(1/2)/sqrt(2 pi)

}  // namespace mc4fe::sde
