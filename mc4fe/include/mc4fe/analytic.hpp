// Closed-form benchmarks used throughout the book, both to validate simulations and as
// control variates (Section 4.1).
#pragma once

#include <cmath>
#include <span>

#include "normal.hpp"

namespace mc4fe::analytic {

struct BsInputs {
    double S0, K, r, sigma, T, q = 0.0;  ///< q: continuous dividend yield
};

/// Black-Scholes call (1.4): S e^{-qT} Phi(d1) - K e^{-rT} Phi(d2).
[[nodiscard]] inline double bs_call(const BsInputs& p) noexcept {
    const double sd = p.sigma * std::sqrt(p.T);
    const double d1 = (std::log(p.S0 / p.K) + (p.r - p.q + 0.5 * p.sigma * p.sigma) * p.T) / sd;
    return p.S0 * std::exp(-p.q * p.T) * norm_cdf(d1) - p.K * std::exp(-p.r * p.T) * norm_cdf(d1 - sd);
}
[[nodiscard]] inline double bs_put(const BsInputs& p) noexcept {
    // put-call parity
    return bs_call(p) - p.S0 * std::exp(-p.q * p.T) + p.K * std::exp(-p.r * p.T);
}

struct Greeks {
    double delta, gamma, vega, theta, rho;
};
[[nodiscard]] inline Greeks bs_call_greeks(const BsInputs& p) noexcept {
    const double sqT = std::sqrt(p.T), sd = p.sigma * sqT;
    const double d1 = (std::log(p.S0 / p.K) + (p.r - p.q + 0.5 * p.sigma * p.sigma) * p.T) / sd, d2 = d1 - sd;
    const double dq = std::exp(-p.q * p.T), dr = std::exp(-p.r * p.T);
    return {
        .delta = dq * norm_cdf(d1),
        .gamma = dq * norm_pdf(d1) / (p.S0 * sd),
        .vega = p.S0 * dq * norm_pdf(d1) * sqT,
        .theta = -p.S0 * dq * norm_pdf(d1) * p.sigma / (2 * sqT) - p.r * p.K * dr * norm_cdf(d2) + p.q * p.S0 * dq * norm_cdf(d1),
        .rho = p.K * p.T * dr * norm_cdf(d2),
    };
}

/// Digital (cash-or-nothing) call paying 1{S_T > K}: e^{-rT} Phi(d2).
[[nodiscard]] inline double bs_digital_call(const BsInputs& p) noexcept {
    const double sd = p.sigma * std::sqrt(p.T);
    const double d2 = (std::log(p.S0 / p.K) + (p.r - p.q - 0.5 * p.sigma * p.sigma) * p.T) / sd;
    return std::exp(-p.r * p.T) * norm_cdf(d2);
}

/// Discretely monitored geometric-average Asian call, fixing dates t_i = i T / m, i = 1..m.
/// log G is normal, which makes it the classic control variate for the arithmetic Asian (Ex. 4.1.2).
[[nodiscard]] inline double geometric_asian_call(double S0, double K, double r, double sigma, double T, int m) noexcept {
    const double mm = m;
    const double mu = std::log(S0) + (r - 0.5 * sigma * sigma) * T * (mm + 1) / (2 * mm);
    const double v = sigma * sigma * T * (mm + 1) * (2 * mm + 1) / (6 * mm * mm);
    const double sv = std::sqrt(v);
    const double d1 = (mu - std::log(K) + v) / sv;
    return std::exp(-r * T) * (std::exp(mu + 0.5 * v) * norm_cdf(d1) - K * norm_cdf(d1 - sv));
}

/// Continuously monitored down-and-in / down-and-out call, barrier H <= K, no rebate (Merton 1973;
/// Reiner-Rubinstein). Used to measure the discrete-monitoring bias corrected in Section 6.4.
[[nodiscard]] inline double down_and_in_call(const BsInputs& p, double H) noexcept {
    const double s2 = p.sigma * p.sigma, sqT = std::sqrt(p.T);
    const double lambda = (p.r - p.q + 0.5 * s2) / s2;
    const double y = std::log(H * H / (p.S0 * p.K)) / (p.sigma * sqT) + lambda * p.sigma * sqT;
    return p.S0 * std::exp(-p.q * p.T) * std::pow(H / p.S0, 2 * lambda) * norm_cdf(y) -
           p.K * std::exp(-p.r * p.T) * std::pow(H / p.S0, 2 * lambda - 2) * norm_cdf(y - p.sigma * sqT);
}
[[nodiscard]] inline double down_and_out_call(const BsInputs& p, double H) noexcept {
    return p.S0 <= H ? 0.0 : bs_call(p) - down_and_in_call(p, H);
}

/// Merton (1976) jump-diffusion call (Section 3.5.1): jumps Y = exp(N(a, b^2)) at rate lambda.
///   sum_n e^{-lambda' T} (lambda' T)^n / n!  BS(S, K, T, r_n, sigma_n)
///   lambda' = lambda (1+k), k = E[Y]-1, sigma_n^2 = sigma^2 + n b^2 / T, r_n = r - lambda k + n log(1+k)/T
[[nodiscard]] inline double merton_jump_call(double S0, double K, double r, double sigma, double T, double lambda,
                                             double a, double b, int nmax = 100) noexcept {
    const double k = std::exp(a + 0.5 * b * b) - 1.0;
    const double lp = lambda * (1 + k);
    double sum = 0.0, logw = -lp * T;  // log of Poisson weight
    for (int n = 0; n <= nmax; ++n) {
        if (n > 0) logw += std::log(lp * T / n);
        const double sn = std::sqrt(sigma * sigma + n * b * b / T);
        const double rn = r - lambda * k + n * std::log1p(k) / T;
        sum += std::exp(logw) * bs_call({S0, K, rn, sn, T});
    }
    return sum;
}

/// Vasicek zero-coupon bond B(0,T) for dr = alpha (b - r) dt + sigma dW (Section 3.3.2).
[[nodiscard]] inline double vasicek_bond(double r0, double alpha, double b, double sigma, double T) noexcept {
    const double B = (1 - std::exp(-alpha * T)) / alpha;
    const double A = (b - sigma * sigma / (2 * alpha * alpha)) * (B - T) - sigma * sigma * B * B / (4 * alpha);
    return std::exp(A - B * r0);
}

/// CIR zero-coupon bond for dr = alpha (b - r) dt + sigma sqrt(r) dW (Section 3.4.3).
[[nodiscard]] inline double cir_bond(double r0, double alpha, double b, double sigma, double T) noexcept {
    const double g = std::sqrt(alpha * alpha + 2 * sigma * sigma);
    const double e = std::exp(g * T) - 1.0;
    const double den = (g + alpha) * e + 2 * g;
    const double A = std::pow(2 * g * std::exp((alpha + g) * T / 2) / den, 2 * alpha * b / (sigma * sigma));
    const double B = 2 * e / den;
    return A * std::exp(-B * r0);
}

/// Black's caplet formula: delta * B(0,T_{n+1}) * [F Phi(d1) - K Phi(d2)], vol sigma over [0, T_n].
[[nodiscard]] inline double black_caplet(double discount, double delta, double F, double K, double sigma, double Tn) noexcept {
    const double sd = sigma * std::sqrt(Tn);
    const double d1 = (std::log(F / K) + 0.5 * sd * sd) / sd;
    return discount * delta * (F * norm_cdf(d1) - K * norm_cdf(d1 - sd));
}

}  // namespace mc4fe::analytic
