// Chapter 9: applications in risk management.
//   9.1 loss probabilities and VaR from simulated portfolio losses
//   9.2 the delta-gamma approximation L ~ Q = a + sum b_j Z_j + lambda_j Z_j^2 (9.4) and
//       importance sampling by exponentially twisting Q (9.10)-(9.11)
//   9.4 portfolio credit risk in a (one-factor) Gaussian copula, with factor mean-shift IS
#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <span>
#include <vector>

#include "linalg.hpp"
#include "normal.hpp"
#include "stats.hpp"

namespace mc4fe::risk {

/// Empirical VaR at level p from a loss sample: the ceil(n p)-th order statistic (9.1.2).
[[nodiscard]] inline double value_at_risk(std::vector<double> losses, double p) {
    const auto k = static_cast<std::size_t>(std::ceil(p * static_cast<double>(losses.size()))) - 1;
    std::ranges::nth_element(losses, losses.begin() + static_cast<long>(k));
    return losses[k];
}

/// Diagonalised delta-gamma approximation (9.2-9.4). Portfolio sensitivities delta, gamma to
/// risk factors with Delta S ~ N(0, Sigma). We find C with C C' = Sigma and -1/2 C' Gamma C = Lambda
/// diagonal, so that with Delta S = C Z the loss  L ~ -delta' dS - 1/2 dS' Gamma dS = b'Z + sum lambda_j Z_j^2.
struct DeltaGamma {
    double a = 0.0;               ///< constant term (e.g. -theta * dt)
    std::vector<double> b;        ///< linear coefficients
    std::vector<double> lambda;   ///< quadratic coefficients
    Matrix C;                     ///< Delta S = C Z

    static DeltaGamma from_greeks(std::span<const double> delta, const Matrix& gamma, const Matrix& sigma, double a = 0.0) {
        const std::size_t m = delta.size();
        Matrix L = cholesky(sigma).value();
        Matrix H = L.transpose() * gamma * L;  // L' Gamma L
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j) H(i, j) *= -0.5;
        auto e = symmetric_eigen(H);  // -1/2 L' Gamma L = U Lambda U'
        DeltaGamma dg{a, std::vector<double>(m), e.values, L * e.vectors};
        for (std::size_t j = 0; j < m; ++j) {
            double s = 0;
            for (std::size_t i = 0; i < m; ++i) s += dg.C(i, j) * delta[i];
            dg.b[j] = -s;  // b = -C' delta
        }
        return dg;
    }

    [[nodiscard]] double Q(std::span<const double> z) const noexcept {
        double q = a;
        for (std::size_t j = 0; j < b.size(); ++j) q += b[j] * z[j] + lambda[j] * z[j] * z[j];
        return q;
    }
    /// Cumulant generating function psi(theta) = log E[e^{theta Q}] (9.5), valid for 2 theta lambda_j < 1.
    [[nodiscard]] double psi(double th) const noexcept {
        double s = a * th;
        for (std::size_t j = 0; j < b.size(); ++j) {
            const double d = 1 - 2 * th * lambda[j];
            s += 0.5 * (th * th * b[j] * b[j] / d - std::log(d));
        }
        return s;
    }
    [[nodiscard]] double dpsi(double th) const noexcept {
        double s = a;
        for (std::size_t j = 0; j < b.size(); ++j) {
            const double d = 1 - 2 * th * lambda[j];
            s += th * b[j] * b[j] * (1 - th * lambda[j]) / (d * d) + lambda[j] / d;
        }
        return s;
    }
    /// Largest theta allowed: 2 theta lambda_max < 1.
    [[nodiscard]] double theta_max() const noexcept {
        const double lmax = *std::ranges::max_element(lambda);
        return lmax > 0 ? 0.5 / lmax : 1e6;
    }
    /// theta_x solving psi'(theta) = x by bisection (the twist that centres Q at x, 9.2.2).
    [[nodiscard]] double twist_for(double x) const noexcept {
        double lo = 0.0, hi = theta_max() * (1 - 1e-9);
        if (dpsi(lo) >= x) return 0.0;
        for (int it = 0; it < 200; ++it) {
            const double mid = 0.5 * (lo + hi);
            (dpsi(mid) < x ? lo : hi) = mid;
        }
        return 0.5 * (lo + hi);
    }
};

/// Estimate P(L > x) where loss(Z) is the full-revaluation loss as a function of the primitive
/// normals Z (Delta S = C Z). Under P_theta the Z_j are independent N(theta b_j/(1-2 theta lambda_j),
/// 1/(1-2 theta lambda_j)); each draw is weighted by e^{-theta Q + psi(theta)} (9.10).
/// theta = 0 gives plain Monte Carlo.
template <UniformSource U, class Loss>
[[nodiscard]] Estimate loss_probability_is(const DeltaGamma& dg, double x, double theta, U& u, std::size_t n, Loss&& loss) {
    const std::size_t m = dg.b.size();
    std::vector<double> mean(m), sd(m), z(m);
    for (std::size_t j = 0; j < m; ++j) {
        const double d = 1 - 2 * theta * dg.lambda[j];
        mean[j] = theta * dg.b[j] / d;
        sd[j] = 1 / std::sqrt(d);
    }
    const double psi = dg.psi(theta);
    RunningStats st;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < m; ++j) z[j] = mean[j] + sd[j] * std_normal(u);
        const double w = std::exp(-theta * dg.Q(z) + psi);
        st.add(loss(std::span<const double>(z)) > x ? w : 0.0);
    }
    return st.estimate();
}

// ------------------------------------------------------------------ 9.4 credit risk
/// One-factor Gaussian copula (9.4.2-9.4.3): obligor k defaults iff
///   rho_k Z + sqrt(1 - rho_k^2) eps_k < Phi^{-1}(p_k),   loss = sum_k c_k 1{default_k}.
/// Conditional on Z, defaults are independent with p_k(Z) = Phi((Phi^{-1}(p_k) - rho_k Z)/sqrt(1-rho_k^2)).
struct GaussianCopulaPortfolio {
    std::vector<double> p, rho, exposure;

    /// P(L > x) with the common factor sampled from N(mu, 1) and weighted by exp(-mu Z + mu^2/2):
    /// a negative mu makes bad states of the economy (many defaults) likely -- the first stage of
    /// the Glasserman-Li two-step importance sampling. mu = 0 is plain Monte Carlo.
    template <UniformSource U>
    [[nodiscard]] Estimate loss_probability(double x, double mu, U& u, std::size_t n) const {
        const std::size_t K = p.size();
        std::vector<double> thr(K);
        for (std::size_t k = 0; k < K; ++k) thr[k] = inv_norm(p[k]);
        RunningStats st;
        for (std::size_t i = 0; i < n; ++i) {
            const double Z = mu + std_normal(u);
            const double w = std::exp(-mu * Z + 0.5 * mu * mu);
            double L = 0;
            for (std::size_t k = 0; k < K; ++k)
                if (rho[k] * Z + std::sqrt(1 - rho[k] * rho[k]) * std_normal(u) < thr[k]) L += exposure[k];
            st.add(L > x ? w : 0.0);
        }
        return st.estimate();
    }
};

}  // namespace mc4fe::risk
