// Section 3.7: LIBOR market model under the spot measure.
// Tenor 0 = T_0 < T_1 < ... < T_{M+1}, accruals delta_n = T_{n+1} - T_n, forward L_n accrues over
// [T_n, T_{n+1}]. Dynamics (3.108)-(3.112) with d-factor vol vectors sigma_n:
//   dL_n / L_n = mu_n dt + sigma_n . dW,   mu_n(t) = sum_{j=eta(t)}^{n} delta_j L_j sigma_j . sigma_n / (1 + delta_j L_j)
// Numeraire B*(T_k) = prod_{j<k} (1 + delta_j L_j(T_j)); deflated payoffs are martingales.
// We use the log-Euler scheme (3.120), which keeps rates positive and is exact for the
// (driftless) last rate in a one-period step.
#pragma once

#include <cassert>
#include <cmath>
#include <span>
#include <vector>

#include "linalg.hpp"

namespace mc4fe {

class LiborMarketModel {
public:
    /// tenor: T_0 = 0, ..., T_{M+1} (size M+2);  L0: initial forwards L_0(0)..L_M(0) (size M+1);
    /// vols: (M+1) x d matrix of factor loadings sigma_n (row n). Row 0 is unused (L_0 fixes at 0).
    LiborMarketModel(std::vector<double> tenor, std::vector<double> L0, Matrix vols)
        : T_{std::move(tenor)}, L0_{std::move(L0)}, sig_{std::move(vols)} {
        assert(T_.size() == L0_.size() + 1 && sig_.rows() == L0_.size());
        delta_.resize(L0_.size());
        for (std::size_t n = 0; n < delta_.size(); ++n) delta_[n] = T_[n + 1] - T_[n];
    }
    [[nodiscard]] std::size_t num_rates() const noexcept { return L0_.size(); }  ///< M+1
    [[nodiscard]] std::size_t factors() const noexcept { return sig_.cols(); }
    [[nodiscard]] double delta(std::size_t n) const noexcept { return delta_[n]; }
    [[nodiscard]] double tenor(std::size_t i) const noexcept { return T_[i]; }
    /// normals needed per path: d per tenor step for M steps
    [[nodiscard]] std::size_t normals_per_path() const noexcept { return (num_rates() - 1) * factors(); }

    /// Simulate on the tenor dates. Output L(i, n) = L_n(T_i) for n >= i (row i is the curve at T_i).
    void simulate(std::span<const double> z, Matrix& L) const {
        const std::size_t N = num_rates(), d = factors();
        if (L.rows() != N || L.cols() != N) L = Matrix(N, N);
        std::vector<double> cur(L0_), drift_acc(d);
        for (std::size_t n = 0; n < N; ++n) L(0, n) = cur[n];
        for (std::size_t i = 0; i + 1 < N; ++i) {  // step T_i -> T_{i+1}
            const double h = delta_[i], sq = std::sqrt(h);
            const auto zi = z.subspan(i * d, d);
            std::ranges::fill(drift_acc, 0.0);
            // Forward rates still alive after T_i are n = i+1..M; drift sum starts at eta = i+1.
            for (std::size_t n = i + 1; n < N; ++n) {
                const double w = delta_[n] * cur[n] / (1.0 + delta_[n] * cur[n]);
                double mu = 0.0, var = 0.0, shock = 0.0;
                for (std::size_t k = 0; k < d; ++k) {
                    drift_acc[k] += w * sig_(n, k);  // sum_{j=i+1}^{n} w_j sigma_j
                    mu += drift_acc[k] * sig_(n, k);
                    var += sig_(n, k) * sig_(n, k);
                    shock += sig_(n, k) * zi[k];
                }
                cur[n] *= std::exp((mu - 0.5 * var) * h + sq * shock);
            }
            for (std::size_t n = i + 1; n < N; ++n) L(i + 1, n) = cur[n];
        }
    }

    /// Spot numeraire B*(T_k) = prod_{j=0}^{k-1} (1 + delta_j L_j(T_j)) along a simulated path.
    [[nodiscard]] double numeraire(const Matrix& L, std::size_t k) const noexcept {
        double b = 1.0;
        for (std::size_t j = 0; j < k; ++j) b *= 1.0 + delta_[j] * L(j, j);
        return b;
    }
    /// Initial discount bond B(0, T_k) = prod_{j<k} 1/(1 + delta_j L_j(0)).
    [[nodiscard]] double bond0(std::size_t k) const noexcept {
        double b = 1.0;
        for (std::size_t j = 0; j < k; ++j) b /= 1.0 + delta_[j] * L0_[j];
        return b;
    }
    /// Deflated caplet payoff on L_n: delta_n (L_n(T_n) - K)^+ / B*(T_{n+1}). Its mean is the price.
    [[nodiscard]] double deflated_caplet(const Matrix& L, std::size_t n, double K) const noexcept {
        return delta_[n] * std::max(L(n, n) - K, 0.0) / numeraire(L, n + 1);
    }

private:
    std::vector<double> T_, L0_, delta_;
    Matrix sig_;
};

}  // namespace mc4fe
