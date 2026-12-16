// Chapter 4: variance reduction techniques.
//   4.1 control variates          4.2 antithetic variates      4.3 stratified sampling
//   4.4 Latin hypercube sampling   4.5 moment matching           4.6 importance sampling
// Each helper is generic over a payoff functor taking a span of N(0,1) inputs, so it composes
// with any path builder from paths.hpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <span>
#include <vector>

#include "normal.hpp"
#include "rng.hpp"
#include "stats.hpp"

namespace mc4fe::vr {

/// Payoff of a vector of standard normals.
template <class F>
concept NormalPayoff = std::invocable<F&, std::span<const double>> &&
                       std::convertible_to<std::invoke_result_t<F&, std::span<const double>>, double>;

/// Plain Monte Carlo (Section 1.1): mean of f(Z) over n i.i.d. draws.
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate plain(U& u, std::size_t dim, std::size_t n, F&& f) {
    std::vector<double> z(dim);
    RunningStats s;
    for (std::size_t i = 0; i < n; ++i) {
        fill_normals(u, z);
        s.add(f(std::span<const double>(z)));
    }
    return s.estimate();
}

// ----------------------------------------------------------------------- 4.1 control variates
/// Y(b) = Y - b (X - E[X]) with the variance-minimising b* = Cov[X,Y]/Var[X] (4.3) estimated
/// from the same sample (4.5). Variance falls by the factor (1 - rho_XY^2) (4.6).
struct ControlVariateResult {
    Estimate estimate;
    double b;       ///< fitted coefficient
    double rho2;    ///< squared sample correlation: the fraction of variance removed
};
/// pairs (y_i, x_i): target and control sample values; ex = known E[X].
[[nodiscard]] inline ControlVariateResult control_variate(std::span<const double> y, std::span<const double> x, double ex) {
    RunningCovariance cxy, cyy;
    for (std::size_t i = 0; i < y.size(); ++i) {
        cxy.add(x[i], y[i]);
        cyy.add(y[i], y[i]);
    }
    const double b = cxy.var_x() > 0 ? cxy.cov() / cxy.var_x() : 0.0;
    RunningStats s;
    for (std::size_t i = 0; i < y.size(); ++i) s.add(y[i] - b * (x[i] - ex));
    const double rho2 = (cxy.var_x() > 0 && cyy.var_x() > 0) ? cxy.cov() * cxy.cov() / (cxy.var_x() * cyy.var_x()) : 0.0;
    return {s.estimate(), b, rho2};
}

// ----------------------------------------------------------------------- 4.2 antithetic variates
/// Average f(Z) and f(-Z) (4.17). Effective when f is monotone in Z. Each "pair" is one
/// observation, so the standard error is computed correctly from pair averages.
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate antithetic(U& u, std::size_t dim, std::size_t n_pairs, F&& f) {
    std::vector<double> z(dim), zm(dim);
    RunningStats s;
    for (std::size_t i = 0; i < n_pairs; ++i) {
        fill_normals(u, z);
        std::ranges::transform(z, zm.begin(), std::negate{});
        s.add(0.5 * (f(std::span<const double>(z)) + f(std::span<const double>(zm))));
    }
    return s.estimate();
}

// ----------------------------------------------------------------------- 4.3 stratified sampling
/// Proportional stratified sampling of one coordinate: stratum k of K covers ((k-1)/K, k/K]
/// in probability, V = (k - 1 + U)/K, Z_1 = Phi^{-1}(V). Remaining coordinates are i.i.d.
/// (Example 4.3.1). With `replications` independent repetitions we get an honest std error
/// (Section 4.3.1, "Output Analysis").
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate stratified_first_coordinate(U& u, std::size_t dim, std::size_t strata, std::size_t replications, F&& f) {
    std::vector<double> z(dim);
    RunningStats reps;
    for (std::size_t r = 0; r < replications; ++r) {
        double sum = 0.0;
        for (std::size_t k = 0; k < strata; ++k) {
            z[0] = inv_norm((static_cast<double>(k) + u.next_u01()) / static_cast<double>(strata));
            for (std::size_t j = 1; j < dim; ++j) z[j] = std_normal(u);
            sum += f(std::span<const double>(z));
        }
        reps.add(sum / static_cast<double>(strata));
    }
    return reps.estimate();
}

/// Stratify the terminal value of a Brownian path along direction v (|v| = 1) -- the
/// "stratifying a linear projection" idea of Section 4.3.2: X = v'Z is stratified, and the
/// rest of Z is sampled from its conditional law Z | v'Z = x  ~  N(v x, I - v v').
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate stratified_projection(U& u, std::span<const double> v, std::size_t strata, std::size_t replications, F&& f) {
    const std::size_t d = v.size();
    std::vector<double> z(d), e(d);
    RunningStats reps;
    for (std::size_t r = 0; r < replications; ++r) {
        double sum = 0.0;
        for (std::size_t k = 0; k < strata; ++k) {
            const double x = inv_norm((static_cast<double>(k) + u.next_u01()) / static_cast<double>(strata));
            fill_normals(u, e);
            const double ve = std::inner_product(v.begin(), v.end(), e.begin(), 0.0);
            for (std::size_t j = 0; j < d; ++j) z[j] = v[j] * x + (e[j] - v[j] * ve);  // v x + (I - v v') e
            sum += f(std::span<const double>(z));
        }
        reps.add(sum / static_cast<double>(strata));
    }
    return reps.estimate();
}

// ----------------------------------------------------------------------- 4.4 Latin hypercube
/// Fill `out` (n x d, row-major) with a Latin hypercube sample of N(0,1)^d (4.36):
/// V_i^(j) = (pi_j(i) - 1 + U_i^(j)) / n with independent random permutations pi_j.
template <UniformSource U>
void latin_hypercube_normals(U& u, std::size_t n, std::size_t d, std::vector<double>& out) {
    out.resize(n * d);
    std::vector<std::size_t> perm(n);
    for (std::size_t j = 0; j < d; ++j) {
        std::iota(perm.begin(), perm.end(), 0);
        for (std::size_t i = n - 1; i > 0; --i) {  // Fisher-Yates with our own uniform source
            const auto k = static_cast<std::size_t>(u.next_u01() * static_cast<double>(i + 1));
            std::swap(perm[i], perm[std::min(k, i)]);
        }
        for (std::size_t i = 0; i < n; ++i)
            out[i * d + j] = inv_norm((static_cast<double>(perm[i]) + u.next_u01()) / static_cast<double>(n));
    }
}
/// LHS estimator with independent replications for the standard error.
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate latin_hypercube(U& u, std::size_t dim, std::size_t n, std::size_t replications, F&& f) {
    std::vector<double> pts;
    RunningStats reps;
    for (std::size_t r = 0; r < replications; ++r) {
        latin_hypercube_normals(u, n, dim, pts);
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) sum += f(std::span<const double>(pts.data() + i * dim, dim));
        reps.add(sum / static_cast<double>(n));
    }
    return reps.estimate();
}

// ----------------------------------------------------------------------- 4.5 moment matching
/// Rescale a batch of normals (n x d) so each coordinate has sample mean 0 and variance 1 (4.39).
/// Introduces a small bias; use batches + replications for error estimates.
inline void moment_match(std::vector<double>& z, std::size_t n, std::size_t d) {
    for (std::size_t j = 0; j < d; ++j) {
        double m = 0, v = 0;
        for (std::size_t i = 0; i < n; ++i) m += z[i * d + j];
        m /= static_cast<double>(n);
        for (std::size_t i = 0; i < n; ++i) v += (z[i * d + j] - m) * (z[i * d + j] - m);
        const double s = std::sqrt(v / static_cast<double>(n - 1));
        for (std::size_t i = 0; i < n; ++i) z[i * d + j] = (z[i * d + j] - m) / s;
    }
}

// ----------------------------------------------------------------------- 4.6 importance sampling
/// Mean-shift importance sampling for Gaussian inputs (Section 4.6.1, 4.6.2):
/// sample Z ~ N(mu, I) and weight by the likelihood ratio
///   phi(Z)/phi(Z - mu) = exp(-mu'Z + |mu|^2 / 2).
/// Choosing mu along the "most likely path" to the payoff region (4.89-4.92) gives large
/// variance reductions for out-of-the-money and rare-event payoffs.
template <UniformSource U, NormalPayoff F>
[[nodiscard]] Estimate importance_mean_shift(U& u, std::span<const double> mu, std::size_t n, F&& f) {
    const std::size_t d = mu.size();
    const double half_mu2 = 0.5 * std::inner_product(mu.begin(), mu.end(), mu.begin(), 0.0);
    std::vector<double> z(d);
    RunningStats s;
    for (std::size_t i = 0; i < n; ++i) {
        double dot = 0;
        for (std::size_t j = 0; j < d; ++j) {
            z[j] = mu[j] + std_normal(u);
            dot += mu[j] * z[j];
        }
        s.add(f(std::span<const double>(z)) * std::exp(-dot + half_mu2));
    }
    return s.estimate();
}

}  // namespace mc4fe::vr
