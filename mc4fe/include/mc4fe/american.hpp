// Chapter 8: pricing American (Bermudan) options by simulation.
//   8.3 random tree (Broadie-Glasserman): high and low estimators that bracket the price
//   8.6 regression (Longstaff-Schwartz): C_i(x) ~ beta_i' psi(x) (8.46)-(8.48) fitted backwards
//   8.7 duality (Haugh-Kogan, Rogers; Andersen-Broadie): upper bound E[max_k (h_k - M_k)]
// Exercise opportunities are t_1 < ... < t_m; payoffs are deflated by e^{-r t}.
// A CRR binomial tree is included only as a reference value for tests.
#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <span>
#include <vector>

#include "linalg.hpp"
#include "paths.hpp"
#include "stats.hpp"

namespace mc4fe::american {

struct BermudanPut {
    double S0, K, r, sigma, T;
    std::size_t exercise_dates;  ///< m equally spaced dates T/m, 2T/m, ..., T
    [[nodiscard]] double dt() const noexcept { return T / static_cast<double>(exercise_dates); }
    [[nodiscard]] double payoff(double s) const noexcept { return std::max(K - s, 0.0); }
    /// one GBM step of length dt from s with normal z
    [[nodiscard]] double step(double s, double z) const noexcept {
        const double h = dt();
        return s * std::exp((r - 0.5 * sigma * sigma) * h + sigma * std::sqrt(h) * z);
    }
};

// ------------------------------------------------------------------ reference: binomial tree
/// Cox-Ross-Rubinstein tree with early exercise allowed only on the Bermudan dates
/// (every n/m tree steps); with exercise_dates == steps it prices the American put.
[[nodiscard]] inline double binomial_bermudan_put(const BermudanPut& o, std::size_t steps_per_date = 500) {
    const std::size_t n = o.exercise_dates * steps_per_date;
    const double h = o.T / static_cast<double>(n), u = std::exp(o.sigma * std::sqrt(h)), d = 1 / u;
    const double p = (std::exp(o.r * h) - d) / (u - d), disc = std::exp(-o.r * h);
    std::vector<double> v(n + 1);
    for (std::size_t j = 0; j <= n; ++j) v[j] = o.payoff(o.S0 * std::pow(u, static_cast<double>(2 * j) - static_cast<double>(n)));
    for (std::size_t i = n; i-- > 0;) {
        const bool can_exercise = (i > 0) && (i % steps_per_date == 0);
        for (std::size_t j = 0; j <= i; ++j) {
            v[j] = disc * (p * v[j + 1] + (1 - p) * v[j]);
            if (can_exercise) v[j] = std::max(v[j], o.payoff(o.S0 * std::pow(u, static_cast<double>(2 * j) - static_cast<double>(i))));
        }
    }
    return v[0];
}

// ------------------------------------------------------------------ 8.6 Longstaff-Schwartz
/// Basis psi(x) = (1, x, x^2, ..., x^degree) with x = S/K (scaling keeps X'X well conditioned).
struct PolyBasis {
    std::size_t degree = 3;
    [[nodiscard]] std::size_t size() const noexcept { return degree + 1; }
    void operator()(double s, double K, std::span<double> psi) const noexcept {
        const double x = s / K;
        double p = 1.0;
        for (std::size_t k = 0; k <= degree; ++k, p *= x) psi[k] = p;
    }
};

struct LsmPolicy {
    std::vector<std::vector<double>> beta;  ///< beta[i] for exercise date i = 1..m-1 (index i-1)
    PolyBasis basis;
};

/// Fit the LSM exercise policy on n training paths (Longstaff-Schwartz: regress realised
/// discounted cash flows on in-the-money paths only, then update cash flows backwards).
template <UniformSource U>
[[nodiscard]] LsmPolicy lsm_fit(const BermudanPut& o, U& u, std::size_t n, PolyBasis basis = {}) {
    const std::size_t m = o.exercise_dates;
    std::vector<double> S(n * m);  // S[j*m + i] = S_j(t_{i+1})
    for (std::size_t j = 0; j < n; ++j) {
        double s = o.S0;
        for (std::size_t i = 0; i < m; ++i) S[j * m + i] = s = o.step(s, std_normal(u));
    }
    const double disc = std::exp(-o.r * o.dt());
    std::vector<double> cash(n);  // value at current date of following the policy from there
    for (std::size_t j = 0; j < n; ++j) cash[j] = o.payoff(S[j * m + m - 1]);
    LsmPolicy pol{std::vector<std::vector<double>>(m > 0 ? m - 1 : 0), basis};
    std::vector<double> psi(basis.size());
    for (std::size_t i = m - 1; i-- > 0;) {  // dates t_{m-1} .. t_1
        for (auto& c : cash) c *= disc;
        LeastSquares ls(basis.size());
        for (std::size_t j = 0; j < n; ++j) {
            const double s = S[j * m + i];
            if (o.payoff(s) <= 0) continue;
            basis(s, o.K, psi);
            ls.add(psi, cash[j]);
        }
        pol.beta[i] = ls.count() > basis.size() ? ls.solve() : std::vector<double>(basis.size(), 0.0);
        for (std::size_t j = 0; j < n; ++j) {
            const double s = S[j * m + i], h = o.payoff(s);
            if (h <= 0) continue;
            basis(s, o.K, psi);
            double c = 0;
            for (std::size_t k = 0; k < psi.size(); ++k) c += pol.beta[i][k] * psi[k];
            if (h >= c) cash[j] = h;
        }
    }
    return pol;
}

/// Estimated continuation value at date index i (0-based, i < m-1).
[[nodiscard]] inline double lsm_continuation(const LsmPolicy& p, std::size_t i, double s, double K) {
    std::vector<double> psi(p.basis.size());
    p.basis(s, K, psi);
    double c = 0;
    for (std::size_t k = 0; k < psi.size(); ++k) c += p.beta[i][k] * psi[k];
    return c;
}
[[nodiscard]] inline bool lsm_exercise(const LsmPolicy& p, const BermudanPut& o, std::size_t i, double s) {
    const double h = o.payoff(s);
    if (h <= 0) return false;
    if (i + 1 == o.exercise_dates) return true;
    return h >= lsm_continuation(p, i, s, o.K);
}

/// Deflated payoff of following the policy from date index `from` (state s at t_from, or S0 if from == npos).
template <UniformSource U>
[[nodiscard]] double lsm_follow(const LsmPolicy& p, const BermudanPut& o, U& u, std::size_t first_date, double s) {
    for (std::size_t i = first_date; i < o.exercise_dates; ++i) {
        s = o.step(s, std_normal(u));
        if (lsm_exercise(p, o, i, s)) return std::exp(-o.r * o.dt() * static_cast<double>(i + 1)) * o.payoff(s);
    }
    return 0.0;
}

/// Low-biased price: apply a fitted policy to fresh independent paths (any policy is sub-optimal).
template <UniformSource U>
[[nodiscard]] Estimate lsm_price(const LsmPolicy& p, const BermudanPut& o, U& u, std::size_t n) {
    RunningStats st;
    for (std::size_t j = 0; j < n; ++j) st.add(lsm_follow(p, o, u, 0, o.S0));
    return st.estimate();
}

// ------------------------------------------------------------------ 8.7 duality upper bound
/// Andersen-Broadie primal-dual upper bound. On each outer path build the martingale
///   M_k = sum_{l<=k} (V_l - C_{l-1}),  V_l = h_l if the policy exercises at l else C_l,
/// where C_l = E_l[deflated payoff of the policy from l+1] is estimated with `inner` sub-paths.
/// Upper bound = E[ max_k (h_k - M_k) ] (Section 8.7). Noise in the inner estimates C_l only biases
/// it upwards, by roughly sd(payoff)/sqrt(inner) * sqrt(2 log m): use inner >= several hundred.
template <UniformSource U>
[[nodiscard]] Estimate duality_upper(const LsmPolicy& p, const BermudanPut& o, U& u, std::size_t outer, std::size_t inner) {
    const std::size_t m = o.exercise_dates;
    RunningStats st;
    auto cont = [&](std::size_t date_idx_next, double s) {  // E[ policy payoff from date index date_idx_next | S = s ]
        if (date_idx_next >= m) return 0.0;
        double sum = 0;
        for (std::size_t k = 0; k < inner; ++k) sum += lsm_follow(p, o, u, date_idx_next, s);
        return sum / static_cast<double>(inner);
    };
    // C_0 is the same for every outer path: estimate it once, accurately, instead of per path.
    const double C0 = lsm_price(p, o, u, std::max<std::size_t>(100 * inner, 20'000)).mean;
    for (std::size_t j = 0; j < outer; ++j) {
        double s = o.S0;
        double C_prev = C0;
        double M = 0.0, best = 0.0;  // at t=0 exercise is not allowed: max starts from 0 (h_0 - M_0 excluded)
        for (std::size_t i = 0; i < m; ++i) {
            s = o.step(s, std_normal(u));
            const double h = std::exp(-o.r * o.dt() * static_cast<double>(i + 1)) * o.payoff(s);
            const double C = (i + 1 < m) ? cont(i + 1, s) : 0.0;
            const double V = lsm_exercise(p, o, i, s) ? h : C;
            M += V - C_prev;
            best = std::max(best, h - M);
            C_prev = C;
        }
        st.add(best);
    }
    return st.estimate();
}

// ------------------------------------------------------------------ 8.3 random tree
struct TreeEstimate {
    double high, low;
};

/// Broadie-Glasserman random tree with branching b (8.3). From each node, b independent
/// successors. High estimator (8.3.1): max(h, mean of children) -- biased high by Jensen.
/// Low estimator (8.3.2): for each k, use the other b-1 children to decide, child k to value.
/// Work is O(b^m): keep m small (<= 4-5).
template <UniformSource U>
[[nodiscard]] TreeEstimate random_tree(const BermudanPut& o, U& u, std::size_t b) {
    const std::size_t m = o.exercise_dates;
    const double disc = std::exp(-o.r * o.dt());
    // recursion over depth i: node at date index i (i = -1 for root) with state s
    std::function<TreeEstimate(long, double)> node = [&](long i, double s) -> TreeEstimate {
        const double h = i >= 0 ? o.payoff(s) : 0.0;
        if (i + 1 == static_cast<long>(m)) return {h, h};
        std::vector<TreeEstimate> kids(b);
        double sum_hi = 0, sum_lo = 0;
        for (auto& k : kids) {
            k = node(i + 1, o.step(s, std_normal(u)));
            sum_hi += k.high;
            sum_lo += k.low;
        }
        const double hi = std::max(h, disc * sum_hi / static_cast<double>(b));
        double lo = 0;
        for (const auto& k : kids) {
            const double others = disc * (sum_lo - k.low) / static_cast<double>(b - 1);
            lo += (i >= 0 && h >= others) ? h : disc * k.low;
        }
        return {hi, lo / static_cast<double>(b)};
    };
    return node(-1, o.S0);
}

}  // namespace mc4fe::american
