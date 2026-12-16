// Chapter 7: estimating sensitivities (Greeks) by simulation.
//   7.1 finite differences with common random numbers: bias O(h) forward, O(h^2) central;
//       with CRN the variance is O(1/h) rather than O(1/h^2) for Lipschitz payoffs.
//   7.2 pathwise derivatives: d/dtheta of the discounted payoff along the path (unbiased when the
//       payoff is Lipschitz; fails for digitals -> use LR or smoothing).
//   7.3 likelihood ratio: payoff * d/dtheta log density (works for discontinuous payoffs, larger variance).
// Per-path estimators below are for GBM, where the formulas in Examples 7.2.x / 7.3.x are explicit.
#pragma once

#include <cmath>
#include <span>

#include "paths.hpp"

namespace mc4fe::greeks {

struct Market {
    double S0, K, r, sigma, T;
};

/// One normal Z, terminal S_T = S0 exp((r - sigma^2/2)T + sigma sqrt(T) Z).
[[nodiscard]] inline double terminal(const Market& m, double z) noexcept {
    return gbm_terminal({m.S0, m.r, m.sigma}, m.T, z);
}

// ------------------------------------------------------------------ 7.1 finite differences (CRN)
/// Central difference for delta with common random numbers: [C(S0+h) - C(S0-h)] / 2h on the same Z.
[[nodiscard]] inline double fd_delta_call(const Market& m, double z, double h) noexcept {
    Market up = m, dn = m;
    up.S0 += h;
    dn.S0 -= h;
    const double d = std::exp(-m.r * m.T);
    return d * (std::max(terminal(up, z) - m.K, 0.0) - std::max(terminal(dn, z) - m.K, 0.0)) / (2 * h);
}
/// Central second difference for gamma (CRN). For a kinked payoff the variance still grows like 1/h (Section 7.1).
[[nodiscard]] inline double fd_gamma_call(const Market& m, double z, double h) noexcept {
    Market up = m, dn = m;
    up.S0 += h;
    dn.S0 -= h;
    const double d = std::exp(-m.r * m.T);
    auto c = [&](const Market& mm) { return std::max(terminal(mm, z) - m.K, 0.0); };
    return d * (c(up) - 2 * c(m) + c(dn)) / (h * h);
}

// ------------------------------------------------------------------ 7.2 pathwise
/// Pathwise delta of a European call (Section 7.2.1):  e^{-rT} 1{S_T > K} S_T / S0.
[[nodiscard]] inline double pw_delta_call(const Market& m, double z) noexcept {
    const double s = terminal(m, z);
    return s > m.K ? std::exp(-m.r * m.T) * s / m.S0 : 0.0;
}
/// Pathwise vega (Section 7.2.1): e^{-rT} 1{S_T > K} S_T [log(S_T/S0) - (r + sigma^2/2) T] / sigma.
[[nodiscard]] inline double pw_vega_call(const Market& m, double z) noexcept {
    const double s = terminal(m, z);
    if (s <= m.K) return 0.0;
    return std::exp(-m.r * m.T) * s * (std::log(s / m.S0) - (m.r + 0.5 * m.sigma * m.sigma) * m.T) / m.sigma;
}
/// Pathwise delta of an arithmetic Asian call (Section 7.2.1): e^{-rT} 1{Sbar > K} Sbar / S0.
/// s holds S(t_1..t_m) built by gbm_path.
[[nodiscard]] inline double pw_delta_asian(double S0, double K, double r, double T, std::span<const double> s) noexcept {
    double avg = 0;
    for (double x : s) avg += x;
    avg /= static_cast<double>(s.size());
    return avg > K ? std::exp(-r * T) * avg / S0 : 0.0;
}

// ------------------------------------------------------------------ 7.3 likelihood ratio
/// LR delta (7.34): payoff * Z / (S0 sigma sqrt(T)). Works for any payoff g(S_T).
template <class G>
[[nodiscard]] double lr_delta(const Market& m, double z, G&& payoff) {
    return std::exp(-m.r * m.T) * payoff(terminal(m, z)) * z / (m.S0 * m.sigma * std::sqrt(m.T));
}
/// LR vega (Section 7.3.1): payoff * [(Z^2 - 1)/sigma - Z sqrt(T)].
template <class G>
[[nodiscard]] double lr_vega(const Market& m, double z, G&& payoff) {
    return std::exp(-m.r * m.T) * payoff(terminal(m, z)) * ((z * z - 1) / m.sigma - z * std::sqrt(m.T));
}
/// LR gamma (Section 7.3.3): payoff * [(Z^2 - 1)/(S0^2 sigma^2 T) - Z/(S0^2 sigma sqrt(T))].
template <class G>
[[nodiscard]] double lr_gamma(const Market& m, double z, G&& payoff) {
    const double s2 = m.S0 * m.S0, sT = std::sqrt(m.T);
    return std::exp(-m.r * m.T) * payoff(terminal(m, z)) * ((z * z - 1) / (s2 * m.sigma * m.sigma * m.T) - z / (s2 * m.sigma * sT));
}
/// Mixed LR-pathwise gamma (Section 7.3.4): pathwise delta differentiated by LR,
/// e^{-rT} 1{S_T>K} (S_T/S0^2) (Z/(sigma sqrt T) - 1). Lower variance than pure LR gamma.
[[nodiscard]] inline double lrpw_gamma_call(const Market& m, double z) noexcept {
    const double s = terminal(m, z);
    if (s <= m.K) return 0.0;
    return std::exp(-m.r * m.T) * (s / (m.S0 * m.S0)) * (z / (m.sigma * std::sqrt(m.T)) - 1.0);
}
/// LR delta for a path-dependent payoff on a GBM grid (7.35)-(7.36): only the first increment depends on S0,
/// so the score is Z_1 / (S0 sigma sqrt(t_1)).
[[nodiscard]] inline double lr_delta_path_score(double S0, double sigma, double t1, double z1) noexcept {
    return z1 / (S0 * sigma * std::sqrt(t1));
}

}  // namespace mc4fe::greeks
