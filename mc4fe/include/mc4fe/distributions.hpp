// Chapter 2.2 (general sampling methods) and the non-normal samplers of Chapter 3.
//   * inverse transform: exponential, Poisson (Fig. 3.9), discrete distributions
//   * acceptance-rejection: normal from double exponential (Section 2.2.2)
//   * gamma / chi-square / noncentral chi-square (Section 3.4.2, Fig. 3.5)
//   * inverse Gaussian (Fig. 3.13, Michael-Schucany-Haas) for NIG processes
#pragma once

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

#include "normal.hpp"
#include "rng.hpp"

namespace mc4fe::dist {

/// Exponential(rate) by inversion: X = -log(U)/rate  (Example 2.2.1).
template <UniformSource U>
[[nodiscard]] double exponential(U& u, double rate) {
    return -std::log(u.next_u01()) / rate;
}

/// Poisson(theta) by sequential-search inversion (Fig. 3.9). O(theta) expected work;
/// for large theta switch to a normal approximation or PTRS -- see the book's remarks.
template <UniformSource U>
[[nodiscard]] unsigned poisson(U& u, double theta) {
    if (theta <= 0) return 0;
    if (theta > 500.0) {  // normal approximation with continuity correction keeps the loop bounded
        const double x = std::floor(theta + std::sqrt(theta) * std_normal(u) + 0.5);
        return x < 0 ? 0u : static_cast<unsigned>(x);
    }
    double p = std::exp(-theta), F = p;
    const double v = u.next_u01();
    unsigned n = 0;
    while (v > F) {
        ++n;
        p *= theta / n;
        F += p;
        if (p < 1e-300) break;
    }
    return n;
}

/// Inverse transform for a finite discrete distribution with cumulative probabilities cdf[k].
template <UniformSource U>
[[nodiscard]] std::size_t discrete_inverse(U& u, std::span<const double> cdf) {
    const double v = u.next_u01() * cdf.back();
    return static_cast<std::size_t>(std::ranges::upper_bound(cdf, v) - cdf.begin());
}

/// Acceptance-rejection (Section 2.2.2): sample N(0,1) using the double-exponential proposal
/// g(x) = exp(-|x|)/2 and c = sqrt(2e/pi). Accept with probability f(x)/(c g(x)) = exp(-(|x|-1)^2/2).
template <UniformSource U>
[[nodiscard]] double normal_acceptance_rejection(U& u) {
    for (;;) {
        const double x = -std::log(u.next_u01());  // |X| ~ Exp(1)
        if (u.next_u01() <= std::exp(-0.5 * (x - 1.0) * (x - 1.0))) return u.next_u01() < 0.5 ? -x : x;
    }
}

/// Gamma(shape a, scale 1). The book presents Cheng-Feast (a > 1, Fig. 3.7) and Ahrens-Dieter
/// (a <= 1, Fig. 3.8); we use the later Marsaglia-Tsang squeeze (2000), which is simpler and
/// faster, together with the boost Gamma(a) = Gamma(a+1) * U^{1/a} for a < 1.
template <UniformSource U>
[[nodiscard]] double gamma(U& u, double a) {
    if (a < 1.0) return gamma(u, a + 1.0) * std::pow(u.next_u01(), 1.0 / a);
    const double d = a - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do {
            x = std_normal(u);
            v = 1.0 + c * x;
        } while (v <= 0.0);
        v = v * v * v;
        const double w = u.next_u01();
        if (w < 1.0 - 0.0331 * x * x * x * x) return d * v;
        if (std::log(w) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
    }
}

/// Chi-square with nu (possibly fractional) degrees of freedom: chi2_nu = 2 Gamma(nu/2).
template <UniformSource U>
[[nodiscard]] double chi_square(U& u, double nu) {
    return 2.0 * gamma(u, 0.5 * nu);
}

/// Noncentral chi-square chi'^2_nu(lambda) (Section 3.4.1):
///   nu > 1 :  (Z + sqrt(lambda))^2 + chi2_{nu-1}
///   nu <= 1:  chi2_{nu + 2N},  N ~ Poisson(lambda/2)
template <UniformSource U>
[[nodiscard]] double noncentral_chi_square(U& u, double nu, double lambda) {
    if (nu > 1.0) {
        const double z = std_normal(u) + std::sqrt(lambda);
        return z * z + chi_square(u, nu - 1.0);
    }
    const unsigned n = poisson(u, 0.5 * lambda);
    return chi_square(u, nu + 2.0 * n);
}

/// Inverse Gaussian IG(mu, lambda) with mean mu and shape lambda (Fig. 3.13).
template <UniformSource U>
[[nodiscard]] double inverse_gaussian(U& u, double mu, double lambda) {
    const double z = std_normal(u);
    const double y = z * z;
    const double x = mu + mu * mu * y / (2.0 * lambda) - mu / (2.0 * lambda) * std::sqrt(4.0 * mu * lambda * y + mu * mu * y * y);
    return (u.next_u01() <= mu / (mu + x)) ? x : mu * mu / x;
}

}  // namespace mc4fe::dist
