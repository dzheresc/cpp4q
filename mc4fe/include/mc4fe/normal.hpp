// Chapter 2.3: normal random variables and vectors.
//   * norm_pdf / norm_cdf, Hastings' fast cdf approximation (Fig. 2.14)
//   * inv_norm_bsm: Beasley-Springer-Moro inverse cdf (Figs. 2.12-2.13), optional Newton polish
//   * Box-Muller (Fig. 2.10) and Marsaglia polar (Fig. 2.11) generators
//   * multivariate normal X = mu + A Z with A A^T = Sigma (Cholesky or PCA)
#pragma once

#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <vector>

#include "linalg.hpp"
#include "rng.hpp"

namespace mc4fe {

inline constexpr double inv_sqrt_2pi = 0.398942280401432677939946059934;

[[nodiscard]] inline double norm_pdf(double x) noexcept { return inv_sqrt_2pi * std::exp(-0.5 * x * x); }

/// Phi(x) via the complementary error function (accurate to ~1e-16 relative).
[[nodiscard]] inline double norm_cdf(double x) noexcept { return 0.5 * std::erfc(-x * std::numbers::sqrt2 / 2.0); }

/// Hastings' approximation from Abramowitz & Stegun 26.2.17 (Fig. 2.14), |error| < 7.5e-8.
[[nodiscard]] inline double norm_cdf_hastings(double x) noexcept {
    constexpr double b1 = 0.319381530, b2 = -0.356563782, b3 = 1.781477937, b4 = -1.821255978, b5 = 1.330274429,
                     p = 0.2316419;
    const double ax = std::abs(x);
    const double t = 1.0 / (1.0 + p * ax);
    const double y = 1.0 - norm_pdf(ax) * t * (b1 + t * (b2 + t * (b3 + t * (b4 + t * b5))));
    return x >= 0 ? y : 1.0 - y;
}

/// Beasley-Springer-Moro approximation to Phi^{-1}(u) (Fig. 2.13): max abs error ~3e-9 on
/// [Phi(-7), Phi(7)]. Rational approx in the centre, Chebyshev in log(-log) in the tails.
[[nodiscard]] inline double inv_norm_bsm(double u) noexcept {
    constexpr double a0 = 2.50662823884, a1 = -18.61500062529, a2 = 41.39119773534, a3 = -25.44106049637;
    constexpr double b0 = -8.47351093090, b1 = 23.08336743743, b2 = -21.06224101826, b3 = 3.13082909833;
    constexpr double c0 = 0.3374754822726147, c1 = 0.9761690190917186, c2 = 0.1607979714918209,
                     c3 = 0.0276438810333863, c4 = 0.0038405729373609, c5 = 0.0003951896511919,
                     c6 = 0.0000321767881768, c7 = 0.0000002888167364, c8 = 0.0000003960315187;
    const double y = u - 0.5;
    if (std::abs(y) < 0.42) {
        const double r = y * y;
        return y * (((a3 * r + a2) * r + a1) * r + a0) / ((((b3 * r + b2) * r + b1) * r + b0) * r + 1.0);
    }
    double r = (y > 0) ? 1.0 - u : u;
    r = std::log(-std::log(r));
    double x = c0 + r * (c1 + r * (c2 + r * (c3 + r * (c4 + r * (c5 + r * (c6 + r * (c7 + r * c8)))))));
    return y < 0 ? -x : x;
}

/// BSM followed by one Newton step x <- x - (Phi(x) - u)/phi(x): error ~1e-15 (Section 2.3.2).
[[nodiscard]] inline double inv_norm(double u) noexcept {
    const double x = inv_norm_bsm(u);
    return x - (norm_cdf(x) - u) / norm_pdf(x);
}

/// Normal sampling methods. Inverse transform is the one to use with stratification, LHS and QMC,
/// because it is monotone and consumes exactly one uniform per normal.
enum class NormalMethod { Inverse, BoxMuller, MarsagliaPolar };

template <UniformSource U, NormalMethod M = NormalMethod::Inverse>
class NormalGenerator {
public:
    explicit NormalGenerator(U& u) : u_{&u} {}

    double operator()() {
        if constexpr (M == NormalMethod::Inverse) {
            return inv_norm(u_->next_u01());
        } else if constexpr (M == NormalMethod::BoxMuller) {
            // Fig. 2.10:  R = -2 log U1,  V = 2 pi U2,  Z1 = sqrt(R) cos V,  Z2 = sqrt(R) sin V
            if (cached_) return *std::exchange(cached_, std::nullopt);
            const double r = std::sqrt(-2.0 * std::log(u_->next_u01()));
            const double v = 2.0 * std::numbers::pi * u_->next_u01();
            cached_ = r * std::sin(v);
            return r * std::cos(v);
        } else {
            // Fig. 2.11: sample uniformly in the unit disc by acceptance-rejection, avoiding sin/cos.
            if (cached_) return *std::exchange(cached_, std::nullopt);
            double v1, v2, x;
            do {
                v1 = 2.0 * u_->next_u01() - 1.0;
                v2 = 2.0 * u_->next_u01() - 1.0;
                x = v1 * v1 + v2 * v2;
            } while (x >= 1.0 || x == 0.0);
            const double y = std::sqrt(-2.0 * std::log(x) / x);
            cached_ = v2 * y;
            return v1 * y;
        }
    }
    void fill(std::span<double> z) {
        for (auto& x : z) x = (*this)();
    }

private:
    U* u_;
    std::optional<double> cached_;
};

/// Convenience: one standard normal from any uniform source by inversion.
template <UniformSource U>
[[nodiscard]] double std_normal(U& u) {
    return inv_norm(u.next_u01());
}
template <UniformSource U>
void fill_normals(U& u, std::span<double> z) {
    for (auto& x : z) x = inv_norm(u.next_u01());
}

/// Factor A with A A^T = Sigma from principal components (Section 2.3.3):
/// A = [sqrt(l1) v1, ..., sqrt(ld) vd]. The first k columns give the best rank-k approximation,
/// which is why PCA is valuable in QMC (Section 5.5.2).
[[nodiscard]] inline Matrix pca_factor(const Matrix& sigma) {
    auto e = symmetric_eigen(sigma);
    const std::size_t d = sigma.rows();
    Matrix A(d, d);
    for (std::size_t k = 0; k < d; ++k) {
        const double s = std::sqrt(std::max(e.values[k], 0.0));
        for (std::size_t i = 0; i < d; ++i) A(i, k) = e.vectors(i, k) * s;
    }
    return A;
}

/// X = mu + A Z  ~  N(mu, A A^T).
inline void mvn_transform(const Matrix& A, std::span<const double> mu, std::span<const double> z, std::span<double> x) {
    A.multiply(z, x);
    for (std::size_t i = 0; i < x.size(); ++i) x[i] += mu.empty() ? 0.0 : mu[i];
}

}  // namespace mc4fe
