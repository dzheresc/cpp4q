// Chapter 5: quasi-Monte Carlo.
//   5.1 van der Corput / radical inverse      5.2.1 Halton            5.2.3 Sobol' (Gray-code, Antonov-Saleev)
//   5.3 rank-1 lattice rules (Korobov)        5.4 randomised QMC: random shift (Cranley-Patterson)
//                                                 and random digital shift, with replication-based error bars
// Points are produced coordinate-by-coordinate into a span<double> in (0,1)^d. Use
// inv_norm() to map to normals; combine with BrownianBridge / PCA so that the first, best
// distributed coordinates drive most of the variance (Section 5.5.2).
#pragma once

#include <bit>
#include <cmath>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "normal.hpp"
#include "rng.hpp"
#include "sobol_direction_numbers.hpp"
#include "stats.hpp"

namespace mc4fe::qmc {

/// psi_b(k): reflect the base-b digits of k about the radix point (5.1.2).
[[nodiscard]] constexpr double radical_inverse(std::uint64_t k, unsigned base) noexcept {
    double inv = 1.0 / base, f = inv, r = 0.0;
    while (k > 0) {
        r += static_cast<double>(k % base) * f;
        k /= base;
        f *= inv;
    }
    return r;
}

[[nodiscard]] inline std::vector<unsigned> first_primes(std::size_t n) {
    std::vector<unsigned> p;
    for (unsigned c = 2; p.size() < n; ++c) {
        bool prime = true;
        for (unsigned q : p) {
            if (q * q > c) break;
            if (c % q == 0) { prime = false; break; }
        }
        if (prime) p.push_back(c);
    }
    return p;
}

/// Halton sequence: coordinate j uses base = j-th prime (5.2.1). Degrades in high dimensions
/// (large bases), which motivates Faure/Sobol' and leaping/scrambling.
class Halton {
public:
    explicit Halton(std::size_t dim, std::uint64_t skip = 1) : bases_{first_primes(dim)}, k_{skip} {}
    [[nodiscard]] std::size_t dim() const noexcept { return bases_.size(); }
    void next(std::span<double> x) {
        for (std::size_t j = 0; j < bases_.size(); ++j) x[j] = radical_inverse(k_, bases_[j]);
        ++k_;
    }

private:
    std::vector<unsigned> bases_;
    std::uint64_t k_;
};

/// Sobol' sequence (5.2.3) with Joe-Kuo direction numbers, up to 1024 dimensions and 2^32 points.
/// Generation uses the Antonov-Saleev Gray-code update x_{n+1} = x_n XOR v_{c(n)}, where c(n) is
/// the index of the rightmost zero bit of n: one XOR per coordinate per point.
/// An optional random digital shift (XOR with a uniform 32-bit word per coordinate) gives an
/// unbiased randomised QMC estimator (5.4).
class Sobol {
public:
    static constexpr unsigned bits = 32;

    explicit Sobol(std::size_t dim, std::uint64_t skip = 0) : d_{dim}, v_(dim * bits), x_(dim, 0), shift_(dim, 0) {
        if (dim == 0 || dim > detail::sobol_max_dim) throw std::invalid_argument("Sobol: dimension out of range");
        for (std::size_t j = 0; j < dim; ++j) init_dimension(j);
        for (std::uint64_t i = 0; i < skip; ++i) advance();
    }
    [[nodiscard]] std::size_t dim() const noexcept { return d_; }

    /// Apply a random digital shift drawn from u (call once per randomisation).
    template <UniformSource U>
    void randomize_digital_shift(U& u) {
        for (auto& s : shift_) s = static_cast<std::uint32_t>(u.next_u01() * 4294967296.0);
    }
    /// Restart the sequence at point 0 (keeps the current shift).
    void reset() {
        n_ = 0;
        std::ranges::fill(x_, 0u);
    }

    /// Write the current point to x and advance.
    void next(std::span<double> x) {
        for (std::size_t j = 0; j < d_; ++j) {
            const std::uint32_t w = x_[j] ^ shift_[j];
            x[j] = w == 0 ? 0x1p-33 : static_cast<double>(w) * 0x1p-32;  // never exactly 0
        }
        advance();
    }
    /// Raw 32-bit integer coordinates of the current point (no shift), for testing.
    [[nodiscard]] std::span<const std::uint32_t> raw() const noexcept { return x_; }

private:
    void init_dimension(std::size_t j) {
        std::uint32_t* v = &v_[j * bits];
        if (j == 0) {
            for (unsigned i = 0; i < bits; ++i) v[i] = 1u << (31 - i);
            return;
        }
        const std::uint32_t poly = detail::sobol_poly[j];
        const unsigned s = static_cast<unsigned>(std::bit_width(poly)) - 1;
        const std::uint32_t a = (poly >> 1) & ((1u << (s - 1)) - 1u);  // inner coefficients a_1..a_{s-1}
        const auto& m = detail::sobol_minit[j];
        for (unsigned i = 0; i < s && i < bits; ++i) v[i] = static_cast<std::uint32_t>(m[i]) << (31 - i);
        for (unsigned i = s; i < bits; ++i) {
            std::uint32_t vi = v[i - s] ^ (v[i - s] >> s);
            for (unsigned k = 1; k < s; ++k)
                if ((a >> (s - 1 - k)) & 1u) vi ^= v[i - k];
            v[i] = vi;
        }
    }
    void advance() {
        const unsigned c = static_cast<unsigned>(std::countr_one(n_));  // rightmost zero bit of n
        if (c >= bits) throw std::out_of_range("Sobol: more than 2^32 points");
        for (std::size_t j = 0; j < d_; ++j) x_[j] ^= v_[j * bits + c];
        ++n_;
    }

    std::size_t d_;
    std::vector<std::uint32_t> v_, x_, shift_;
    std::uint64_t n_{0};
};

/// Rank-1 lattice rule (5.3): x_i = frac(i g / n + Delta) with Korobov generator g = (1, a, a^2, ...) mod n.
/// With a random shift Delta ~ U[0,1)^d (Cranley-Patterson rotation) the estimator is unbiased.
class KorobovLattice {
public:
    KorobovLattice(std::size_t dim, std::uint64_t n, std::uint64_t a) : n_{n}, g_(dim), shift_(dim, 0.0) {
        std::uint64_t gj = 1;
        for (std::size_t j = 0; j < dim; ++j) {
            g_[j] = gj;
            gj = (gj * a) % n;
        }
    }
    [[nodiscard]] std::uint64_t size() const noexcept { return n_; }
    [[nodiscard]] std::size_t dim() const noexcept { return g_.size(); }
    template <UniformSource U>
    void randomize_shift(U& u) {
        for (auto& s : shift_) s = u.next_u01();
    }
    void point(std::uint64_t i, std::span<double> x) const {
        for (std::size_t j = 0; j < g_.size(); ++j) {
            double v = static_cast<double>((i * g_[j]) % n_) / static_cast<double>(n_) + shift_[j];
            v -= std::floor(v);
            x[j] = v == 0.0 ? 0x1p-53 : v;
        }
    }

private:
    std::uint64_t n_;
    std::vector<std::uint64_t> g_;
    std::vector<double> shift_;
};

/// Randomised QMC estimate with Sobol' + random digital shift: m independent randomisations of an
/// n-point set give m i.i.d. unbiased estimates, so the CLT-based error bar is valid (5.4).
/// f maps a point of (0,1)^d to a payoff.
template <UniformSource U, class F>
[[nodiscard]] Estimate rqmc_sobol(U& u, std::size_t dim, std::size_t n, std::size_t m, F&& f) {
    Sobol s(dim);
    std::vector<double> x(dim);
    RunningStats reps;
    for (std::size_t r = 0; r < m; ++r) {
        s.reset();
        s.randomize_digital_shift(u);
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            s.next(x);
            sum += f(std::span<const double>(x));
        }
        reps.add(sum / static_cast<double>(n));
    }
    return reps.estimate();
}

/// Same, with a randomly shifted lattice rule.
template <UniformSource U, class F>
[[nodiscard]] Estimate rqmc_lattice(U& u, KorobovLattice lat, std::size_t m, F&& f) {
    std::vector<double> x(lat.dim());
    RunningStats reps;
    for (std::size_t r = 0; r < m; ++r) {
        lat.randomize_shift(u);
        double sum = 0;
        for (std::uint64_t i = 0; i < lat.size(); ++i) {
            lat.point(i, x);
            sum += f(std::span<const double>(x));
        }
        reps.add(sum / static_cast<double>(lat.size()));
    }
    return reps.estimate();
}

/// Convert a uniform point to normals in place-free fashion.
inline void to_normals(std::span<const double> u, std::span<double> z) {
    for (std::size_t i = 0; i < u.size(); ++i) z[i] = inv_norm(u[i]);
}

}  // namespace mc4fe::qmc
