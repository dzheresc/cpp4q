// Chapter 2.1: uniform random number generators.
//   * Lcg<a, m>      : multiplicative LCG x_{i+1} = a x_i mod m with Schrage's trick (Fig. 2.1).
//   * Mrg32k3a       : L'Ecuyer's combined multiple-recursive generator (Fig. 2.4), with
//                      O(log n) skip-ahead via matrix powers -> independent parallel streams.
//   * StdUniform<G>  : adaptor turning any std::uniform_random_bit_generator into a U(0,1) source.
// Every source exposes  double next_u01()  returning a value strictly inside (0,1), which is
// what the inverse transform (Section 2.2.1) needs.
#pragma once

#include <array>
#include <bit>
#include <concepts>
#include <cstdint>
#include <random>

namespace mc4fe {

/// Anything that yields uniforms on the open interval (0,1).
template <class G>
concept UniformSource = requires(G& g) {
    { g.next_u01() } -> std::convertible_to<double>;
};

// ---------------------------------------------------------------------------------------------
/// Multiplicative congruential generator  x_{i+1} = a x_i mod m,  u_i = x_i / m  (Section 2.1.2).
/// Default: Lewis-Goodman-Miller "minimal standard" a = 16807, m = 2^31 - 1.
/// Implemented with Schrage's factorisation m = a q + r (Section 2.1.3) so that a*x never
/// overflows 32-bit signed arithmetic -- kept for fidelity to the book, not for speed.
template <std::int32_t A = 16807, std::int32_t M = 2147483647>
class Lcg {
    static constexpr std::int32_t q = M / A;
    static constexpr std::int32_t r = M % A;
    static constexpr bool use_schrage = r < q;  // Schrage's method requires m mod a < m / a

public:
    explicit constexpr Lcg(std::int32_t seed = 1) noexcept : x_{seed % M == 0 ? 1 : seed % M} {}

    constexpr std::int32_t next() noexcept {
        if constexpr (use_schrage) {
            const std::int32_t k = x_ / q;
            x_ = A * (x_ - k * q) - k * r;  // = a*x mod m, possibly negative
            if (x_ < 0) x_ += M;
        } else {
            x_ = static_cast<std::int32_t>((static_cast<std::int64_t>(A) * x_) % M);
        }
        return x_;
    }
    constexpr double next_u01() noexcept { return static_cast<double>(next()) / M; }
    [[nodiscard]] constexpr std::int32_t state() const noexcept { return x_; }

private:
    std::int32_t x_;
};

// ---------------------------------------------------------------------------------------------
/// MRG32k3a (L'Ecuyer 1999). Two order-3 recursions
///   x_{1,n} = (1403580 x_{1,n-2} - 810728 x_{1,n-3}) mod m1
///   x_{2,n} = ( 527612 x_{2,n-1} - 1370589 x_{2,n-3}) mod m2
/// combined as (x1 - x2) mod m1. Period ~ 2^191. Each component is a linear map s -> A s mod m,
/// so jumping ahead n steps is s -> A^n s mod m, computed by repeated squaring.
class Mrg32k3a {
public:
    static constexpr std::uint64_t m1 = 4294967087ULL;
    static constexpr std::uint64_t m2 = 4294944443ULL;
    static constexpr std::int64_t a12 = 1403580, a13n = 810728;
    static constexpr std::int64_t a21 = 527612, a23n = 1370589;
    static constexpr double norm = 2.328306549295727688e-10;  // 1 / (m1 + 1)

    using result_type = std::uint32_t;
    using Mat = std::array<std::array<std::uint64_t, 3>, 3>;
    using Vec = std::array<std::uint64_t, 3>;

    explicit constexpr Mrg32k3a(std::uint64_t seed = 12345) noexcept { this->seed(seed); }
    constexpr Mrg32k3a(const Vec& s1, const Vec& s2) noexcept : s1_{s1}, s2_{s2} {}

    /// Seed all six state words (each must be nonzero modulo its component, not all zero).
    constexpr void seed(std::uint64_t seed) noexcept {
        // SplitMix64 to spread a single integer seed over the six words.
        auto mix = [z = seed]() mutable {
            z += 0x9E3779B97F4A7C15ULL;
            std::uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
            return x ^ (x >> 31);
        };
        for (auto& v : s1_) v = 1 + mix() % (m1 - 1);
        for (auto& v : s2_) v = 1 + mix() % (m2 - 1);
    }

    constexpr double next_u01() noexcept {
        // component 1
        std::int64_t p1 = (a12 * static_cast<std::int64_t>(s1_[1]) - a13n * static_cast<std::int64_t>(s1_[0])) %
                          static_cast<std::int64_t>(m1);
        if (p1 < 0) p1 += static_cast<std::int64_t>(m1);
        s1_ = {s1_[1], s1_[2], static_cast<std::uint64_t>(p1)};
        // component 2
        std::int64_t p2 = (a21 * static_cast<std::int64_t>(s2_[2]) - a23n * static_cast<std::int64_t>(s2_[0])) %
                          static_cast<std::int64_t>(m2);
        if (p2 < 0) p2 += static_cast<std::int64_t>(m2);
        s2_ = {s2_[1], s2_[2], static_cast<std::uint64_t>(p2)};
        // combination
        return p1 > p2 ? static_cast<double>(p1 - p2) * norm
                       : static_cast<double>(p1 - p2 + static_cast<std::int64_t>(m1)) * norm;
    }

    // UniformRandomBitGenerator interface so it also plugs into <random> distributions.
    static constexpr result_type min() noexcept { return 0; }
    static constexpr result_type max() noexcept { return 0xFFFFFFFFu; }
    constexpr result_type operator()() noexcept {
        return static_cast<result_type>(next_u01() * 4294967296.0);
    }

    /// Advance the state by n steps in O(log n).
    constexpr void discard(std::uint64_t n) noexcept {
        s1_ = mat_vec(mat_pow(A1(), n, m1), s1_, m1);
        s2_ = mat_vec(mat_pow(A2(), n, m2), s2_, m2);
    }
    /// Advance by 2^e steps (e up to ~190) in O(e).
    constexpr void discard_pow2(unsigned e) noexcept {
        s1_ = mat_vec(mat_pow2(A1(), e, m1), s1_, m1);
        s2_ = mat_vec(mat_pow2(A2(), e, m2), s2_, m2);
    }
    /// Independent stream k: state jumped by k * 2^127 (the RngStreams spacing).
    [[nodiscard]] constexpr Mrg32k3a stream(std::uint64_t k) const noexcept {
        Mrg32k3a g{*this};
        Mat J1 = mat_pow2(A1(), 127, m1), J2 = mat_pow2(A2(), 127, m2);
        g.s1_ = mat_vec(mat_pow_m(J1, k, m1), g.s1_, m1);
        g.s2_ = mat_vec(mat_pow_m(J2, k, m2), g.s2_, m2);
        return g;
    }

    [[nodiscard]] constexpr const Vec& state1() const noexcept { return s1_; }
    [[nodiscard]] constexpr const Vec& state2() const noexcept { return s2_; }
    friend constexpr bool operator==(const Mrg32k3a&, const Mrg32k3a&) = default;

private:
    static constexpr Mat A1() noexcept {
        return {{{0, 1, 0}, {0, 0, 1}, {m1 - static_cast<std::uint64_t>(a13n), static_cast<std::uint64_t>(a12), 0}}};
    }
    static constexpr Mat A2() noexcept {
        return {{{0, 1, 0}, {0, 0, 1}, {m2 - static_cast<std::uint64_t>(a23n), 0, static_cast<std::uint64_t>(a21)}}};
    }
    __extension__ using u128 = unsigned __int128;  // GCC/Clang extension; silences -Wpedantic
    static constexpr std::uint64_t mulmod(std::uint64_t a, std::uint64_t b, std::uint64_t m) noexcept {
        return static_cast<std::uint64_t>((static_cast<u128>(a) * b) % m);
    }
    static constexpr Mat mat_mul(const Mat& a, const Mat& b, std::uint64_t m) noexcept {
        Mat c{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                std::uint64_t s = 0;
                for (int k = 0; k < 3; ++k) s = (s + mulmod(a[i][k], b[k][j], m)) % m;
                c[i][j] = s;
            }
        return c;
    }
    static constexpr Vec mat_vec(const Mat& a, const Vec& v, std::uint64_t m) noexcept {
        Vec r{};
        for (int i = 0; i < 3; ++i) {
            std::uint64_t s = 0;
            for (int k = 0; k < 3; ++k) s = (s + mulmod(a[i][k], v[k], m)) % m;
            r[i] = s;
        }
        return r;
    }
    static constexpr Mat identity() noexcept { return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}; }
    static constexpr Mat mat_pow_m(Mat b, std::uint64_t n, std::uint64_t m) noexcept {
        Mat r = identity();
        while (n) {
            if (n & 1u) r = mat_mul(r, b, m);
            b = mat_mul(b, b, m);
            n >>= 1;
        }
        return r;
    }
    static constexpr Mat mat_pow(const Mat& b, std::uint64_t n, std::uint64_t m) noexcept { return mat_pow_m(b, n, m); }
    static constexpr Mat mat_pow2(Mat b, unsigned e, std::uint64_t m) noexcept {
        for (unsigned i = 0; i < e; ++i) b = mat_mul(b, b, m);
        return b;
    }

    Vec s1_{}, s2_{};
};

// ---------------------------------------------------------------------------------------------
/// Wrap any standard engine (std::mt19937_64, pcg, ...) as a UniformSource.
/// Uses the top 53 bits and centres in the cell, so 0 and 1 are never returned.
template <std::uniform_random_bit_generator G>
class StdUniform {
public:
    template <class... Args>
    explicit StdUniform(Args&&... args) : g_(std::forward<Args>(args)...) {}
    double next_u01() {
        static_assert(G::max() - G::min() == ~std::uint64_t{0} || G::max() - G::min() == 0xFFFFFFFFull,
                      "engine must produce full 32- or 64-bit words");
        std::uint64_t bits;
        if constexpr (G::max() - G::min() == 0xFFFFFFFFull)
            bits = (static_cast<std::uint64_t>(g_() - G::min()) << 32) | static_cast<std::uint64_t>(g_() - G::min());
        else
            bits = static_cast<std::uint64_t>(g_() - G::min());
        return (static_cast<double>(bits >> 11) + 0.5) * 0x1.0p-53;
    }
    G& engine() noexcept { return g_; }

private:
    G g_;
};

using Mt64Uniform = StdUniform<std::mt19937_64>;

}  // namespace mc4fe
