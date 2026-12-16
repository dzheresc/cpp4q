// Chapter 2: uniform generators, inverse-normal approximations, normal generators, Cholesky.
#include <chrono>
#include <mc4fe/mc4fe.hpp>
#include <print>

template <class F>
double time_ns(F&& f, int n) {
    const auto t0 = std::chrono::steady_clock::now();
    volatile double sink = 0;
    for (int i = 0; i < n; ++i) sink = sink + f();
    return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / n;
}

int main() {
    using namespace mc4fe;
    const int n = 20'000'000;
    Lcg<> lcg(1);
    Mrg32k3a mrg(1);
    Mt64Uniform mt(1);
    std::println("Uniform generators (ns per draw):");
    std::println("  LCG 16807 (Schrage) {:6.2f}", time_ns([&] { return lcg.next_u01(); }, n));
    std::println("  MRG32k3a            {:6.2f}", time_ns([&] { return mrg.next_u01(); }, n));
    std::println("  mt19937_64          {:6.2f}", time_ns([&] { return mt.next_u01(); }, n));

    // Lattice structure (Section 2.1.4): consecutive pairs of a tiny LCG lie on few lines.
    std::println("\nLCG x -> 6x mod 11 (Fig. 2.2): pairs (u_i, u_i+1) lie on two lines:");
    Lcg<6, 11> tiny(1);
    for (int i = 0; i < 10; ++i) {
        const double a = tiny.state() / 11.0, b = tiny.next() / 11.0;
        std::print("({:.3f},{:.3f}) ", a, b);
    }
    std::println("\n");

    std::println("Normal generators (ns per normal):");
    NormalGenerator<Mrg32k3a, NormalMethod::Inverse> inv(mrg);
    NormalGenerator<Mrg32k3a, NormalMethod::BoxMuller> bm(mrg);
    NormalGenerator<Mrg32k3a, NormalMethod::MarsagliaPolar> mp(mrg);
    std::println("  inverse (BSM + Newton) {:6.2f}", time_ns(inv, n / 4));
    std::println("  inverse (BSM only)     {:6.2f}", time_ns([&] { return inv_norm_bsm(mrg.next_u01()); }, n / 4));
    std::println("  Box-Muller             {:6.2f}", time_ns(bm, n / 4));
    std::println("  Marsaglia polar        {:6.2f}", time_ns(mp, n / 4));

    std::println("\nPhi^-1 accuracy:  u        BSM               BSM+Newton");
    for (double x : {-6.0, -3.0, -1.0, 0.3, 2.0}) {
        const double uu = norm_cdf(x);
        std::println("  x={:5.1f} u={:.3e}  err {:.2e}   err {:.2e}", x, uu, inv_norm_bsm(uu) - x, inv_norm(uu) - x);
    }

    // Correlated normals via Cholesky (Section 2.3.3)
    Matrix S(3, 3);
    const double v[9] = {1, 0.8, 0.3, 0.8, 1, 0.5, 0.3, 0.5, 1};
    for (int i = 0; i < 9; ++i) S(i / 3, i % 3) = v[i];
    Matrix L = cholesky(S).value();
    std::println("\nCholesky factor of the correlation matrix:");
    for (std::size_t i = 0; i < 3; ++i) std::println("  [{:8.5f} {:8.5f} {:8.5f}]", L(i, 0), L(i, 1), L(i, 2));
}
