// Chapter 8: Bermudan put by Longstaff-Schwartz (low), duality (high) and random tree (high/low).
#include <chrono>
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    using namespace mc4fe::american;
    Mrg32k3a u(8);
    std::println("Bermudan put, K=40, r=6%, sigma=20%, T=1, 50 exercise dates");
    std::println("{:>4} {:>10} {:>18} {:>18} {:>10}", "S0", "binomial", "LSM low (se)", "dual high (se)", "seconds");
    for (double S0 : {36.0, 40.0, 44.0}) {
        BermudanPut o{S0, 40, 0.06, 0.2, 1.0, 50};
        const auto t0 = std::chrono::steady_clock::now();
        auto pol = lsm_fit(o, u, 100'000, PolyBasis{3});
        auto lo = lsm_price(pol, o, u, 100'000);
        auto hi = duality_upper(pol, o, u, 300, 500);
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::println("{:>4.0f} {:>10.4f} {:>10.4f} ({:.4f}) {:>10.4f} ({:.4f}) {:>10.2f}", S0, binomial_bermudan_put(o, 100), lo.mean,
                     lo.std_error, hi.mean, hi.std_error, secs);
    }

    std::println("\nRandom tree, 4 exercise dates, S0=36: high/low vs branching b (100 trees each)");
    BermudanPut o4{36, 40, 0.06, 0.2, 1.0, 4};
    std::println("binomial reference {:.4f}", binomial_bermudan_put(o4, 1000));
    for (std::size_t b : {5ul, 10ul, 20ul}) {
        RunningStats hi, lo;
        for (int t = 0; t < 100; ++t) {
            auto e = random_tree(o4, u, b);
            hi.add(e.high);
            lo.add(e.low);
        }
        std::println("  b={:>3}: high {:.4f} ({:.4f})  low {:.4f} ({:.4f})", b, hi.mean(), hi.std_error(), lo.mean(), lo.std_error());
    }
}
