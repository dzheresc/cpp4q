// Chapter 1: the basic Monte Carlo estimator, its CLT error bar and the 1/sqrt(n) rate,
// illustrated on the Black-Scholes call (Example 1.1.2) and a path-dependent Asian option.
#include <chrono>
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    const double S0 = 100, K = 100, r = 0.05, sigma = 0.2, T = 1.0;
    const double exact = analytic::bs_call({S0, K, r, sigma, T});
    std::println("Black-Scholes call, S0=K=100, r=5%, sigma=20%, T=1: exact {:.6f}\n", exact);
    std::println("{:>10} {:>12} {:>10} {:>22} {:>8}", "n", "estimate", "std err", "95% CI", "|err|/se");
    Mrg32k3a u(2003);
    for (std::size_t n = 1000; n <= 10'000'000; n *= 10) {
        RunningStats s;
        for (std::size_t i = 0; i < n; ++i)
            s.add(std::exp(-r * T) * std::max(gbm_terminal({S0, r, sigma}, T, std_normal(u)) - K, 0.0));
        auto e = s.estimate();
        std::println("{:>10} {:>12.6f} {:>10.6f}   [{:.5f}, {:.5f}] {:>8.2f}", n, e.mean, e.std_error, e.ci_low(), e.ci_high(),
                     e.z_score(exact));
    }
    std::println("\nEach 100x more paths buys one more correct digit: error ~ sigma / sqrt(n).");

    // Path-dependent: arithmetic Asian has no closed form -> simulation is the tool (Section 1.1.2).
    auto grid = TimeGrid::uniform(T, 12);
    const auto t0 = std::chrono::steady_clock::now();
    auto est = parallel_estimate(4'000'000, [&](Mrg32k3a& g) {
        std::array<double, 12> zz, ss;
        fill_normals(g, zz);
        gbm_path({S0, r, sigma}, grid, zz, ss);
        double a = 0;
        for (double v : ss) a += v;
        return std::exp(-r * T) * std::max(a / 12 - K, 0.0);
    });
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::println("\nArithmetic Asian (12 monthly fixings): {}  [{:.2f}s on {} threads]", est.str(), secs,
                 std::thread::hardware_concurrency());
}
