// Chapter 5: MC vs randomised QMC for an Asian option, and why the path construction matters
// (random walk vs Brownian bridge vs PCA; Section 5.5.2).
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    const double S0 = 100, K = 100, r = 0.05, sig = 0.2, T = 1.0;
    const std::size_t m = 64;
    auto grid = TimeGrid::uniform(T, m);
    BrownianBridge bb(grid);
    BrownianPca pca(grid);
    enum class Build { Walk, Bridge, Pca };
    auto payoff = [&](Build b) {
        return [&, b](std::span<const double> uu) {
            std::vector<double> z(m), w(m);
            qmc::to_normals(uu, z);
            if (b == Build::Walk) brownian_random_walk(grid, z, w);
            else if (b == Build::Bridge) bb.build(z, w);
            else pca.build(z, w);
            double am = 0;
            for (std::size_t i = 0; i < m; ++i) am += S0 * std::exp((r - 0.5 * sig * sig) * grid[i] + sig * w[i]);
            return std::exp(-r * T) * std::max(am / static_cast<double>(m) - K, 0.0);
        };
    };
    Mrg32k3a u(5);
    const std::size_t reps = 32;
    std::println("Asian call, {} fixings (dimension {}); {} randomisations; std error of the mean", m, m, reps);
    std::println("{:>8} {:>12} {:>14} {:>14} {:>14} {:>14}", "n", "MC", "Sobol walk", "Sobol bridge", "Sobol PCA", "Halton bridge");
    for (std::size_t n = 1024; n <= 16384; n *= 4) {
        RunningStats mc;
        std::vector<double> uu(m);
        auto f = payoff(Build::Walk);
        for (std::size_t i = 0; i < n * reps; ++i) {
            for (auto& v : uu) v = u.next_u01();
            mc.add(f(uu));
        }
        const double mc_se = mc.std_error();  // same total work as the RQMC columns
        auto w = qmc::rqmc_sobol(u, m, n, reps, payoff(Build::Walk));
        auto b = qmc::rqmc_sobol(u, m, n, reps, payoff(Build::Bridge));
        auto p = qmc::rqmc_sobol(u, m, n, reps, payoff(Build::Pca));
        // Halton with a random (Cranley-Patterson) shift
        RunningStats hal;
        auto fb = payoff(Build::Bridge);
        for (std::size_t rr = 0; rr < reps; ++rr) {
            qmc::Halton h(m, 1);
            std::vector<double> shift(m), x(m);
            for (auto& s : shift) s = u.next_u01();
            double sum = 0;
            for (std::size_t i = 0; i < n; ++i) {
                h.next(x);
                for (std::size_t j = 0; j < m; ++j) { x[j] += shift[j]; x[j] -= std::floor(x[j]); if (x[j] == 0) x[j] = 0x1p-53; }
                sum += fb(x);
            }
            hal.add(sum / static_cast<double>(n));
        }
        std::println("{:>8} {:>12.6f} {:>14.6f} {:>14.6f} {:>14.6f} {:>14.6f}", n, mc_se, w.std_error, b.std_error, p.std_error,
                     hal.std_error());
    }
    std::println("\nBridge/PCA put most of the variance on the first, best-distributed Sobol' coordinates;");
    std::println("Halton in 64 dimensions uses large prime bases and benefits much less.");
}
