// Chapter 4: compare variance reduction techniques at a fixed budget of payoff evaluations.
// Reported: estimate, std error and the variance-reduction factor (plain variance / method variance).
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    const double S0 = 100, K = 100, r = 0.05, sig = 0.2, T = 1.0;
    const std::size_t n = 200'000;
    const int m = 16;
    auto grid = TimeGrid::uniform(T, m);
    BrownianBridge bb(grid);
    auto asian_from_w = [&](std::span<const double> w) {
        double am = 0;
        for (std::size_t i = 0; i < w.size(); ++i) am += S0 * std::exp((r - 0.5 * sig * sig) * grid[i] + sig * w[i]);
        return std::exp(-r * T) * std::max(am / m - K, 0.0);
    };
    auto asian = [&](std::span<const double> z) {
        std::array<double, m> w;
        brownian_random_walk(grid, z, w);
        return asian_from_w(w);
    };
    auto asian_bb = [&](std::span<const double> z) {  // z[0] drives W(T): stratify that one
        std::array<double, m> w;
        bb.build(z, w);
        return asian_from_w(w);
    };
    Mrg32k3a u(4);
    auto row = [](std::string_view name, const Estimate& e, double base_var) {
        const double v = e.std_error * e.std_error * static_cast<double>(e.n);
        std::println("  {:<42} {:>10.5f} {:>10.5f} {:>8.1f}", name, e.mean, e.std_error, base_var / (e.std_error * e.std_error));
        return v;
    };
    std::println("Arithmetic Asian call, 16 fixings, {} payoff evaluations per method", n);
    std::println("  {:<42} {:>10} {:>10} {:>8}", "method", "estimate", "std err", "VRF");
    auto pl = vr::plain(u, m, n, asian);
    const double base = pl.std_error * pl.std_error;
    row("plain Monte Carlo", pl, base);
    row("antithetic variates", vr::antithetic(u, m, n / 2, asian), base);
    row("stratified W(T), 1000 strata (bridge)", vr::stratified_first_coordinate(u, m, 1000, n / 1000, asian_bb), base);
    row("Latin hypercube, 2000 x 100", vr::latin_hypercube(u, m, 2000, n / 2000, asian), base);

    // control variate: geometric Asian with known price
    std::vector<double> y(n), x(n), z(m);
    for (std::size_t i = 0; i < n; ++i) {
        fill_normals(u, z);
        std::array<double, m> w;
        brownian_random_walk(grid, z, w);
        double am = 0, lg = 0;
        for (std::size_t k = 0; k < m; ++k) {
            const double s = S0 * std::exp((r - 0.5 * sig * sig) * grid[k] + sig * w[k]);
            am += s;
            lg += std::log(s);
        }
        y[i] = std::exp(-r * T) * std::max(am / m - K, 0.0);
        x[i] = std::exp(-r * T) * std::max(std::exp(lg / m) - K, 0.0);
    }
    auto cv = vr::control_variate(y, x, analytic::geometric_asian_call(S0, K, r, sig, T, m));
    row(std::format("control variate: geometric Asian (b={:.3f})", cv.b), cv.estimate, base);

    // importance sampling for a deep out-of-the-money European call
    const double K2 = 160;
    auto otm = [&](std::span<const double> zz) { return std::exp(-r * T) * std::max(gbm_terminal({S0, r, sig}, T, zz[0]) - K2, 0.0); };
    const double mu = (std::log(K2 / S0) - (r - 0.5 * sig * sig) * T) / (sig * std::sqrt(T));
    std::vector<double> shift{mu};
    std::println("\nEuropean call K=160 (exact {:.6f})", analytic::bs_call({S0, K2, r, sig, T}));
    auto p2 = vr::plain(u, 1, n, otm);
    row("plain Monte Carlo", p2, p2.std_error * p2.std_error);
    row(std::format("importance sampling, mean shift {:.3f}", mu), vr::importance_mean_shift(u, shift, n, otm), p2.std_error * p2.std_error);
}
