#include <mc4fe/analytic.hpp>
#include <mc4fe/sde.hpp>
#include <mc4fe/stats.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    // Weak error for E[S_T^2] under GBM: exact S0^2 exp((2 mu + sigma^2) T). Euler bias is O(h);
    // use large steps so the bias is visible above noise. Common random numbers across schemes.
    const sde::GbmSde m{0.05, 0.4};
    const double S0 = 1.0, T = 1.0;
    const double exact = std::exp((2 * 0.05 + 0.16) * T);
    Mrg32k3a u(5);
    const std::size_t n = 2'000'000;
    const int steps = 4;
    RunningStats eu, mi, w2, rich;
    std::vector<double> z(2 * steps), zc(steps);
    for (std::size_t i = 0; i < n; ++i) {
        fill_normals(u, z);
        for (int k = 0; k < steps; ++k) zc[k] = (z[2 * k] + z[2 * k + 1]) / std::sqrt(2.0);
        const double xe = sde::terminal<sde::Scheme::Euler>(m, S0, T, zc);
        const double xm = sde::terminal<sde::Scheme::Milstein>(m, S0, T, zc);
        const double xw = sde::terminal<sde::Scheme::Weak2>(m, S0, T, zc);
        auto [c, f] = sde::coarse_fine<sde::Scheme::Euler>(m, S0, T, z);
        eu.add(xe * xe);
        mi.add(xm * xm);
        w2.add(xw * xw);
        rich.add(2 * f * f - c * c);
    }
    const double be = std::abs(eu.mean() - exact), bw = std::abs(w2.mean() - exact), br = std::abs(rich.mean() - exact);
    std::println("E[S^2] exact {:.6f}  Euler bias {:.2e}  Milstein {:.2e}  Weak2 {:.2e}  Richardson {:.2e}", exact, be,
                 std::abs(mi.mean() - exact), bw, br);
    check::is_true(be > 10 * eu.std_error(), "Euler bias clearly visible with 4 steps");
    check::is_true(bw < be / 5, "second-order scheme bias < Euler bias / 5");
    check::is_true(br < be / 5, "Richardson extrapolation bias < Euler bias / 5");

    // barrier: continuous down-and-out call; discrete monitoring is biased high, bridge corrects it
    const double K = 100, H = 90, r = 0.05, sig = 0.3, S = 100;
    const double exact_do = analytic::down_and_out_call({S, K, r, sig, T}, H);
    RunningStats disc, bridge;
    std::vector<double> zz(16);
    for (int i = 0; i < 400'000; ++i) {
        fill_normals(u, zz);
        disc.add(sde::down_out_call_discrete(S, K, H, r, sig, T, zz));
        bridge.add(sde::down_out_call_bridge(S, K, H, r, sig, T, zz));
    }
    check::is_true(disc.mean() - exact_do > 10 * disc.std_error(), "discrete monitoring biased high (16 dates)");
    check::within_se(bridge.estimate(), exact_do, 4, "Brownian-bridge corrected down-and-out");
    return check::done();
}
