// Chapter 6: weak convergence of Euler, Milstein, the second-order scheme and Richardson
// extrapolation, and the Brownian-bridge barrier correction.
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    // Test function: call payoff on a GBM written in S (so the schemes actually err).
    const sde::GbmSde model{0.05, 0.3};
    const double S0 = 100, K = 100, T = 1.0;
    const double exact = std::exp(0.05 * T) * analytic::bs_call({S0, K, 0.05, 0.3, T});  // undiscounted E[(S_T-K)^+]
    Mrg32k3a u(6);
    // Weak error estimated with common random numbers: each scheme is compared with the exact
    // GBM solution driven by the *same* Brownian increments, so the noise in the error estimate is
    // far smaller than the noise in either price.
    std::println("Weak error E[f(X_h(T)) - f(X(T))] for f(x) = (x-K)^+, GBM sigma=30%, 1e6 paths, CRN vs exact");
    std::println("{:>6} {:>18} {:>18} {:>18} {:>18}", "steps", "Euler", "Milstein", "2nd-order", "Richardson");
    for (int n : {2, 4, 8, 16, 32}) {
        RunningStats e, mi, w2, ri;
        std::vector<double> zf(2 * n), zc(n);
        auto f = [&](double x) { return std::max(x - K, 0.0); };
        for (int i = 0; i < 1'000'000; ++i) {
            fill_normals(u, zf);
            double wT = 0;
            for (int k = 0; k < n; ++k) {
                zc[k] = (zf[2 * k] + zf[2 * k + 1]) / std::sqrt(2.0);
                wT += zc[k];
            }
            wT *= std::sqrt(T / n);
            const double fx = f(S0 * std::exp((model.mu - 0.5 * model.sigma * model.sigma) * T + model.sigma * wT));
            e.add(f(sde::terminal<sde::Scheme::Euler>(model, S0, T, zc)) - fx);
            mi.add(f(sde::terminal<sde::Scheme::Milstein>(model, S0, T, zc)) - fx);
            w2.add(f(sde::terminal<sde::Scheme::Weak2>(model, S0, T, zc)) - fx);
            auto [c, fi] = sde::coarse_fine<sde::Scheme::Euler>(model, S0, T, zf);
            ri.add(2 * f(fi) - f(c) - fx);
        }
        auto cell = [](const RunningStats& s) { return std::format("{:+.5f}({:.5f})", s.mean(), s.std_error()); };
        std::println("{:>6} {:>18} {:>18} {:>18} {:>18}", n, cell(e), cell(mi), cell(w2), cell(ri));
    }
    std::println("(exact E f(X(T)) = {:.5f}; halving h should halve Euler/Milstein error and quarter the others)", exact);
    std::println("Milstein improves the strong (pathwise) error to O(h) but its weak order is still 1,");
    std::println("and for this payoff its weak error constant is larger than Euler's.\n");

    // Barrier option: discrete monitoring vs bridge correction vs BGK shift (Section 6.4)
    const double H = 90, r = 0.05, sig = 0.3;
    const double cont = analytic::down_and_out_call({S0, K, r, sig, T}, H);
    std::println("\nDown-and-out call, H=90, continuous monitoring exact {:.5f}", cont);
    std::println("{:>6} {:>14} {:>14} {:>16}", "dates", "discrete", "bridge-corr.", "BGK formula*");
    for (int n : {4, 16, 64}) {
        RunningStats d, b;
        std::vector<double> z(n);
        for (int i = 0; i < 400'000; ++i) {
            fill_normals(u, z);
            d.add(sde::down_out_call_discrete(S0, K, H, r, sig, T, z));
            b.add(sde::down_out_call_bridge(S0, K, H, r, sig, T, z));
        }
        // BGK: discrete price ~ continuous price with barrier shifted down by exp(-beta sigma sqrt(h))
        const double bgk = analytic::down_and_out_call({S0, K, r, sig, T}, H * std::exp(-sde::bgk_beta * sig * std::sqrt(T / n)));
        std::println("{:>6} {:>8.4f}+/-{:.3f} {:>8.4f}+/-{:.3f} {:>16.4f}", n, d.mean(), d.std_error(), b.mean(), b.std_error(), bgk);
    }
    std::println("* BGK approximates the *discretely* monitored price; the bridge estimate targets the continuous one.");
}
