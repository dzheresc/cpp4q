// Chapter 9: loss probabilities with the delta-gamma approximation as an importance-sampling guide,
// and tail probabilities for a Gaussian-copula credit portfolio.
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    // Portfolio: short options on 5 correlated assets, 10-day horizon. Exact revaluation with
    // Black-Scholes; delta-gamma from the analytic greeks.
    const std::size_t m = 5;
    const double r = 0.04, sig = 0.3, T = 0.5, dt = 10.0 / 365.0, S0 = 100;
    std::vector<double> K{90, 95, 100, 105, 110}, qty(m, -10.0);  // short 10 calls on each asset
    Matrix corr(m, m);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) corr(i, j) = i == j ? 1.0 : 0.3;
    Matrix cov(m, m);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) cov(i, j) = corr(i, j) * (S0 * sig) * (S0 * sig) * dt;  // Cov of dS
    std::vector<double> delta(m);
    Matrix gamma(m, m);
    double V0 = 0;
    for (std::size_t i = 0; i < m; ++i) {
        auto g = analytic::bs_call_greeks({S0, K[i], r, sig, T});
        delta[i] = qty[i] * g.delta;
        gamma(i, i) = qty[i] * g.gamma;
        V0 += qty[i] * analytic::bs_call({S0, K[i], r, sig, T});
    }
    auto dg = risk::DeltaGamma::from_greeks(delta, gamma, cov);
    auto full_loss = [&](std::span<const double> z) {
        std::vector<double> dS(m);
        dg.C.multiply(z, dS);
        double V = 0;
        for (std::size_t i = 0; i < m; ++i) V += qty[i] * analytic::bs_call({std::max(S0 + dS[i], 1e-8), K[i], r, sig, T - dt});
        return V0 - V;
    };
    Mrg32k3a u(9);
    std::println("Short 50 calls on 5 assets, 10-day loss L; P(L > x) by full revaluation");
    std::println("{:>6} {:>24} {:>24} {:>8} {:>8}", "x", "plain (n=100k)", "IS delta-gamma (n=100k)", "theta", "VRF");
    for (double x : {100.0, 200.0, 300.0}) {
        auto p = risk::loss_probability_is(dg, x, 0.0, u, 100'000, full_loss);
        const double th = dg.twist_for(x);
        auto q = risk::loss_probability_is(dg, x, th, u, 100'000, full_loss);
        std::println("{:>6.0f} {:>24} {:>24} {:>8.4f} {:>8.1f}", x, std::format("{:.3e} ({:.1e})", p.mean, p.std_error),
                     std::format("{:.3e} ({:.1e})", q.mean, q.std_error), th,
                     q.std_error > 0 ? (p.std_error * p.std_error) / (q.std_error * q.std_error) : 0.0);
    }

    risk::GaussianCopulaPortfolio pf{std::vector<double>(200, 0.01), std::vector<double>(200, 0.4), std::vector<double>(200, 1.0)};
    std::println("\nGaussian copula, 200 names, p=1%, rho=0.4: P(defaults > x)");
    for (double x : {10.0, 20.0, 30.0}) {
        auto p = pf.loss_probability(x, 0.0, u, 100'000);
        auto q = pf.loss_probability(x, -2.0 - x / 20.0, u, 100'000);
        std::println("  x={:>3.0f}: plain {:.3e} ({:.1e})   factor-shift IS {:.3e} ({:.1e})", x, p.mean, p.std_error, q.mean, q.std_error);
    }
}
