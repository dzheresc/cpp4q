#include <mc4fe/risk.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    // Short a straddle-like book on 3 correlated factors: delta-gamma with negative gamma
    // (losses from large moves in either direction).
    std::vector<double> delta{0.3, -0.2, 0.1};
    Matrix gamma(3, 3), sigma(3, 3);
    const double g[9] = {-2.0, 0.2, 0.0, 0.2, -1.5, 0.1, 0.0, 0.1, -1.0};
    const double s[9] = {1.0, 0.3, 0.2, 0.3, 1.0, 0.4, 0.2, 0.4, 1.0};
    for (int i = 0; i < 9; ++i) {
        gamma(i / 3, i % 3) = g[i];
        sigma(i / 3, i % 3) = s[i];
    }
    auto dg = risk::DeltaGamma::from_greeks(delta, gamma, sigma);
    // loss = Q exactly here (the portfolio is quadratic), so P(L > x) is known only by simulation;
    // compare plain MC with a huge sample against IS with a modest one.
    const double x = 12.0;
    Mrg32k3a u(8);
    auto loss = [&](std::span<const double> z) { return dg.Q(z); };
    auto plain = risk::loss_probability_is(dg, x, 0.0, u, 4'000'000, loss);
    const double th = dg.twist_for(x);
    auto is = risk::loss_probability_is(dg, x, th, u, 100'000, loss);
    std::println("P(L>{}) plain {} | IS(theta={:.3f}) {}", x, plain.str(), th, is.str());
    check::within_se(is, plain.mean, 4, "delta-gamma IS agrees with plain MC", 4 * plain.std_error);
    check::is_true(is.std_error * std::sqrt(100'000.0) < plain.std_error * std::sqrt(4e6) / 5,
                   "IS per-sample std dev 5x smaller");
    check::near(dg.dpsi(th), x, 1e-6, "psi'(theta_x) = x");

    // Gaussian copula: 100 obligors, p = 1%, rho = 0.5, unit exposure; P(L > 20)
    risk::GaussianCopulaPortfolio pf{std::vector<double>(100, 0.01), std::vector<double>(100, 0.5), std::vector<double>(100, 1.0)};
    auto pc = pf.loss_probability(20, 0.0, u, 400'000);
    auto ic = pf.loss_probability(20, -2.5, u, 40'000);
    std::println("copula P(L>20): plain {} | factor IS {}", pc.str(), ic.str());
    check::within_se(ic, pc.mean, 4, "copula factor-IS agrees with plain MC", 4 * pc.std_error);
    check::is_true(ic.std_error * std::sqrt(40'000.0) < pc.std_error * std::sqrt(400'000.0) / 3, "copula IS per-sample std dev 3x smaller");
    std::vector<double> losses(100'000);
    for (auto& l : losses) {
        std::vector<double> z(3);
        fill_normals(u, z);
        l = dg.Q(z);
    }
    check::is_true(risk::value_at_risk(losses, 0.99) > risk::value_at_risk(losses, 0.95), "VaR99 > VaR95");
    return check::done();
}
