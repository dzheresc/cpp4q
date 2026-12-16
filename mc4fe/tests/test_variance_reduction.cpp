#include <mc4fe/analytic.hpp>
#include <mc4fe/paths.hpp>
#include <mc4fe/variance_reduction.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    const double S0 = 100, K = 100, r = 0.05, sig = 0.2, T = 1.0;
    const double exact = analytic::bs_call({S0, K, r, sig, T});
    auto call = [&](std::span<const double> z) {
        return std::exp(-r * T) * std::max(gbm_terminal({S0, r, sig}, T, z[0]) - K, 0.0);
    };
    Mrg32k3a u(77);
    const std::size_t n = 100'000;
    auto plain = vr::plain(u, 1, n, call);
    check::within_se(plain, exact, 4, "plain MC call");
    auto anti = vr::antithetic(u, 1, n / 2, call);
    check::within_se(anti, exact, 4, "antithetic call");
    auto strat = vr::stratified_first_coordinate(u, 1, 1000, 100, call);
    check::within_se(strat, exact, 4, "stratified call (1000 strata x 100)");
    check::is_true(strat.std_error < plain.std_error / 10, "stratification cuts std error > 10x");
    auto lhs = vr::latin_hypercube(u, 1, 1000, 100, call);
    check::within_se(lhs, exact, 4, "Latin hypercube call");

    // control variate: underlying S_T with E[e^{-rT} S_T] = S0
    std::vector<double> y(n), x(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double z = std_normal(u);
        const double s = gbm_terminal({S0, r, sig}, T, z);
        y[i] = std::exp(-r * T) * std::max(s - K, 0.0);
        x[i] = std::exp(-r * T) * s;
    }
    auto cv = vr::control_variate(y, x, S0);
    check::within_se(cv.estimate, exact, 4, "control variate (S_T) call");
    check::is_true(cv.estimate.std_error < plain.std_error, "control variate reduces std error");

    // arithmetic Asian with geometric Asian control variate (Example 4.1.2)
    const int m = 16;
    auto grid = TimeGrid::uniform(T, m);
    std::vector<double> z(m), s(m), ya(20'000), xa(20'000);
    for (std::size_t i = 0; i < ya.size(); ++i) {
        fill_normals(u, z);
        gbm_path({S0, r, sig}, grid, z, s);
        double am = 0, lg = 0;
        for (double v : s) { am += v; lg += std::log(v); }
        ya[i] = std::exp(-r * T) * std::max(am / m - K, 0.0);
        xa[i] = std::exp(-r * T) * std::max(std::exp(lg / m) - K, 0.0);
    }
    auto acv = vr::control_variate(ya, xa, analytic::geometric_asian_call(S0, K, r, sig, T, m));
    check::is_true(acv.rho2 > 0.99, "geometric Asian control: rho^2 > 0.99");

    // importance sampling for a deep OTM call: shift mean to the strike (Section 4.6.1)
    const double K2 = 180;
    auto otm = [&](std::span<const double> zz) {
        return std::exp(-r * T) * std::max(gbm_terminal({S0, r, sig}, T, zz[0]) - K2, 0.0);
    };
    const double exact2 = analytic::bs_call({S0, K2, r, sig, T});
    const double mu = (std::log(K2 / S0) - (r - 0.5 * sig * sig) * T) / (sig * std::sqrt(T));
    std::vector<double> shift{mu};
    auto is = vr::importance_mean_shift(u, shift, n, otm);
    auto pl2 = vr::plain(u, 1, n, otm);
    check::within_se(is, exact2, 4, "importance sampling deep OTM call");
    check::is_true(is.std_error < pl2.std_error / 5, "IS cuts std error > 5x for K=180");
    return check::done();
}
