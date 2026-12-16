// Chapter 7: finite differences vs pathwise vs likelihood ratio for delta, vega and gamma.
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    greeks::Market mk{100, 100, 0.05, 0.3, 1.0};
    auto ex = analytic::bs_call_greeks({mk.S0, mk.K, mk.r, mk.sigma, mk.T});
    Mrg32k3a u(7);
    const int n = 1'000'000;
    RunningStats fd_d, pw_d, lr_d, fd_dnc, pw_v, lr_v, lr_g, mix_g, fd_g;
    auto call = [&](double s) { return std::max(s - mk.K, 0.0); };
    for (int i = 0; i < n; ++i) {
        const double z = std_normal(u), z2 = std_normal(u);
        fd_d.add(greeks::fd_delta_call(mk, z, 0.5));
        // without common random numbers: independent draws for up/down
        greeks::Market up = mk, dn = mk;
        up.S0 += 0.5;
        dn.S0 -= 0.5;
        fd_dnc.add(std::exp(-mk.r * mk.T) * (call(greeks::terminal(up, z)) - call(greeks::terminal(dn, z2))) / 1.0);
        pw_d.add(greeks::pw_delta_call(mk, z));
        lr_d.add(greeks::lr_delta(mk, z, call));
        pw_v.add(greeks::pw_vega_call(mk, z));
        lr_v.add(greeks::lr_vega(mk, z, call));
        fd_g.add(greeks::fd_gamma_call(mk, z, 2.0));
        lr_g.add(greeks::lr_gamma(mk, z, call));
        mix_g.add(greeks::lrpw_gamma_call(mk, z));
    }
    auto row = [](std::string_view name, const RunningStats& s, double exact) {
        std::println("  {:<34} {:>11.6f} {:>11.6f} {:>11.6f}", name, s.mean(), s.std_error(), exact);
    };
    std::println("ATM call, sigma=30%, T=1, {} paths", n);
    std::println("  {:<34} {:>11} {:>11} {:>11}", "estimator", "estimate", "std err", "exact");
    row("delta: central FD, CRN, h=0.5", fd_d, ex.delta);
    row("delta: central FD, independent", fd_dnc, ex.delta);
    row("delta: pathwise", pw_d, ex.delta);
    row("delta: likelihood ratio", lr_d, ex.delta);
    row("vega: pathwise", pw_v, ex.vega);
    row("vega: likelihood ratio", lr_v, ex.vega);
    row("gamma: central FD, CRN, h=2", fd_g, ex.gamma);
    row("gamma: likelihood ratio", lr_g, ex.gamma);
    row("gamma: LR-pathwise mixed", mix_g, ex.gamma);
    std::println("\nTakeaway: pathwise is the low-variance default for Lipschitz payoffs; LR handles");
    std::println("discontinuities (digitals, barriers); mixed estimators are best for gamma.");
}
