#include <mc4fe/analytic.hpp>
#include <mc4fe/greeks.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    greeks::Market mk{100, 105, 0.05, 0.25, 0.75};
    auto ex = analytic::bs_call_greeks({mk.S0, mk.K, mk.r, mk.sigma, mk.T});
    Mrg32k3a u(99);
    RunningStats fd, pwd, pwv, lrd, lrv, lrg, mixg, fdg, digd;
    auto call = [&](double s) { return std::max(s - mk.K, 0.0); };
    auto digital = [&](double s) { return s > mk.K ? 1.0 : 0.0; };
    for (int i = 0; i < 1'000'000; ++i) {
        const double z = std_normal(u);
        fd.add(greeks::fd_delta_call(mk, z, 0.1));
        fdg.add(greeks::fd_gamma_call(mk, z, 1.0));
        pwd.add(greeks::pw_delta_call(mk, z));
        pwv.add(greeks::pw_vega_call(mk, z));
        lrd.add(greeks::lr_delta(mk, z, call));
        lrv.add(greeks::lr_vega(mk, z, call));
        lrg.add(greeks::lr_gamma(mk, z, call));
        mixg.add(greeks::lrpw_gamma_call(mk, z));
        digd.add(greeks::lr_delta(mk, z, digital));
    }
    check::within_se(fd.estimate(), ex.delta, 4, "central FD delta (CRN, h=0.1)", 1e-4);
    check::within_se(pwd.estimate(), ex.delta, 4, "pathwise delta");
    check::within_se(lrd.estimate(), ex.delta, 4, "likelihood ratio delta");
    check::is_true(pwd.std_error() < lrd.std_error(), "pathwise delta has lower variance than LR");
    check::within_se(pwv.estimate(), ex.vega, 4, "pathwise vega");
    check::within_se(lrv.estimate(), ex.vega, 4, "LR vega");
    check::within_se(lrg.estimate(), ex.gamma, 4, "LR gamma");
    check::within_se(mixg.estimate(), ex.gamma, 4, "LR-pathwise gamma");
    check::within_se(fdg.estimate(), ex.gamma, 4, "FD gamma (h=1)", 2e-5);
    // digital: pathwise fails (derivative is 0 a.s.), LR works
    const double sd = mk.sigma * std::sqrt(mk.T);
    const double d2 = (std::log(mk.S0 / mk.K) + (mk.r - 0.5 * mk.sigma * mk.sigma) * mk.T) / sd;
    const double dig_delta = std::exp(-mk.r * mk.T) * norm_pdf(d2) / (mk.S0 * sd);
    check::within_se(digd.estimate(), dig_delta, 4, "LR delta of digital option");
    return check::done();
}
