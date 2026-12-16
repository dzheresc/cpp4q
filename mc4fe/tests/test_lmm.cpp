#include <mc4fe/analytic.hpp>
#include <mc4fe/lmm.hpp>
#include <mc4fe/normal.hpp>
#include <mc4fe/stats.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    // 10 semi-annual forwards at 5%, 2-factor vols; caplets vs Black, bonds vs initial curve.
    const std::size_t M1 = 11;  // L_0..L_10
    std::vector<double> tenor(M1 + 1);
    for (std::size_t i = 0; i <= M1; ++i) tenor[i] = 0.5 * static_cast<double>(i);
    std::vector<double> L0(M1, 0.05);
    Matrix vol(M1, 2);
    for (std::size_t n = 0; n < M1; ++n) {
        vol(n, 0) = 0.15;
        vol(n, 1) = 0.10 - 0.008 * static_cast<double>(n);
    }
    LiborMarketModel lmm(tenor, L0, vol);
    Mrg32k3a u(31);
    std::vector<double> z(lmm.normals_per_path());
    Matrix L;
    const std::size_t n = 200'000;
    std::vector<RunningStats> cap(M1), bond(M1 + 1);
    for (std::size_t i = 0; i < n; ++i) {
        fill_normals(u, z);
        lmm.simulate(z, L);
        for (std::size_t k = 1; k < M1; ++k) cap[k].add(lmm.deflated_caplet(L, k, 0.05));
        for (std::size_t k = 1; k <= M1; ++k) bond[k].add(1.0 / lmm.numeraire(L, k));
    }
    // log-Euler is exact for caplets only for the terminal rate; small discretisation bias elsewhere
    for (std::size_t k : {1ul, 4ul, 7ul, 10ul}) {
        const double s = std::hypot(vol(k, 0), vol(k, 1));
        const double black = analytic::black_caplet(lmm.bond0(k + 1), lmm.delta(k), 0.05, 0.05, s, tenor[k]);
        check::within_se(cap[k].estimate(), black, 4, std::format("caplet {} vs Black", k), 2e-5);
    }
    for (std::size_t k : {2ul, 6ul, 11ul})
        check::within_se(bond[k].estimate(), lmm.bond0(k), 4, std::format("deflated bond B(0,T_{}) martingale", k), 2e-5);
    return check::done();
}
