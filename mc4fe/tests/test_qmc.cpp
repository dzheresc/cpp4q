#include <mc4fe/analytic.hpp>
#include <mc4fe/paths.hpp>
#include <mc4fe/qmc.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    check::near(qmc::radical_inverse(1, 2), 0.5, 0, "van der Corput psi_2(1)");
    check::near(qmc::radical_inverse(6, 2), 0.375, 0, "van der Corput psi_2(6) = 0.011b");
    check::near(qmc::radical_inverse(5, 3), 7.0 / 9.0, 1e-15, "psi_3(5) = 0.21_3");

    // Sobol' first points in 3D (Joe-Kuo numbers; matches scipy.stats.qmc.Sobol(scramble=False)).
    qmc::Sobol s(3);
    std::vector<double> x(3);
    const double expect[5][3] = {{0, 0, 0}, {0.5, 0.5, 0.5}, {0.75, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.375, 0.375, 0.625}};
    bool ok = true;
    for (int i = 0; i < 5; ++i) {
        s.next(x);
        for (int j = 0; j < 3; ++j) {
            const double want = expect[i][j] == 0 ? 0x1p-33 : expect[i][j];
            ok = ok && x[j] == want;
        }
    }
    check::is_true(ok, "Sobol' first 5 points in 3D");

    // (0,m,d)-net property in 1D: each of the first 2^k points occupies a distinct cell of width 2^-k
    qmc::Sobol s1(8);
    std::vector<double> p(8);
    std::vector<std::vector<int>> cells(8, std::vector<int>(1024, 0));
    for (int i = 0; i < 1024; ++i) {
        s1.next(p);
        for (int j = 0; j < 8; ++j) cells[j][static_cast<int>(p[j] * 1024)]++;
    }
    bool strat = true;
    for (auto& c : cells) for (int v : c) strat = strat && v == 1;
    check::is_true(strat, "Sobol' 1024 points stratify each axis");

    // high dimension: integrate prod_j (1 + (u_j - 1/2)/j) = 1 in d=100 dims
    Mrg32k3a u(3);
    auto f = [](std::span<const double> xx) {
        double v = 1;
        for (std::size_t j = 0; j < xx.size(); ++j) v *= 1 + (xx[j] - 0.5) / static_cast<double>(j + 1);
        return v;
    };
    auto e = qmc::rqmc_sobol(u, 100, 4096, 16, f);
    check::within_se(e, 1.0, 4, "RQMC Sobol' 100-dim product integrand");

    // Asian option with Sobol'+Brownian bridge vs plain MC: much smaller RQMC error at equal work
    const double S0 = 100, K = 100, r = 0.05, sig = 0.2, T = 1.0;
    const int m = 32;
    auto grid = TimeGrid::uniform(T, m);
    BrownianBridge bb(grid);
    auto asian = [&](std::span<const double> uu) {
        std::vector<double> z(m), w(m), sp(m);
        qmc::to_normals(uu, z);
        bb.build(z, w);
        gbm_from_brownian({S0, r, sig}, grid, w, sp);
        double am = 0;
        for (double v : sp) am += v;
        return std::exp(-r * T) * std::max(am / m - K, 0.0);
    };
    auto rq = qmc::rqmc_sobol(u, m, 8192, 16, asian);
    RunningStats mc;
    std::vector<double> uu(m);
    for (int i = 0; i < 8192 * 16; ++i) {
        for (auto& v : uu) v = u.next_u01();
        mc.add(asian(uu));
    }
    check::within_se(rq, mc.mean(), 4, "RQMC Asian agrees with MC", 4 * mc.std_error());
    check::is_true(rq.std_error < mc.std_error() / 5, "RQMC + bridge: std error 5x below MC");

    // lattice rule (Korobov, n = 4093 prime, a = 1397 chosen ad hoc) on a smooth 4-d integrand
    qmc::KorobovLattice lat(4, 4093, 1397);
    auto g = [](std::span<const double> xx) {
        double v = 1;
        for (double t : xx) v *= 2 * t;  // integral 1
        return v;
    };
    auto le = qmc::rqmc_lattice(u, lat, 16, g);
    check::within_se(le, 1.0, 4, "shifted lattice rule 4-d");
    return check::done();
}
