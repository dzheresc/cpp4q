#include <mc4fe/analytic.hpp>
#include <mc4fe/paths.hpp>
#include <mc4fe/rng.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    Mrg32k3a u(11);
    // Bridge, PCA and random walk all produce W with Cov = min(s,t); check Var W(t_i) and Cov.
    auto g = TimeGrid({0.1, 0.25, 0.3, 0.6, 0.65, 1.0, 1.7});
    BrownianBridge bb(g);
    BrownianPca pca(g);
    const std::size_t n = g.size();
    std::vector<double> z(n), w1(n), w2(n), w3(n);
    std::vector<RunningStats> v1(n), v2(n), v3(n);
    RunningStats cov_bb;
    for (int k = 0; k < 200'000; ++k) {
        fill_normals(u, z);
        brownian_random_walk(g, z, w1);
        bb.build(z, w2);
        pca.build(z, w3);
        for (std::size_t i = 0; i < n; ++i) {
            v1[i].add(w1[i] * w1[i]);
            v2[i].add(w2[i] * w2[i]);
            v3[i].add(w3[i] * w3[i]);
        }
        cov_bb.add(w2[1] * w2[4]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        check::within_se(v1[i].estimate(), g[i], 4, std::format("random walk Var W(t{})", i));
        check::within_se(v2[i].estimate(), g[i], 4, std::format("bridge Var W(t{})", i));
        check::within_se(v3[i].estimate(), g[i], 4, std::format("PCA Var W(t{})", i));
    }
    check::within_se(cov_bb.estimate(), 0.25, 4, "bridge Cov(W(.25), W(.65))");
    // Bridge with z[0] only -> W(T) = sqrt(T) z0 exactly
    std::vector<double> e(n, 0.0);
    e[0] = 1.0;
    bb.build(e, w2);
    check::near(w2[n - 1], std::sqrt(1.7), 1e-14, "bridge first normal fixes W(T)");
    // PCA: eigenvalues of min(t_i,t_j) on a uniform grid (3.29): t_n/(4 sin^2((2i-1)pi/(2(2n+1))))... check sum = trace
    double tr = 0, sum_l = 0;
    for (std::size_t i = 0; i < n; ++i) tr += g[i];
    for (double l : pca.eigenvalues()) sum_l += l;
    check::near(sum_l, tr, 1e-10, "PCA eigenvalues sum to trace");

    // GBM: martingale E[e^{-rT} S_T] = S0
    GbmParams p{100, 0.05, 0.3};
    RunningStats disc;
    auto grid = TimeGrid::uniform(1.0, 12);
    std::vector<double> s(12), zz(12);
    for (int k = 0; k < 200'000; ++k) {
        fill_normals(u, zz);
        gbm_path(p, grid, zz, s);
        disc.add(std::exp(-0.05) * s.back());
    }
    check::within_se(disc.estimate(), 100.0, 4, "GBM discounted martingale");

    // Vasicek bond by simulation (fine grid, trapezoid) vs closed form
    Vasicek vas{0.2, 0.05, 0.01};
    RunningStats bond;
    const int steps = 50;
    for (int k = 0; k < 40'000; ++k) {
        double r = 0.04, integral = 0, h = 2.0 / steps;
        for (int i = 0; i < steps; ++i) {
            const double rn = vas.step(r, h, std_normal(u));
            integral += 0.5 * (r + rn) * h;
            r = rn;
        }
        bond.add(std::exp(-integral));
    }
    check::within_se(bond.estimate(), analytic::vasicek_bond(0.04, 0.2, 0.05, 0.01, 2.0), 4, "Vasicek bond", 2e-5);

    // CIR exact transition: E[r(T)] = b + (r0 - b) e^{-alpha T}
    for (double sigma : {0.1, 0.25}) {  // d > 1 and d <= 1 branches
        Cir cir{0.2, 0.05, sigma};
        RunningStats rT;
        for (int k = 0; k < 200'000; ++k) rT.add(cir.step_exact(0.04, 3.0, u));
        check::within_se(rT.estimate(), 0.05 + (0.04 - 0.05) * std::exp(-0.6), 4,
                         std::format("CIR exact mean, d = {:.2f}", cir.dof()));
    }
    // CIR bond price with exact sampling on a grid
    Cir cir{0.3, 0.05, 0.1};
    RunningStats cb;
    for (int k = 0; k < 40'000; ++k) {
        double r = 0.04, integral = 0, h = 2.0 / steps;
        for (int i = 0; i < steps; ++i) {
            const double rn = cir.step_exact(r, h, u);
            integral += 0.5 * (r + rn) * h;
            r = rn;
        }
        cb.add(std::exp(-integral));
    }
    check::within_se(cb.estimate(), analytic::cir_bond(0.04, 0.3, 0.05, 0.1, 2.0), 4, "CIR bond", 2e-5);

    // Merton jump diffusion call vs series formula
    MertonJumpDiffusion mj{100, 0.05, 0.0, 0.2, 1.0, -0.1, 0.15};
    RunningStats call;
    auto g1 = TimeGrid::uniform(1.0, 1);
    std::vector<double> s1(1);
    for (int k = 0; k < 400'000; ++k) {
        mj.path(g1, u, s1);
        call.add(std::exp(-0.05) * std::max(s1[0] - 100.0, 0.0));
    }
    check::within_se(call.estimate(), analytic::merton_jump_call(100, 100, 0.05, 0.2, 1.0, 1.0, -0.1, 0.15), 4, "Merton jump call");

    // Variance gamma: risk-neutral forward
    VarianceGamma vg{100, 0.05, 0.0, 0.2, 0.3, -0.15};
    RunningStats fwd;
    auto g4 = TimeGrid::uniform(1.0, 4);
    std::vector<double> s4(4);
    for (int k = 0; k < 200'000; ++k) {
        vg.path(g4, u, s4);
        fwd.add(std::exp(-0.05) * s4.back());
    }
    check::within_se(fwd.estimate(), 100.0, 4, "VG discounted martingale");
    return check::done();
}
