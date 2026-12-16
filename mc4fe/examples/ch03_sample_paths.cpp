// Chapter 3: Brownian constructions, GBM, short-rate models, jumps and the LIBOR market model.
#include <mc4fe/mc4fe.hpp>
#include <print>

int main() {
    using namespace mc4fe;
    // PCA of a 32-step Brownian path (Fig. 3.4): how much variance do the first k factors capture?
    auto grid = TimeGrid::uniform(1.0, 32);
    BrownianPca pca(grid);
    double tot = 0, cum = 0;
    for (double l : pca.eigenvalues()) tot += l;
    std::println("Brownian PCA, 32 steps: cumulative explained variance");
    for (int k = 0; k < 5; ++k) {
        cum += pca.eigenvalues()[k];
        std::println("  {} factor(s): {:6.2f}%", k + 1, 100 * cum / tot);
    }

    Mrg32k3a u(3);
    // CIR: exact vs Euler for one large step (Fig. 3.6)
    Cir cir{0.2, 0.05, 0.1};
    RunningStats ex, eu;
    for (int i = 0; i < 1'000'000; ++i) {
        ex.add(cir.step_exact(0.04, 1.0, u));
        eu.add(cir.step_euler(0.04, 1.0, std_normal(u)));
    }
    std::println("\nCIR one step h=1: E[r] exact {:.6f} | exact-sampling {} | Euler {}", 0.05 - 0.01 * std::exp(-0.2), ex.estimate().str(),
                 eu.estimate().str());

    // Bonds: Vasicek and CIR closed forms (3.3, 3.4.3)
    std::println("Vasicek B(0,5) = {:.6f}, CIR B(0,5) = {:.6f}", analytic::vasicek_bond(0.04, 0.2, 0.05, 0.01, 5),
                 analytic::cir_bond(0.04, 0.2, 0.05, 0.1, 5));

    // Merton jump diffusion
    MertonJumpDiffusion mj{100, 0.05, 0.0, 0.2, 1.0, -0.1, 0.15};
    RunningStats c;
    std::vector<double> s(1);
    auto g1 = TimeGrid::uniform(1.0, 1);
    for (int i = 0; i < 1'000'000; ++i) {
        mj.path(g1, u, s);
        c.add(std::exp(-0.05) * std::max(s[0] - 100, 0.0));
    }
    std::println("\nMerton jump-diffusion call: MC {} | series {:.6f}", c.estimate().str(),
                 analytic::merton_jump_call(100, 100, 0.05, 0.2, 1.0, 1.0, -0.1, 0.15));

    // LIBOR market model: caplet prices vs Black (Section 3.7)
    const std::size_t N = 21;
    std::vector<double> T(N + 1);
    for (std::size_t i = 0; i <= N; ++i) T[i] = 0.5 * static_cast<double>(i);
    Matrix vol(N, 1, 0.2);
    LiborMarketModel lmm(T, std::vector<double>(N, 0.06), vol);
    std::vector<double> z(lmm.normals_per_path());
    Matrix L;
    std::vector<RunningStats> cap(N);
    for (int i = 0; i < 100'000; ++i) {
        fill_normals(u, z);
        lmm.simulate(z, L);
        for (std::size_t k = 1; k < N; ++k) cap[k].add(lmm.deflated_caplet(L, k, 0.06));
    }
    std::println("\nLMM (20 semiannual forwards, flat 6%, 20% vol), ATM caplets:");
    std::println("  {:>3} {:>10} {:>12} {:>10}", "n", "Black", "MC", "se");
    for (std::size_t k : {1ul, 5ul, 10ul, 15ul, 20ul})
        std::println("  {:>3} {:>10.6f} {:>12.6f} {:>10.6f}", k,
                     analytic::black_caplet(lmm.bond0(k + 1), 0.5, 0.06, 0.06, 0.2, T[k]), cap[k].mean(), cap[k].std_error());
}
