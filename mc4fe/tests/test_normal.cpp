#include <mc4fe/distributions.hpp>
#include <mc4fe/linalg.hpp>
#include <mc4fe/normal.hpp>
#include <mc4fe/stats.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    // Beasley-Springer-Moro accuracy (book: ~3e-9 on [Phi(-7), Phi(7)])
    double max_err = 0, max_err_newton = 0;
    // Restrict to x <= 4.5: for larger x, u = Phi(x) is so close to 1 that rounding of u itself
    // (not the approximation) dominates the error in x.
    for (double x = -7; x <= 4.5; x += 0.001) {
        const double u = norm_cdf(x);
        max_err = std::max(max_err, std::abs(inv_norm_bsm(u) - x));
        max_err_newton = std::max(max_err_newton, std::abs(inv_norm(u) - x));
    }
    check::near(max_err, 0, 3.0e-9, "BSM max |Phi^-1(Phi(x)) - x| on [-7,4.5]");
    check::near(max_err_newton, 0, 1e-11, "BSM + Newton max error (limited by rounding of u)");
    double hmax = 0;
    for (double x = -6; x <= 6; x += 0.001) hmax = std::max(hmax, std::abs(norm_cdf_hastings(x) - norm_cdf(x)));
    check::near(hmax, 0, 7.5e-8, "Hastings cdf max error");

    Mrg32k3a u(2024);
    auto moments = [&](auto&& gen, std::string_view name) {
        RunningStats m1, m2;
        for (int i = 0; i < 400'000; ++i) {
            const double z = gen();
            m1.add(z);
            m2.add(z * z);
        }
        check::within_se(m1.estimate(), 0.0, 4, std::string(name) + " mean");
        check::within_se(m2.estimate(), 1.0, 4, std::string(name) + " E[Z^2]");
    };
    NormalGenerator<Mrg32k3a, NormalMethod::Inverse> ni(u);
    NormalGenerator<Mrg32k3a, NormalMethod::BoxMuller> nb(u);
    NormalGenerator<Mrg32k3a, NormalMethod::MarsagliaPolar> np(u);
    moments(ni, "inverse");
    moments(nb, "Box-Muller");
    moments(np, "Marsaglia polar");
    moments([&] { return dist::normal_acceptance_rejection(u); }, "acceptance-rejection");

    // Cholesky and multivariate normal covariance
    Matrix S(3, 3);
    const double v[9] = {4, 1.2, 0.4, 1.2, 1, 0.3, 0.4, 0.3, 2};
    for (int i = 0; i < 9; ++i) S(i / 3, i % 3) = v[i];
    auto L = cholesky(S).value();
    auto LLt = L * L.transpose();
    double e = 0;
    for (int i = 0; i < 9; ++i) e = std::max(e, std::abs(LLt(i / 3, i % 3) - v[i]));
    check::near(e, 0, 1e-12, "Cholesky L L^T == Sigma");
    auto A = pca_factor(S);
    auto AAt = A * A.transpose();
    e = 0;
    for (int i = 0; i < 9; ++i) e = std::max(e, std::abs(AAt(i / 3, i % 3) - v[i]));
    check::near(e, 0, 1e-10, "PCA A A^T == Sigma");
    check::is_true(!cholesky(Matrix(2, 2, 1.0)).has_value(), "Cholesky rejects singular matrix");

    // samplers
    RunningStats g, c2, nc, po, ig;
    for (int i = 0; i < 200'000; ++i) {
        g.add(dist::gamma(u, 0.4));
        c2.add(dist::chi_square(u, 3.5));
        nc.add(dist::noncentral_chi_square(u, 0.7, 2.0));
        po.add(dist::poisson(u, 3.3));
        ig.add(dist::inverse_gaussian(u, 1.5, 2.0));
    }
    check::within_se(g.estimate(), 0.4, 4, "Gamma(0.4) mean");
    check::within_se(c2.estimate(), 3.5, 4, "chi2(3.5) mean");
    check::within_se(nc.estimate(), 2.7, 4, "noncentral chi2(0.7, 2) mean = nu + lambda");
    check::near(nc.variance(), 2 * (0.7 + 2 * 2.0), 0.15, "noncentral chi2 variance = 2(nu + 2 lambda)");
    check::within_se(po.estimate(), 3.3, 4, "Poisson(3.3) mean");
    check::within_se(ig.estimate(), 1.5, 4, "IG(1.5, 2) mean");
    return check::done();
}
