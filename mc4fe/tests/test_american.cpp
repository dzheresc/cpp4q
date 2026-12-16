#include <mc4fe/american.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe::american;
    // Bermudan put, 10 exercise dates (Longstaff-Schwartz style example).
    BermudanPut o{36, 40, 0.06, 0.2, 1.0, 10};
    const double ref = binomial_bermudan_put(o, 400);
    std::println("binomial Bermudan reference: {:.5f}", ref);
    mc4fe::Mrg32k3a u(2718);
    auto pol = lsm_fit(o, u, 100'000);
    auto low = lsm_price(pol, o, u, 200'000);
    check::is_true(low.mean < ref + 3 * low.std_error, "LSM (out-of-sample) is a lower bound");
    check::within_se(low, ref, 4, "LSM close to reference", 0.02);
    auto up = duality_upper(pol, o, u, 400, 200);
    check::is_true(up.mean > ref - 3 * up.std_error, "duality estimate is an upper bound");
    check::is_true(up.mean - low.mean < 0.1, "duality gap < 0.10");

    // random tree on 3 exercise dates
    BermudanPut o3{36, 40, 0.06, 0.2, 1.0, 3};
    const double ref3 = binomial_bermudan_put(o3, 2000);
    mc4fe::RunningStats hi, lo;
    for (int t = 0; t < 200; ++t) {
        auto e = random_tree(o3, u, 30);
        hi.add(e.high);
        lo.add(e.low);
    }
    std::println("tree: high {:.4f} +/- {:.4f}, low {:.4f} +/- {:.4f}, ref {:.4f}", hi.mean(), hi.std_error(), lo.mean(),
                 lo.std_error(), ref3);
    check::is_true(hi.mean() > lo.mean(), "tree high > low");
    check::is_true(hi.mean() + 3 * hi.std_error() > ref3 && lo.mean() - 3 * lo.std_error() < ref3, "tree estimators bracket the price");
    return check::done();
}
