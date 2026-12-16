#include <mc4fe/parallel.hpp>
#include <mc4fe/rng.hpp>
#include <mc4fe/stats.hpp>

#include "check.hpp"

int main() {
    using namespace mc4fe;
    // Lewis-Goodman-Miller: x_10000 from seed 1 is 1043618065 (Park & Miller 1988 check value).
    Lcg<> lcg(1);
    std::int32_t x = 0;
    for (int i = 0; i < 10000; ++i) x = lcg.next();
    check::is_true(x == 1043618065, "LCG minimal standard x_10000 == 1043618065");

    // MRG32k3a with seed 12345 x 6: p1 = 3023790853, p2 = 2478282264, u = (p1 - p2) / (m1 + 1).
    Mrg32k3a g({12345, 12345, 12345}, {12345, 12345, 12345});
    check::near(g.next_u01(), 545508589.0 * Mrg32k3a::norm, 1e-16, "MRG32k3a first output, seed 12345");

    // jump-ahead must match brute force
    Mrg32k3a a(42), b(42);
    for (int i = 0; i < 100'000; ++i) (void)a.next_u01();
    b.discard(100'000);
    check::is_true(a == b, "MRG32k3a discard(n) == n steps");
    Mrg32k3a c(7), d(7);
    for (int i = 0; i < 1 << 16; ++i) (void)c.next_u01();
    d.discard_pow2(16);
    check::is_true(c == d, "MRG32k3a discard_pow2(16) == 65536 steps");

    // uniform moments
    RunningStats s;
    Mrg32k3a u(1);
    for (int i = 0; i < 1'000'000; ++i) s.add(u.next_u01());
    check::near(s.mean(), 0.5, 4 * std::sqrt(1.0 / 12 / 1e6), "U(0,1) mean");
    check::near(s.variance(), 1.0 / 12, 1e-3, "U(0,1) variance");

    // parallel streams: estimate of E[U] with 4 threads is deterministic
    auto e1 = parallel_estimate(400'000, [](Mrg32k3a& gg) { return gg.next_u01(); }, Mrg32k3a{9}, 4);
    auto e2 = parallel_estimate(400'000, [](Mrg32k3a& gg) { return gg.next_u01(); }, Mrg32k3a{9}, 4);
    check::is_true(e1.mean == e2.mean, "parallel estimate reproducible");
    check::within_se(e1, 0.5, 4, "parallel E[U]");
    return check::done();
}
