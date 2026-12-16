// Tiny dependency-free test harness. Statistical checks compare an Estimate with a known value
// in units of standard error; seeds are fixed so the tests are deterministic.
#pragma once
#include <cmath>
#include <cstdlib>
#include <print>
#include <source_location>
#include <string_view>

#include <mc4fe/stats.hpp>

namespace check {
inline int failures = 0;
inline void report(bool ok, std::string_view what, std::source_location loc = std::source_location::current()) {
    if (!ok) {
        ++failures;
        std::println(stderr, "FAIL {}:{}  {}", loc.file_name(), loc.line(), what);
    }
}
inline void near(double got, double want, double tol, std::string_view what,
                 std::source_location loc = std::source_location::current()) {
    const bool ok = std::abs(got - want) <= tol;
    std::println("{:<48} got {:.8f} want {:.8f} tol {:.2e} {}", what, got, want, tol, ok ? "ok" : "FAIL");
    report(ok, what, loc);
}
/// |estimate - want| <= k standard errors (+ an optional absolute bias allowance)
inline void within_se(const mc4fe::Estimate& e, double want, double k, std::string_view what, double bias = 0.0,
                      std::source_location loc = std::source_location::current()) {
    const bool ok = std::abs(e.mean - want) <= k * e.std_error + bias;
    std::println("{:<48} est {:.6f} +/- {:.6f}  want {:.6f}  ({:.2f} se) {}", what, e.mean, e.std_error, want,
                 e.z_score(want), ok ? "ok" : "FAIL");
    report(ok, what, loc);
}
inline void is_true(bool c, std::string_view what, std::source_location loc = std::source_location::current()) {
    std::println("{:<48} {}", what, c ? "ok" : "FAIL");
    report(c, what, loc);
}
inline int done() {
    if (failures) std::println(stderr, "{} check(s) failed", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
}  // namespace check
