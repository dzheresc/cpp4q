// core/optimize.h - derivative-free minimiser and 1-D root finding used by the
// likelihood fits (GARCH family Sec. 1.5/1.10, ARIMA CSS Sec. 1.4, GPD
// Sec. 2.4), yield solving (Sec. 3.2) and reverse stress searches (Sec. 5.9).
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

#include "core/core.h"

namespace cpp4q::mrm::opt {

struct MinimizeResult {
  Vector x;
  double value;
  int iterations;
  bool converged;
};

struct NelderMeadOptions {
  int max_iterations = 20000;
  double f_tolerance = 1e-12;
  double x_tolerance = 1e-10;
  double initial_step = 0.1;
  int restarts =
      2;  // restart from the optimum: cheap insurance against simplex collapse
};

/// Nelder-Mead simplex with the standard (1, 2, 0.5, 0.5) coefficients.
template <Objective F>
[[nodiscard]] MinimizeResult nelder_mead(F&& f, Vector x0,
                                         NelderMeadOptions o = {}) {
  const std::size_t n = x0.size();
  auto eval = [&](const Vector& x) {
    const double v = f(ConstSpan{x});
    return std::isfinite(v) ? v : std::numeric_limits<double>::max();
  };
  MinimizeResult best{x0, eval(x0), 0, false};
  for (int round = 0; round <= o.restarts; ++round) {
    std::vector<Vector> s(n + 1, best.x);
    for (std::size_t i = 0; i < n; ++i) {
      const double h =
          s[i + 1][i] != 0.0 ? o.initial_step * std::abs(s[i + 1][i]) : 0.00025;
      s[i + 1][i] += h;
    }
    Vector fv(n + 1);
    std::ranges::transform(s, fv.begin(), eval);
    int it = 0;
    bool converged = false;
    std::vector<std::size_t> idx(n + 1);
    for (; it < o.max_iterations; ++it) {
      std::iota(idx.begin(), idx.end(), 0);
      std::ranges::sort(idx, {}, [&](std::size_t i) { return fv[i]; });
      const std::size_t lo = idx.front(), hi = idx.back(), nh = idx[n - 1];
      double xspread = 0.0;
      for (std::size_t i = 0; i <= n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          xspread = std::max(xspread, std::abs(s[i][j] - s[lo][j]));
      if (std::abs(fv[hi] - fv[lo]) <=
              o.f_tolerance * (std::abs(fv[lo]) + 1e-20) &&
          xspread <= o.x_tolerance * (1.0 + std::abs(s[lo][0]))) {
        converged = true;
        break;
      }
      Vector c(n, 0.0);
      for (std::size_t i = 0; i <= n; ++i)
        if (i != hi)
          for (std::size_t j = 0; j < n; ++j)
            c[j] += s[i][j] / static_cast<double>(n);
      auto along = [&](double t) {
        Vector x(n);
        for (std::size_t j = 0; j < n; ++j) x[j] = c[j] + t * (s[hi][j] - c[j]);
        return x;
      };
      Vector xr = along(-1.0);
      const double fr = eval(xr);
      if (fr < fv[lo]) {
        Vector xe = along(-2.0);
        const double fe = eval(xe);
        if (fe < fr) {
          s[hi] = std::move(xe);
          fv[hi] = fe;
        } else {
          s[hi] = std::move(xr);
          fv[hi] = fr;
        }
      } else if (fr < fv[nh]) {
        s[hi] = std::move(xr);
        fv[hi] = fr;
      } else {
        const bool outside = fr < fv[hi];
        Vector xc = along(outside ? -0.5 : 0.5);
        const double fc = eval(xc);
        if (fc < (outside ? fr : fv[hi])) {
          s[hi] = std::move(xc);
          fv[hi] = fc;
        } else {
          for (std::size_t i = 0; i <= n; ++i) {
            if (i == lo) continue;
            for (std::size_t j = 0; j < n; ++j)
              s[i][j] = s[lo][j] + 0.5 * (s[i][j] - s[lo][j]);
            fv[i] = eval(s[i]);
          }
        }
      }
    }
    const auto lo =
        static_cast<std::size_t>(std::ranges::min_element(fv) - fv.begin());
    const bool improved = fv[lo] < best.value - 1e-14 * std::abs(best.value);
    best = {s[lo], fv[lo], best.iterations + it, converged};
    if (round > 0 && !improved) break;
  }
  return best;
}

/// Bisection + secant (Brent-lite) root finder on a bracketing interval.
template <RealFunction F>
[[nodiscard]] Result<double> find_root(F&& f, double lo, double hi,
                                       double tol = 1e-12, int max_iter = 200) {
  double flo = f(lo), fhi = f(hi);
  if (flo == 0.0) return lo;
  if (fhi == 0.0) return hi;
  if (std::signbit(flo) == std::signbit(fhi))
    return fail("find_root: interval does not bracket a root");
  for (int i = 0; i < max_iter; ++i) {
    double mid = hi - fhi * (hi - lo) / (fhi - flo);  // secant guess
    if (!(mid > std::min(lo, hi) && mid < std::max(lo, hi)) || i % 3 == 2)
      mid = 0.5 * (lo + hi);
    const double fm = f(mid);
    if (fm == 0.0 || std::abs(hi - lo) < tol) return mid;
    if (std::signbit(fm) == std::signbit(flo)) {
      lo = mid;
      flo = fm;
    } else {
      hi = mid;
      fhi = fm;
    }
  }
  return 0.5 * (lo + hi);
}

}  // namespace cpp4q::mrm::opt
