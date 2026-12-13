// GoogleTest helpers shared by the book-6 suites.
#pragma once

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string_view>

/// |got - want| <= rel * |want|
#define EXPECT_REL(got, want, rel) \
  EXPECT_NEAR((got), (want), (rel) * std::abs(static_cast<double>(want)))

/// Mixed absolute/relative tolerance; NaN == NaN and equal infinities pass.
inline void ExpectClose(double got, double want, double abs_tol, double rel_tol,
                        std::string_view what) {
  if ((std::isnan(want) && std::isnan(got)) ||
      (std::isinf(want) && got == want)) {
    return;
  }
  const double tol = std::max(abs_tol, rel_tol * std::abs(want));
  EXPECT_LE(std::abs(got - want), tol)
      << what << ": got " << got << ", want " << want;
}
