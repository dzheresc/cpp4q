// Appendix A, Section 1.1: estimators, standard errors, confidence intervals.
#pragma once

#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <string>

namespace mc4fe {

/// Point estimate with its standard error (sample std-dev / sqrt(n)).
struct Estimate {
    double mean{};
    double std_error{};
    std::size_t n{};

    /// Two-sided CI from the CLT: mean +/- z * s/sqrt(n)  (A.2). z = 1.96 -> 95%.
    [[nodiscard]] constexpr double ci_low(double z = 1.96) const noexcept { return mean - z * std_error; }
    [[nodiscard]] constexpr double ci_high(double z = 1.96) const noexcept { return mean + z * std_error; }
    [[nodiscard]] bool contains(double x, double z = 1.96) const noexcept { return ci_low(z) <= x && x <= ci_high(z); }
    /// |mean - x| measured in standard errors.
    [[nodiscard]] double z_score(double x) const noexcept {
        return std_error > 0 ? std::abs(mean - x) / std_error : (mean == x ? 0.0 : std::numeric_limits<double>::infinity());
    }
    [[nodiscard]] std::string str() const { return std::format("{:.6f} +/- {:.6f} (n={})", mean, std_error, n); }
};

/// Welford's numerically stable one-pass mean/variance accumulator.
class RunningStats {
public:
    constexpr void add(double x) noexcept {
        ++n_;
        const double d = x - mean_;
        mean_ += d / static_cast<double>(n_);
        m2_ += d * (x - mean_);
    }
    /// Merge another accumulator (Chan et al. parallel formula): lets threads reduce.
    constexpr void merge(const RunningStats& o) noexcept {
        if (o.n_ == 0) return;
        const double n = static_cast<double>(n_ + o.n_);
        const double d = o.mean_ - mean_;
        mean_ += d * static_cast<double>(o.n_) / n;
        m2_ += o.m2_ + d * d * static_cast<double>(n_) * static_cast<double>(o.n_) / n;
        n_ += o.n_;
    }
    [[nodiscard]] constexpr std::size_t count() const noexcept { return n_; }
    [[nodiscard]] constexpr double mean() const noexcept { return mean_; }
    /// Unbiased sample variance s^2.
    [[nodiscard]] constexpr double variance() const noexcept { return n_ > 1 ? m2_ / static_cast<double>(n_ - 1) : 0.0; }
    [[nodiscard]] double stddev() const noexcept { return std::sqrt(variance()); }
    [[nodiscard]] double std_error() const noexcept { return n_ > 0 ? stddev() / std::sqrt(static_cast<double>(n_)) : 0.0; }
    [[nodiscard]] Estimate estimate() const noexcept { return {mean_, std_error(), n_}; }

private:
    std::size_t n_{0};
    double mean_{0.0};
    double m2_{0.0};
};

/// One-pass covariance of pairs (X, Y): used for control-variate coefficients (4.1).
class RunningCovariance {
public:
    constexpr void add(double x, double y) noexcept {
        ++n_;
        const double n = static_cast<double>(n_);
        const double dx = x - mx_;
        mx_ += dx / n;
        my_ += (y - my_) / n;
        cxy_ += dx * (y - my_);
        const double dxx = x - mx_;
        cxx_ += dx * dxx;
    }
    [[nodiscard]] constexpr std::size_t count() const noexcept { return n_; }
    [[nodiscard]] constexpr double mean_x() const noexcept { return mx_; }
    [[nodiscard]] constexpr double mean_y() const noexcept { return my_; }
    [[nodiscard]] constexpr double cov() const noexcept { return n_ > 1 ? cxy_ / static_cast<double>(n_ - 1) : 0.0; }
    [[nodiscard]] constexpr double var_x() const noexcept { return n_ > 1 ? cxx_ / static_cast<double>(n_ - 1) : 0.0; }

private:
    std::size_t n_{0};
    double mx_{0}, my_{0}, cxy_{0}, cxx_{0};
};

/// Work-normalised efficiency (Section 1.1.3): smaller sigma^2 * cost is better.
[[nodiscard]] inline double efficiency_ratio(double var_a, double cost_a, double var_b, double cost_b) noexcept {
    return (var_a * cost_a) / (var_b * cost_b);
}

}  // namespace mc4fe
