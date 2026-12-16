// Minimal dense linear algebra needed by the book's algorithms:
//   Cholesky factorisation (Fig. 2.16), symmetric eigen-decomposition (PCA, Section 2.3.3),
//   and least squares (regression for American options, Section 8.6).
// Deliberately small and dependency-free; swap in Eigen/BLAS for production sizes.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <expected>
#include <numeric>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace mc4fe {

/// Row-major dense matrix.
class Matrix {
public:
    Matrix() = default;
    Matrix(std::size_t rows, std::size_t cols, double v = 0.0) : r_{rows}, c_{cols}, a_(rows * cols, v) {}
    static Matrix identity(std::size_t n) {
        Matrix m(n, n);
        for (std::size_t i = 0; i < n; ++i) m(i, i) = 1.0;
        return m;
    }
    [[nodiscard]] std::size_t rows() const noexcept { return r_; }
    [[nodiscard]] std::size_t cols() const noexcept { return c_; }
    double& operator()(std::size_t i, std::size_t j) noexcept { return a_[i * c_ + j]; }
    double operator()(std::size_t i, std::size_t j) const noexcept { return a_[i * c_ + j]; }
    // C++23 multidimensional subscript.
    double& operator[](std::size_t i, std::size_t j) noexcept { return a_[i * c_ + j]; }
    double operator[](std::size_t i, std::size_t j) const noexcept { return a_[i * c_ + j]; }
    [[nodiscard]] std::span<double> row(std::size_t i) noexcept { return {a_.data() + i * c_, c_}; }
    [[nodiscard]] std::span<const double> row(std::size_t i) const noexcept { return {a_.data() + i * c_, c_}; }
    [[nodiscard]] std::span<const double> data() const noexcept { return a_; }

    /// y = A x
    void multiply(std::span<const double> x, std::span<double> y) const noexcept {
        assert(x.size() == c_ && y.size() == r_);
        for (std::size_t i = 0; i < r_; ++i) {
            const double* ai = a_.data() + i * c_;
            y[i] = std::inner_product(ai, ai + c_, x.begin(), 0.0);
        }
    }
    /// y = L x for lower-triangular L (skips the zero upper part: n(n+1)/2 multiplies, Section 2.3.3).
    void multiply_lower(std::span<const double> x, std::span<double> y) const noexcept {
        for (std::size_t i = 0; i < r_; ++i) {
            const double* ai = a_.data() + i * c_;
            y[i] = std::inner_product(ai, ai + i + 1, x.begin(), 0.0);
        }
    }
    [[nodiscard]] Matrix transpose() const {
        Matrix t(c_, r_);
        for (std::size_t i = 0; i < r_; ++i)
            for (std::size_t j = 0; j < c_; ++j) t(j, i) = (*this)(i, j);
        return t;
    }
    friend Matrix operator*(const Matrix& a, const Matrix& b) {
        assert(a.c_ == b.r_);
        Matrix c(a.r_, b.c_);
        for (std::size_t i = 0; i < a.r_; ++i)
            for (std::size_t k = 0; k < a.c_; ++k) {
                const double aik = a(i, k);
                for (std::size_t j = 0; j < b.c_; ++j) c(i, j) += aik * b(k, j);
            }
        return c;
    }

private:
    std::size_t r_{0}, c_{0};
    std::vector<double> a_;
};

/// Cholesky factor A = L L^T (Fig. 2.16). Returns an error if A is not positive definite.
[[nodiscard]] inline std::expected<Matrix, std::string> cholesky(const Matrix& sigma) {
    const std::size_t d = sigma.rows();
    if (sigma.cols() != d) return std::unexpected("cholesky: matrix not square");
    Matrix L(d, d);
    for (std::size_t j = 0; j < d; ++j) {
        double s = sigma(j, j);
        for (std::size_t k = 0; k < j; ++k) s -= L(j, k) * L(j, k);
        if (s <= 0.0) return std::unexpected("cholesky: matrix not positive definite");
        L(j, j) = std::sqrt(s);
        for (std::size_t i = j + 1; i < d; ++i) {
            double v = sigma(i, j);
            for (std::size_t k = 0; k < j; ++k) v -= L(i, k) * L(j, k);
            L(i, j) = v / L(j, j);
        }
    }
    return L;
}

struct EigenDecomposition {
    std::vector<double> values;  ///< sorted descending
    Matrix vectors;              ///< column k is the eigenvector for values[k]
};

/// Cyclic Jacobi eigen-decomposition for a symmetric matrix. O(n^3) per sweep; fine for n <= ~200.
[[nodiscard]] inline EigenDecomposition symmetric_eigen(Matrix a, int max_sweeps = 100) {
    const std::size_t n = a.rows();
    Matrix v = Matrix::identity(n);
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += a(p, q) * a(p, q);
        if (off < 1e-24) break;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                if (std::abs(a(p, q)) < 1e-300) continue;
                const double theta = (a(q, q) - a(p, p)) / (2.0 * a(p, q));
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (std::size_t k = 0; k < n; ++k) {  // A <- J^T A J
                    const double akp = a(k, p), akq = a(k, q);
                    a(k, p) = c * akp - s * akq;
                    a(k, q) = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double apk = a(p, k), aqk = a(q, k);
                    a(p, k) = c * apk - s * aqk;
                    a(q, k) = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double vkp = v(k, p), vkq = v(k, q);
                    v(k, p) = c * vkp - s * vkq;
                    v(k, q) = s * vkp + c * vkq;
                }
            }
    }
    std::vector<std::size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::ranges::sort(idx, [&](std::size_t i, std::size_t j) { return a(i, i) > a(j, j); });
    EigenDecomposition e{std::vector<double>(n), Matrix(n, n)};
    for (std::size_t k = 0; k < n; ++k) {
        e.values[k] = a(idx[k], idx[k]);
        for (std::size_t i = 0; i < n; ++i) e.vectors(i, k) = v(i, idx[k]);
    }
    return e;
}

/// Solve the normal equations (X^T X) beta = X^T y via Cholesky, given accumulated X^T X and X^T y.
/// A tiny ridge term keeps ill-conditioned polynomial bases solvable.
[[nodiscard]] inline std::vector<double> solve_spd(Matrix xtx, std::vector<double> xty, double ridge = 1e-12) {
    const std::size_t k = xtx.rows();
    double tr = 0;
    for (std::size_t i = 0; i < k; ++i) tr += xtx(i, i);
    for (std::size_t i = 0; i < k; ++i) xtx(i, i) += ridge * (tr / static_cast<double>(k) + 1.0);
    auto L = cholesky(xtx);
    if (!L) return std::vector<double>(k, 0.0);
    std::vector<double> z(k), beta(k);
    for (std::size_t i = 0; i < k; ++i) {  // forward
        double s = xty[i];
        for (std::size_t j = 0; j < i; ++j) s -= (*L)(i, j) * z[j];
        z[i] = s / (*L)(i, i);
    }
    for (std::size_t i = k; i-- > 0;) {  // backward
        double s = z[i];
        for (std::size_t j = i + 1; j < k; ++j) s -= (*L)(j, i) * beta[j];
        beta[i] = s / (*L)(i, i);
    }
    return beta;
}

/// Accumulator for least-squares regression y ~ sum_k beta_k psi_k(x).
class LeastSquares {
public:
    explicit LeastSquares(std::size_t k) : xtx_(k, k), xty_(k, 0.0) {}
    void add(std::span<const double> psi, double y) {
        const std::size_t k = xty_.size();
        for (std::size_t i = 0; i < k; ++i) {
            xty_[i] += psi[i] * y;
            for (std::size_t j = 0; j < k; ++j) xtx_(i, j) += psi[i] * psi[j];
        }
        ++n_;
    }
    [[nodiscard]] std::size_t count() const noexcept { return n_; }
    [[nodiscard]] std::vector<double> solve() const { return solve_spd(xtx_, xty_); }

private:
    Matrix xtx_;
    std::vector<double> xty_;
    std::size_t n_{0};
};

}  // namespace mc4fe
