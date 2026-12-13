// core/linalg.h - the small dense linear algebra a risk engine needs:
// covariance quadratic forms (Sec. 2.2, 4.2), Cholesky for correlated draws
// (Sec. 2.8, 4.4), symmetric eigen-decomposition for PCA (Sec. 4.3) and tiny
// linear solves for hedge design (Sec. 3.8, 4.9).
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <initializer_list>
#include <numeric>
#include <ranges>
#include <utility>

#include "core/core.h"

namespace cpp4q::mrm {

/// Row-major dense matrix. Deliberately minimal: value semantics,
/// bounds-checked in debug builds, contiguous storage exposed as spans for row
/// access.
class Matrix {
 public:
  Matrix() = default;
  Matrix(std::size_t rows, std::size_t cols, double fill = 0.0)
      : r_{rows}, c_{cols}, a_(rows * cols, fill) {}
  Matrix(std::initializer_list<std::initializer_list<double>> init)
      : r_{init.size()}, c_{init.size() ? init.begin()->size() : 0} {
    a_.reserve(r_ * c_);
    for (auto& row : init) {
      if (row.size() != c_) throw std::invalid_argument("ragged initializer");
      a_.insert(a_.end(), row.begin(), row.end());
    }
  }
  static Matrix identity(std::size_t n) {
    Matrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) m(i, i) = 1.0;
    return m;
  }
  static Matrix diagonal(ConstSpan d) {
    Matrix m(d.size(), d.size());
    for (std::size_t i = 0; i < d.size(); ++i) m(i, i) = d[i];
    return m;
  }

  [[nodiscard]] std::size_t rows() const noexcept { return r_; }
  [[nodiscard]] std::size_t cols() const noexcept { return c_; }
  [[nodiscard]] bool square() const noexcept { return r_ == c_; }

  // C++23 multidimensional subscript.
  double& operator[](std::size_t i, std::size_t j) {
    assert(i < r_ && j < c_);
    return a_[i * c_ + j];
  }
  double operator[](std::size_t i, std::size_t j) const {
    assert(i < r_ && j < c_);
    return a_[i * c_ + j];
  }
  double& operator()(std::size_t i, std::size_t j) { return (*this)[i, j]; }
  double operator()(std::size_t i, std::size_t j) const {
    return (*this)[i, j];
  }

  [[nodiscard]] std::span<double> row(std::size_t i) {
    return {a_.data() + i * c_, c_};
  }
  [[nodiscard]] ConstSpan row(std::size_t i) const {
    return {a_.data() + i * c_, c_};
  }
  [[nodiscard]] Vector col(std::size_t j) const {
    Vector v(r_);
    for (std::size_t i = 0; i < r_; ++i) v[i] = (*this)[i, j];
    return v;
  }
  [[nodiscard]] ConstSpan data() const noexcept { return a_; }

  [[nodiscard]] Matrix transpose() const {
    Matrix t(c_, r_);
    for (std::size_t i = 0; i < r_; ++i)
      for (std::size_t j = 0; j < c_; ++j) t[j, i] = (*this)[i, j];
    return t;
  }

  friend Matrix operator*(const Matrix& a, const Matrix& b) {
    if (a.c_ != b.r_)
      throw std::invalid_argument("matrix product: shape mismatch");
    Matrix m(a.r_, b.c_);
    for (std::size_t i = 0; i < a.r_; ++i)
      for (std::size_t k = 0; k < a.c_; ++k) {
        const double aik = a[i, k];
        for (std::size_t j = 0; j < b.c_; ++j) m[i, j] += aik * b[k, j];
      }
    return m;
  }
  friend Vector operator*(const Matrix& a, ConstSpan x) {
    if (a.c_ != x.size())
      throw std::invalid_argument("matrix-vector: shape mismatch");
    Vector y(a.r_, 0.0);
    for (std::size_t i = 0; i < a.r_; ++i)
      y[i] = std::inner_product(x.begin(), x.end(), a.row(i).begin(), 0.0);
    return y;
  }
  friend Matrix operator*(double s, Matrix m) {
    for (auto& v : m.a_) v *= s;
    return m;
  }
  friend Matrix operator+(Matrix a, const Matrix& b) {
    if (a.r_ != b.r_ || a.c_ != b.c_)
      throw std::invalid_argument("matrix sum: shape mismatch");
    for (std::size_t i = 0; i < a.a_.size(); ++i) a.a_[i] += b.a_[i];
    return a;
  }

 private:
  std::size_t r_{0}, c_{0};
  Vector a_;
};

[[nodiscard]] inline double dot(ConstSpan a, ConstSpan b) {
  if (a.size() != b.size()) throw std::invalid_argument("dot: size mismatch");
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

/// w' S w
[[nodiscard]] inline double quadratic_form(const Matrix& s, ConstSpan w) {
  return dot(w, s * w);
}

/// Lower-triangular Cholesky factor of a symmetric positive-definite matrix.
[[nodiscard]] inline Result<Matrix> cholesky(const Matrix& a) {
  if (!a.square()) return fail("cholesky: matrix not square");
  const std::size_t n = a.rows();
  Matrix l(n, n);
  for (std::size_t j = 0; j < n; ++j) {
    double d = a[j, j];
    for (std::size_t k = 0; k < j; ++k) d -= square(l[j, k]);
    if (d <= 0.0) return fail("cholesky: matrix not positive definite");
    l[j, j] = std::sqrt(d);
    for (std::size_t i = j + 1; i < n; ++i) {
      double s = a[i, j];
      for (std::size_t k = 0; k < j; ++k) s -= l[i, k] * l[j, k];
      l[i, j] = s / l[j, j];
    }
  }
  return l;
}

/// Eigen-decomposition of a symmetric matrix, eigenvalues sorted descending.
struct SymmetricEigen {
  Vector values;   // lambda_1 >= lambda_2 >= ...
  Matrix vectors;  // column k is the eigenvector of values[k]
};

/// Cyclic Jacobi rotations: slow for big n but exact to machine precision and
/// ideal for the 3-20 factor covariance matrices of a curve PCA.
[[nodiscard]] inline SymmetricEigen eigen_symmetric(Matrix a,
                                                    int max_sweeps = 100) {
  if (!a.square())
    throw std::invalid_argument("eigen_symmetric: matrix not square");
  const std::size_t n = a.rows();
  Matrix v = Matrix::identity(n);
  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    double off = 0.0;
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = p + 1; q < n; ++q) off += square(a[p, q]);
    if (off < 1e-30) break;
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = p + 1; q < n; ++q) {
        if (std::abs(a[p, q]) < 1e-300) continue;
        const double theta = (a[q, q] - a[p, p]) / (2.0 * a[p, q]);
        const double t = std::copysign(1.0, theta) /
                         (std::abs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
        for (std::size_t k = 0; k < n; ++k) {  // A <- A J
          const double akp = a[k, p], akq = a[k, q];
          a[k, p] = c * akp - s * akq;
          a[k, q] = s * akp + c * akq;
        }
        for (std::size_t k = 0; k < n; ++k) {  // A <- J' A
          const double apk = a[p, k], aqk = a[q, k];
          a[p, k] = c * apk - s * aqk;
          a[q, k] = s * apk + c * aqk;
        }
        for (std::size_t k = 0; k < n; ++k) {
          const double vkp = v[k, p], vkq = v[k, q];
          v[k, p] = c * vkp - s * vkq;
          v[k, q] = s * vkp + c * vkq;
        }
      }
  }
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::ranges::sort(order, std::greater{},
                    [&](std::size_t i) { return a[i, i]; });
  SymmetricEigen out{Vector(n), Matrix(n, n)};
  for (std::size_t k = 0; k < n; ++k) {
    out.values[k] = a[order[k], order[k]];
    // Fix the sign so the largest-magnitude loading is positive: loadings are
    // only defined up to sign (Sec. 4.3) and a convention makes runs
    // comparable.
    std::size_t arg = 0;
    for (std::size_t i = 1; i < n; ++i)
      if (std::abs(v[i, order[k]]) > std::abs(v[arg, order[k]])) arg = i;
    const double sgn = v[arg, order[k]] < 0.0 ? -1.0 : 1.0;
    for (std::size_t i = 0; i < n; ++i)
      out.vectors[i, k] = sgn * v[i, order[k]];
  }
  return out;
}

/// Solve A x = b by Gaussian elimination with partial pivoting.
/// Reports the absolute determinant so callers can flag ill-conditioned hedges.
struct LinearSolution {
  Vector x;
  double determinant;
};

[[nodiscard]] inline Result<LinearSolution> solve(Matrix a, Vector b) {
  if (!a.square() || a.rows() != b.size()) return fail("solve: shape mismatch");
  const std::size_t n = a.rows();
  double det = 1.0;
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t piv = k;
    for (std::size_t i = k + 1; i < n; ++i)
      if (std::abs(a[i, k]) > std::abs(a[piv, k])) piv = i;
    if (std::abs(a[piv, k]) < 1e-300) return fail("solve: singular matrix");
    if (piv != k) {
      for (std::size_t j = 0; j < n; ++j) std::swap(a[k, j], a[piv, j]);
      std::swap(b[k], b[piv]);
      det = -det;
    }
    det *= a[k, k];
    for (std::size_t i = k + 1; i < n; ++i) {
      const double f = a[i, k] / a[k, k];
      for (std::size_t j = k; j < n; ++j) a[i, j] -= f * a[k, j];
      b[i] -= f * b[k];
    }
  }
  Vector x(n);
  for (std::size_t i = n; i-- > 0;) {
    double s = b[i];
    for (std::size_t j = i + 1; j < n; ++j) s -= a[i, j] * x[j];
    x[i] = s / a[i, i];
  }
  return LinearSolution{std::move(x), det};
}

/// Ordinary least squares: beta = argmin |y - X beta|^2 via the normal
/// equations.
[[nodiscard]] inline Result<Vector> least_squares(const Matrix& x,
                                                  ConstSpan y) {
  const Matrix xt = x.transpose();
  auto sol = solve(xt * x, xt * y);
  if (!sol) return std::unexpected(sol.error());
  return std::move(sol->x);
}

}  // namespace cpp4q::mrm
