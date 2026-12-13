// m4_portfolio_risk/portfolio.h - Module 4 portfolio risk and attribution.
//
//   Shrinkage      Sigma = (1-delta) S + delta T, T = diag(S) (Sec. 4.2) EWMA
//   cov       Sigma_{t+1} = lambda Sigma_t + (1-lambda) x_t x_t' PCA Sigma = Q
//   Lambda Q', explained_i = lambda_i / sum lambda (Sec. 4.3) Copulas        u
//   = rank/(n+1); Gaussian and t (common chi2 scale)   (Sec. 4.4) t tail dep.
//   lambda = 2 T_{nu+1}( -sqrt((nu+1)(1-rho)/(1+rho)) )  (Sec. 4.9) Euler
//   rho(w) = sum w_i d rho / d w_i; normal marginal = z (Sigma w)_i / sigma
//   (Sec. 4.5) Scenario ES    contribution_j = tail-weighted mean loss of
//   position j
#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>

#include "core/core.h"
#include "core/dist.h"
#include "core/linalg.h"
#include "m2_var_es_evt/risk_measures.h"

namespace cpp4q::mrm::portfolio {

// ------------------------------------------------- Covariance (4.2, 4.8) --

/// Sample covariance of observations stored one row per date (ddof = 1).
[[nodiscard]] inline Matrix sample_covariance(const Matrix& x) {
  const std::size_t n = x.rows(), k = x.cols();
  Vector m(k, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < k; ++j)
      m[j] += x[i, j] / static_cast<double>(n);
  Matrix s(k, k);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t a = 0; a < k; ++a)
      for (std::size_t b = a; b < k; ++b)
        s[a, b] += (x[i, a] - m[a]) * (x[i, b] - m[b]);
  for (std::size_t a = 0; a < k; ++a)
    for (std::size_t b = a; b < k; ++b)
      s[b, a] = s[a, b] = s[a, b] / static_cast<double>(n - 1);
  return s;
}

[[nodiscard]] inline Matrix correlation_from_covariance(const Matrix& s) {
  Matrix r = s;
  for (std::size_t i = 0; i < s.rows(); ++i)
    for (std::size_t j = 0; j < s.cols(); ++j)
      r[i, j] = s[i, j] / std::sqrt(s[i, i] * s[j, j]);
  return r;
}

/// (1 - delta) S + delta diag(S)
[[nodiscard]] inline Matrix shrink_to_diagonal(const Matrix& s, double delta) {
  Matrix out = s;
  for (std::size_t i = 0; i < s.rows(); ++i)
    for (std::size_t j = 0; j < s.cols(); ++j)
      if (i != j) out[i, j] *= (1.0 - delta);
  return out;
}

/// EWMA covariance after processing every row of zero-mean shocks x, starting
/// from `init`.
[[nodiscard]] inline Matrix ewma_covariance(const Matrix& x, double lambda,
                                            Matrix init) {
  for (std::size_t t = 0; t < x.rows(); ++t) {
    const ConstSpan r = x.row(t);
    for (std::size_t a = 0; a < init.rows(); ++a)
      for (std::size_t b = 0; b < init.cols(); ++b)
        init[a, b] = lambda * init[a, b] + (1.0 - lambda) * r[a] * r[b];
  }
  return init;
}

/// Eigenvalue clipping to the nearest PSD matrix; returns the Frobenius size of
/// the adjustment so it can be reported (Sec. 4.8).
struct PsdRepair {
  Matrix matrix;
  double adjustment_norm;
};

[[nodiscard]] inline PsdRepair clip_to_psd(const Matrix& s,
                                           double floor = 0.0) {
  auto e = eigen_symmetric(s);
  for (double& v : e.values) v = std::max(v, floor);
  const Matrix fixed =
      e.vectors * Matrix::diagonal(e.values) * e.vectors.transpose();
  double f = 0;
  for (std::size_t i = 0; i < s.rows(); ++i)
    for (std::size_t j = 0; j < s.cols(); ++j)
      f += square(fixed[i, j] - s[i, j]);
  return {fixed, std::sqrt(f)};
}

/// Standard deviation of a two-exposure P&L: sqrt(s1^2 + s2^2 + 2 rho s1 s2)
[[nodiscard]] inline double two_asset_vol(double s1, double s2, double rho) {
  return std::sqrt(s1 * s1 + s2 * s2 + 2 * rho * s1 * s2);
}

// ------------------------------------------------------------ PCA (4.3) --

struct Pca {
  SymmetricEigen eig;
  [[nodiscard]] Vector explained_ratio() const {
    const double total = std::ranges::fold_left(eig.values, 0.0, std::plus{});
    Vector r(eig.values.size());
    std::ranges::transform(eig.values, r.begin(),
                           [total](double v) { return v / total; });
    return r;
  }
  /// Book exposures to the principal components: Q' w  (Sec. 4.9)
  [[nodiscard]] Vector exposures(ConstSpan w) const {
    return eig.vectors.transpose() * w;
  }
  /// Variance of a linear book w'x explained by the first k components.
  [[nodiscard]] double variance_retained(ConstSpan w, std::size_t k) const {
    const Vector e = exposures(w);
    double v = 0;
    for (std::size_t i = 0; i < k; ++i) v += e[i] * e[i] * eig.values[i];
    return v;
  }
};

[[nodiscard]] inline Pca pca(const Matrix& cov) {
  return {eigen_symmetric(cov)};
}

// ------------------------------------------------------- Copulas (4.4) --

/// Pseudo-observations rank(x)/(n+1), average rank for ties.
[[nodiscard]] inline Vector pseudo_observations(ConstSpan x) {
  std::vector<std::size_t> idx(x.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::ranges::sort(idx, {}, [&](std::size_t i) { return x[i]; });
  Vector u(x.size());
  for (std::size_t i = 0; i < idx.size();) {
    std::size_t j = i;
    while (j + 1 < idx.size() && x[idx[j + 1]] == x[idx[i]]) ++j;
    const double rank = 0.5 * static_cast<double>(i + j) + 1.0;
    for (std::size_t k = i; k <= j; ++k)
      u[idx[k]] = rank / static_cast<double>(x.size() + 1);
    i = j + 1;
  }
  return u;
}

/// Latent Gaussian-copula correlation: Pearson correlation of Phi^-1(u).
[[nodiscard]] inline Matrix gaussian_copula_correlation(const Matrix& data) {
  Matrix z(data.rows(), data.cols());
  for (std::size_t j = 0; j < data.cols(); ++j) {
    const Vector u = pseudo_observations(data.col(j));
    for (std::size_t i = 0; i < data.rows(); ++i)
      z[i, j] = dist::norm_ppf(u[i]);
  }
  return correlation_from_covariance(sample_covariance(z));
}

/// Gaussian copula uniforms from iid normals (rows = scenarios).
[[nodiscard]] inline Matrix gaussian_copula(const Matrix& normals,
                                            const Matrix& corr) {
  Matrix y = risk::correlate(normals, corr);
  for (std::size_t i = 0; i < y.rows(); ++i)
    for (double& v : y.row(i)) v = dist::norm_cdf(v);
  return y;
}

/// t copula uniforms: correlated normal row times sqrt(nu / W), W ~ chi2(nu)
/// shared by the whole row (the common scale drives co-extremes).
[[nodiscard]] inline Matrix t_copula(const Matrix& normals,
                                     ConstSpan chi2_draws, const Matrix& corr,
                                     double nu) {
  Matrix y = risk::correlate(normals, corr);
  for (std::size_t i = 0; i < y.rows(); ++i) {
    const double s = std::sqrt(nu / chi2_draws[i]);
    for (double& v : y.row(i)) v = dist::t_cdf(v * s, nu);
  }
  return y;
}

template <std::uniform_random_bit_generator G>
[[nodiscard]] Vector chi2_draws(std::size_t n, double nu, G& rng) {
  std::chi_squared_distribution<double> c(nu);
  Vector v(n);
  std::ranges::generate(v, [&] { return c(rng); });
  return v;
}

/// Inverse empirical marginal (lower inverse CDF of the sample).
[[nodiscard]] inline double empirical_quantile(ConstSpan sorted_sample,
                                               double u) {
  const auto n = static_cast<double>(sorted_sample.size());
  const auto k = static_cast<std::size_t>(
      std::clamp(std::ceil(u * n) - 1.0, 0.0, n - 1.0));
  return sorted_sample[k];
}

/// Symmetric same-tail dependence of a bivariate t copula.
[[nodiscard]] inline double t_tail_dependence(double rho, double nu) {
  return 2.0 * dist::t_cdf(-std::sqrt((nu + 1.0) * (1.0 - rho) / (1.0 + rho)),
                           nu + 1.0);
}

// ---------------------------------------- Risk decomposition (4.5, 4.10) --

struct EulerDecomposition {
  double total;
  Vector marginal;   // d rho / d w_i
  Vector component;  // w_i * marginal_i, sums to total
};

/// Zero-mean normal VaR (or any z multiple of sigma) decomposed by exposure.
[[nodiscard]] inline EulerDecomposition normal_var_euler(ConstSpan w,
                                                         const Matrix& cov,
                                                         Confidence c) {
  const double z = dist::norm_ppf(c.level());
  const Vector sw = cov * w;
  const double sigma = std::sqrt(dot(w, sw));
  EulerDecomposition d{z * sigma, Vector(w.size()), Vector(w.size())};
  for (std::size_t i = 0; i < w.size(); ++i) {
    d.marginal[i] = z * sw[i] / sigma;
    d.component[i] = w[i] * d.marginal[i];
  }
  return d;
}

/// Incremental normal VaR of a proposed trade: rho(w + dw) - rho(w).
[[nodiscard]] inline double incremental_normal_var(ConstSpan w, ConstSpan dw,
                                                   const Matrix& cov,
                                                   Confidence c) {
  Vector w2(w.begin(), w.end());
  for (std::size_t i = 0; i < w2.size(); ++i) w2[i] += dw[i];
  const double z = dist::norm_ppf(c.level());
  return z * (std::sqrt(quadratic_form(cov, w2)) -
              std::sqrt(quadratic_form(cov, w)));
}

struct EsAttribution {
  TailRisk portfolio;
  Vector contributions;  // per position, sums to portfolio.es
  Vector tail_weights;   // per scenario, sums to 1-c
};

/// Scenario ES attribution on a (scenarios x positions) loss table using the
/// portfolio's common tail weights, sharing a tied boundary consistently.
[[nodiscard]] inline EsAttribution es_attribution(const Matrix& position_losses,
                                                  Confidence c,
                                                  ConstSpan probs = {}) {
  const std::size_t n = position_losses.rows(), k = position_losses.cols();
  Vector total(n), p(n, 1.0 / static_cast<double>(n));
  for (std::size_t i = 0; i < n; ++i)
    total[i] = std::ranges::fold_left(position_losses.row(i), 0.0, std::plus{});
  if (!probs.empty()) {
    const double s = std::ranges::fold_left(probs, 0.0, std::plus{});
    for (std::size_t i = 0; i < n; ++i) p[i] = probs[i] / s;
  }
  const TailRisk tr = risk::empirical_tail(total, p, c);

  Vector tw(n, 0.0);
  double above = 0.0, at = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (total[i] > tr.var) {
      tw[i] = p[i];
      above += p[i];
    } else if (total[i] == tr.var)
      at += p[i];
  }
  const double boundary = std::max(0.0, c.tail() - above);
  for (std::size_t i = 0; i < n; ++i)
    if (total[i] == tr.var) tw[i] = boundary * p[i] / at;

  Vector contrib(k, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    if (tw[i] > 0)
      for (std::size_t j = 0; j < k; ++j)
        contrib[j] += tw[i] * position_losses[i, j] / c.tail();
  return {tr, contrib, tw};
}

}  // namespace cpp4q::mrm::portfolio
