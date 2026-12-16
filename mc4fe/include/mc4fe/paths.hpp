// Chapter 3: generating sample paths.
// Design: every path builder maps a vector of i.i.d. N(0,1) inputs z to a path. Decoupling the
// normals from the construction lets the same code run under pseudo-random numbers, antithetics,
// stratification, Latin hypercube or QMC, and lets the Brownian bridge / PCA re-order which
// normals drive the coarse features of the path (Sections 3.1, 5.5.2).
#pragma once

#include <cassert>
#include <cmath>
#include <queue>
#include <span>
#include <vector>

#include "distributions.hpp"
#include "linalg.hpp"
#include "normal.hpp"

namespace mc4fe {

/// Simulation times 0 = t_0 < t_1 < ... < t_n (t_0 is implicit; times() holds t_1..t_n).
class TimeGrid {
public:
    explicit TimeGrid(std::vector<double> t) : t_{std::move(t)} {}
    static TimeGrid uniform(double T, std::size_t n) {
        std::vector<double> t(n);
        for (std::size_t i = 0; i < n; ++i) t[i] = T * static_cast<double>(i + 1) / static_cast<double>(n);
        return TimeGrid{std::move(t)};
    }
    [[nodiscard]] std::size_t size() const noexcept { return t_.size(); }
    [[nodiscard]] double operator[](std::size_t i) const noexcept { return t_[i]; }
    [[nodiscard]] double dt(std::size_t i) const noexcept { return i == 0 ? t_[0] : t_[i] - t_[i - 1]; }
    [[nodiscard]] std::span<const double> times() const noexcept { return t_; }

private:
    std::vector<double> t_;
};

// ----------------------------------------------------------------------------- Brownian motion
/// Random-walk construction (3.2): W(t_{i+1}) = W(t_i) + sqrt(t_{i+1}-t_i) Z_{i+1}.
inline void brownian_random_walk(const TimeGrid& g, std::span<const double> z, std::span<double> w) {
    double x = 0.0;
    for (std::size_t i = 0; i < g.size(); ++i) w[i] = x += std::sqrt(g.dt(i)) * z[i];
}

/// Brownian bridge construction (Section 3.1, Figs. 3.1-3.2) for an arbitrary grid.
/// z[0] sets W(t_n); later z's fill midpoints conditionally:
///   W(s) | W(u)=x, W(v)=y  ~  N( ((v-s)x + (s-u)y)/(v-u),  (s-u)(v-s)/(v-u) ).
/// Weights are precomputed so each path costs ~3n flops.
class BrownianBridge {
public:
    explicit BrownianBridge(const TimeGrid& g) : n_{g.size()} {
        steps_.reserve(n_);
        steps_.push_back({-1, static_cast<long>(n_) - 1, -1, 0.0, 0.0, std::sqrt(g[n_ - 1])});
        std::queue<std::pair<long, long>> q;  // (left known index, right known index); -1 = time 0
        q.emplace(-1, static_cast<long>(n_) - 1);
        while (!q.empty()) {
            auto [l, r] = q.front();
            q.pop();
            if (r - l <= 1) continue;
            const long m = l + (r - l) / 2;
            const double tl = l < 0 ? 0.0 : g[static_cast<std::size_t>(l)];
            const double tm = g[static_cast<std::size_t>(m)], tr = g[static_cast<std::size_t>(r)];
            steps_.push_back({l, m, r, (tr - tm) / (tr - tl), (tm - tl) / (tr - tl), std::sqrt((tm - tl) * (tr - tm) / (tr - tl))});
            q.emplace(l, m);
            q.emplace(m, r);
        }
        assert(steps_.size() == n_);
    }
    void build(std::span<const double> z, std::span<double> w) const {
        for (std::size_t k = 0; k < n_; ++k) {
            const auto& s = steps_[k];
            const double wl = s.left < 0 ? 0.0 : w[static_cast<std::size_t>(s.left)];
            const double wr = s.right < 0 ? 0.0 : w[static_cast<std::size_t>(s.right)];
            w[static_cast<std::size_t>(s.mid)] = s.wl * wl + s.wr * wr + s.sd * z[k];
        }
    }
    [[nodiscard]] std::size_t size() const noexcept { return n_; }

private:
    struct Step {
        long left, mid, right;
        double wl, wr, sd;
    };
    std::size_t n_;
    std::vector<Step> steps_;
};

/// Principal-components construction (Section 3.1.1): W = A z with A from the eigenvectors of
/// Cov[W(t_i), W(t_j)] = min(t_i, t_j). Captures maximal variance in the first few z's.
class BrownianPca {
public:
    explicit BrownianPca(const TimeGrid& g) {
        const std::size_t n = g.size();
        Matrix c(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) c(i, j) = std::min(g[i], g[j]);
        a_ = pca_factor(c);
        auto e = symmetric_eigen(c);
        explained_ = std::move(e.values);
    }
    void build(std::span<const double> z, std::span<double> w) const { a_.multiply(z, w); }
    /// eigenvalues (descending): explained variance per factor
    [[nodiscard]] std::span<const double> eigenvalues() const noexcept { return explained_; }

private:
    Matrix a_;
    std::vector<double> explained_;
};

// ----------------------------------------------------------------------------- GBM
struct GbmParams {
    double S0, mu, sigma;  ///< mu = r - q under the risk-neutral measure
};

/// Exact GBM on a grid (3.24): S(t_{i+1}) = S(t_i) exp((mu - sigma^2/2) dt + sigma sqrt(dt) Z).
inline void gbm_path(const GbmParams& p, const TimeGrid& g, std::span<const double> z, std::span<double> s) {
    double x = std::log(p.S0);
    for (std::size_t i = 0; i < g.size(); ++i) {
        const double dt = g.dt(i);
        x += (p.mu - 0.5 * p.sigma * p.sigma) * dt + p.sigma * std::sqrt(dt) * z[i];
        s[i] = std::exp(x);
    }
}
/// GBM from an already constructed Brownian path w (e.g. from BrownianBridge / BrownianPca).
inline void gbm_from_brownian(const GbmParams& p, const TimeGrid& g, std::span<const double> w, std::span<double> s) {
    for (std::size_t i = 0; i < g.size(); ++i)
        s[i] = p.S0 * std::exp((p.mu - 0.5 * p.sigma * p.sigma) * g[i] + p.sigma * w[i]);
}
/// Terminal value only: S(T) = S0 exp((mu - sigma^2/2)T + sigma sqrt(T) Z).
[[nodiscard]] inline double gbm_terminal(const GbmParams& p, double T, double z) noexcept {
    return p.S0 * std::exp((p.mu - 0.5 * p.sigma * p.sigma) * T + p.sigma * std::sqrt(T) * z);
}

/// d correlated GBMs (Section 3.2.3): dS_i/S_i = mu_i dt + sigma_i dW_i, Corr(dW_i, dW_j) = rho_ij.
/// Uses L with L L^T = rho (Cholesky); z must hold d * nsteps normals, path is nsteps x d.
class MultiGbm {
public:
    MultiGbm(std::vector<double> S0, std::vector<double> mu, std::vector<double> sigma, const Matrix& corr)
        : S0_{std::move(S0)}, mu_{std::move(mu)}, sig_{std::move(sigma)}, L_{cholesky(corr).value()} {}
    [[nodiscard]] std::size_t dim() const noexcept { return S0_.size(); }
    void path(const TimeGrid& g, std::span<const double> z, Matrix& out) const {
        const std::size_t d = dim();
        std::vector<double> x(d), e(d);
        for (std::size_t i = 0; i < d; ++i) x[i] = std::log(S0_[i]);
        for (std::size_t k = 0; k < g.size(); ++k) {
            const double dt = g.dt(k), sq = std::sqrt(dt);
            L_.multiply_lower(z.subspan(k * d, d), e);
            for (std::size_t i = 0; i < d; ++i) {
                x[i] += (mu_[i] - 0.5 * sig_[i] * sig_[i]) * dt + sig_[i] * sq * e[i];
                out(k, i) = std::exp(x[i]);
            }
        }
    }

private:
    std::vector<double> S0_, mu_, sig_;
    Matrix L_;
};

// ----------------------------------------------------------------------------- short rates
/// Vasicek dr = alpha (b - r) dt + sigma dW, exact transition (3.46):
///   r(t+h) = e^{-alpha h} r(t) + b (1 - e^{-alpha h}) + sigma sqrt((1 - e^{-2 alpha h})/(2 alpha)) Z.
/// The integral Y = int r du is jointly Gaussian with r and can be sampled exactly too (3.47);
/// the example uses the trapezoid rule for discounting and shows the resulting small bias.
struct Vasicek {
    double alpha, b, sigma;
    [[nodiscard]] double step(double r, double h, double z) const noexcept {
        const double e = std::exp(-alpha * h);
        return e * r + b * (1 - e) + sigma * std::sqrt((1 - e * e) / (2 * alpha)) * z;
    }
};

/// CIR / square-root diffusion dr = alpha (b - r) dt + sigma sqrt(r) dW sampled exactly from its
/// scaled noncentral chi-square transition (Fig. 3.5):  r(t+h) = c * chi'^2_d(lambda) with
///   c = sigma^2 (1 - e^{-alpha h}) / (4 alpha),  d = 4 b alpha / sigma^2,  lambda = r e^{-alpha h} / c.
struct Cir {
    double alpha, b, sigma;
    [[nodiscard]] double dof() const noexcept { return 4.0 * b * alpha / (sigma * sigma); }
    template <UniformSource U>
    [[nodiscard]] double step_exact(double r, double h, U& u) const {
        const double e = std::exp(-alpha * h);
        const double c = sigma * sigma * (1 - e) / (4 * alpha);
        return c * dist::noncentral_chi_square(u, dof(), r * e / c);
    }
    /// Euler with truncation r^+ inside the square root (3.66): biased, shown for comparison.
    [[nodiscard]] double step_euler(double r, double h, double z) const noexcept {
        return r + alpha * (b - r) * h + sigma * std::sqrt(std::max(r, 0.0) * h) * z;
    }
};

// ----------------------------------------------------------------------------- jumps
/// Merton jump-diffusion (Section 3.5.1) under Q:
///   dS/S- = (r - q - lambda m) dt + sigma dW + d(sum (Y_j - 1)),  log Y ~ N(a, b^2),  m = E[Y] - 1.
/// Exact simulation on a grid: X(t+h) = X + (r - q - lambda m - sigma^2/2) h + sigma sqrt(h) Z + sum_{j<=N} log Y_j
struct MertonJumpDiffusion {
    double S0, r, q, sigma, lambda, a, b;
    [[nodiscard]] double m() const noexcept { return std::exp(a + 0.5 * b * b) - 1.0; }
    template <UniformSource U>
    void path(const TimeGrid& g, U& u, std::span<double> s) const {
        double x = std::log(S0);
        const double drift = r - q - lambda * m() - 0.5 * sigma * sigma;
        for (std::size_t i = 0; i < g.size(); ++i) {
            const double h = g.dt(i);
            x += drift * h + sigma * std::sqrt(h) * std_normal(u);
            const unsigned n = dist::poisson(u, lambda * h);
            // sum of n i.i.d. N(a, b^2) = N(n a, n b^2)
            if (n > 0) x += n * a + b * std::sqrt(static_cast<double>(n)) * std_normal(u);
            s[i] = std::exp(x);
        }
    }
};

/// Variance gamma (Section 3.5.2): Brownian motion with drift theta and vol sigma, evaluated at a
/// gamma subordinator with mean rate 1 and variance rate nu. Risk-neutral log-price
///   X(T) = (r - q + omega) T + theta G + sigma sqrt(G) Z,  omega = log(1 - theta nu - sigma^2 nu / 2) / nu.
struct VarianceGamma {
    double S0, r, q, sigma, nu, theta;
    [[nodiscard]] double omega() const noexcept { return std::log(1 - theta * nu - 0.5 * sigma * sigma * nu) / nu; }
    template <UniformSource U>
    void path(const TimeGrid& g, U& u, std::span<double> s) const {
        double x = std::log(S0);
        for (std::size_t i = 0; i < g.size(); ++i) {
            const double h = g.dt(i);
            const double G = nu * dist::gamma(u, h / nu);  // Gamma(shape h/nu, scale nu): mean h, var nu h
            x += (r - q + omega()) * h + theta * G + sigma * std::sqrt(G) * std_normal(u);
            s[i] = std::exp(x);
        }
    }
};

}  // namespace mc4fe
