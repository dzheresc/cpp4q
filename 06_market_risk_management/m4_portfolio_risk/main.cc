// Committee-pack style run on the handbook's teaching book (Modules 4-6):
// Monte Carlo t-copula scenarios -> full repricing -> VaR/ES and Euler ES
// attribution -> compound stress -> reverse stress -> limits -> before/after.
//
// Market levels and factor vols/correlations below are ASSUMPTIONS standing in
// for the book's FRED snapshot (not part of the PDF), so the VaR/ES figures
// are illustrative; the stress figures reproduce the book's within ~0.1%.
#include <cstdio>
#include <format>
#include <iostream>
#include <random>

#include "mrm.h"

using namespace cpp4q::mrm;
using namespace cpp4q::mrm::literals;

namespace {

Matrix simulate_shocks(std::size_t n, std::uint64_t seed) {
  // daily factor vols: 2y/5y/10y zero (decimal), log FX, implied vol (decimal)
  const Vector sd{0.0006, 0.0007, 0.0007, 0.0050, 0.0030};
  const Matrix corr{{1.00, 0.85, 0.70, -0.20, 0.05},
                    {0.85, 1.00, 0.90, -0.20, 0.05},
                    {0.70, 0.90, 1.00, -0.15, 0.05},
                    {-0.20, -0.20, -0.15, 1.00, -0.30},
                    {0.05, 0.05, 0.05, -0.30, 1.00}};
  std::mt19937_64 rng(seed);
  const double nu = 5.0;
  const Matrix z = risk::standard_normals(n, 5, rng);
  const Vector w = portfolio::chi2_draws(n, nu, rng);
  const Matrix u = portfolio::t_copula(z, w, corr, nu);
  // t margins scaled to the target standard deviation
  Matrix x(n, 5);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < 5; ++j)
      x[i, j] =
          sd[j] * dist::t_unit_variance_scale(nu) * dist::t_ppf(u[i, j], nu);
  return x;
}

void report(const char* title, const cases::TeachingBook& book,
            const cases::MarketState& m, const Matrix& shocks) {
  const Matrix losses = book.loss_table(m, shocks);
  const auto a = portfolio::es_attribution(losses, 99_conf);
  std::cout << std::format(
      "\n== {} ==\n1-day 99% VaR {:>12.0f} USD\n1-day 99% ES  {:>12.0f} USD\n",
      title, a.portfolio.var, a.portfolio.es);
  for (std::size_t j = 0; j < cases::n_positions; ++j)
    std::cout << std::format("  ES contribution {:<14} {:>10.0f}\n",
                             cases::position_names[j], a.contributions[j]);
}

}  // namespace

int main() {
  const cases::MarketState m{{0.0347, 0.0373, 0.0417}, 1.1736, 0.10};
  cases::TeachingBook book;
  const Matrix shocks = simulate_shocks(
      100'000,
      2025);  // one scenario set for every book (common random numbers)

  const auto v = book.values(m);
  std::cout << "Position values (USD):\n";
  for (std::size_t j = 0; j < cases::n_positions; ++j)
    std::cout << std::format("  {:<14} {:>14.0f}\n", cases::position_names[j],
                             v[j]);
  report("Current book, Monte Carlo t-copula (nu=5), 100k scenarios", book, m,
         shocks);

  // Compound hypothetical stress (Sec. 5.4)
  const cases::Shock compound{{0.004, 0.008, 0.010}, std::log(0.92), 0.08};
  const auto sl = book.losses(m, compound);
  const double total = book.total_loss(m, compound);
  std::cout << std::format(
      "\n== Compound stress +40/+80/+100bp, EUR/USD -8%, +8 vol ==\n");
  for (std::size_t j = 0; j < cases::n_positions; ++j)
    std::cout << std::format("  {:<14} {:>10.0f}\n", cases::position_names[j],
                             sl[j]);
  std::cout << std::format("  total          {:>10.0f}   (book: 744,558)\n",
                           total);

  // Reverse stress along the rates-up / EUR-down direction, vol fixed
  // (Sec. 5.9)
  cases::Shock dir = compound;
  dir.dvol = 0.0;
  const auto scale = stress::reverse_stress_scale(
      [&](double k) { return book.total_loss(m, dir.scaled(k)); }, 600'000,
      3.0);
  if (scale)
    std::cout << std::format(
        "  reverse stress: USD 600k reached at {:.3f} x the shock (book: "
        "~0.83)\n",
        *scale);

  // Limits (Sec. 6.2)
  const auto lim = capital::check_limit(total, 500'000);
  std::cout << std::format("  stress limit utilisation {:.0f}% -> {}\n",
                           100 * lim.utilisation,
                           lim.status == capital::LimitStatus::breach ? "BREACH"
                           : lim.status == capital::LimitStatus::watch ? "watch"
                                                                       : "ok");

  // Worked action (Sec. 6.7): 10y face 4m -> 2m, EUR cash 2m -> 1m, same
  // scenarios
  book.bond10.face = 2'000'000;
  book.eur_cash = 1'000'000;
  report("After reduction (10y 2m, EUR cash 1m), same scenarios", book, m,
         shocks);
  const double after = book.total_loss(m, compound);
  std::cout << std::format(
      "  compound stress {:>10.0f}  (book: 496,476), headroom {:>8.0f}\n",
      after, 500'000 - after);
}
