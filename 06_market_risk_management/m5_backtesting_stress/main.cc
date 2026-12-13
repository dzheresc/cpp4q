// FX VaR model comparison and validation (Modules 1, 2 and 5) on a simulated
// GARCH(1,1)-t EUR/USD return series for a fixed USD 2m exposure:
//   rolling normal vs EWMA vs walk-forward GARCH (refit every 21 days on the
//   previous 500 returns), Kupiec / Christoffersen tests, paired ES residual
//   with a moving-block bootstrap interval, and an FHS / EVT challenger.
#include <format>
#include <iostream>
#include <random>

#include "mrm.h"

using namespace cpp4q::mrm;
using namespace cpp4q::mrm::literals;

int main() {
  // --- data: GARCH(1,1) with unit-variance t(5) innovations
  std::mt19937_64 rng(31);
  std::student_t_distribution<double> td(5.0);
  const vol::Garch11 truth{2e-7, 0.05, 0.94};
  const std::size_t n = 2000;
  Vector r(n);
  double h = truth.unconditional();
  for (auto& x : r) {
    x = std::sqrt(h) * dist::t_unit_variance_scale(5.0) * td(rng);
    h = truth.next(h, x);
  }
  const double notional = 2'000'000;
  const Confidence c = 99_conf;
  const std::size_t train = 500, refit_every = 21;

  // --- forecasts for t in [train, n): each uses information up to t-1 only
  Vector roll = vol::rolling_variance(r, 250);
  Vector ewma = vol::variance_path(
      vol::Ewma{0.94}, r, stats::variance(ConstSpan{r}.first(train), 0));
  Vector garch(n, 0.0);
  vol::Garch11 g{};
  double hg = 0;
  for (std::size_t t = train; t < n; ++t) {
    if ((t - train) % refit_every ==
        0) {  // refit on the completed window [t-500, t)
      const auto window = ConstSpan{r}.subspan(t - train, train);
      const auto fit = vol::fit<vol::Garch11>(window);
      g = fit.model;
      hg = vol::forecast_after(g, window, fit.h0);
    }
    garch[t] = hg;
    hg = g.next(hg, r[t]);  // update with the realised return for tomorrow
  }

  Vector loss;
  for (std::size_t t = train; t < n; ++t) loss.push_back(-notional * r[t]);
  auto evaluate = [&](const char* name, const Vector& var_path) {
    Vector var, es;
    for (std::size_t t = train; t < n; ++t) {
      const auto tr =
          risk::normal_tail(0, notional * std::sqrt(var_path[t]), c);
      var.push_back(tr.var);
      es.push_back(tr.es);
    }
    const auto hits = backtest::exceptions(loss, var);
    int x = 0;
    for (int hh : hits) x += hh;
    const auto uc = backtest::kupiec(static_cast<int>(hits.size()), x, c);
    const auto ind = backtest::christoffersen_independence(hits);
    Vector g_res(loss.size());
    for (std::size_t i = 0; i < loss.size(); ++i)
      g_res[i] = backtest::es_residual(loss[i], var[i], es[i], c);
    std::mt19937_64 brng(7);
    const auto ci = stats::block_bootstrap_mean_ci(g_res, 10, 2000, 0.95, brng);
    std::cout << std::format(
        "{:<16} breaches {:>3} (exp {:.1f})  LR_uc {:6.2f} p={:.3f}  LR_ind "
        "{:5.2f} p={:.3f}  ES resid {:>7.0f} [{:.0f}, {:.0f}]\n",
        name, x, static_cast<double>(loss.size()) * c.tail(), uc.statistic,
        uc.p_value, ind.statistic, ind.p_value, stats::mean(g_res), ci.lower,
        ci.upper);
  };
  std::cout << std::format(
      "Walk-forward 1-day 99% VaR backtest, {} forecasts, USD {:.0f} "
      "exposure\n",
      n - train, notional);
  evaluate("rolling normal", roll);
  evaluate("EWMA 0.94", ewma);
  evaluate("GARCH walk-fwd", garch);

  // --- valuation-date tail estimates on the last 1,500 returns
  const auto hist = ConstSpan{r}.last(1500);
  Vector hl(hist.size());
  for (std::size_t i = 0; i < hist.size(); ++i) hl[i] = -notional * hist[i];
  const auto hs = risk::empirical_tail(hl, c);
  const auto fit = vol::fit<vol::Garch11>(hist, {vol::Innovations::student_t});
  const Vector hp = vol::variance_path(fit.model, hist, fit.h0);
  const Vector zres = risk::standardize(hist, Vector(hist.size(), 0.0), hp);
  const double h_next = vol::forecast_after(fit.model, hist, fit.h0);
  const auto fhs =
      risk::empirical_tail(risk::fhs_losses(zres, h_next, notional), c);
  std::ranges::sort(hl);
  const auto pot = evt::fit_pot(hl, hl[hl.size() * 95 / 100]);
  std::cout << std::format("\nHistorical  VaR {:>8.0f}  ES {:>8.0f}\n", hs.var,
                           hs.es);
  std::cout << std::format(
      "FHS (t-GARCH nu={:.1f}) VaR {:>8.0f}  ES {:>8.0f}\n", *fit.nu, fhs.var,
      fhs.es);
  if (pot) {
    const auto t = pot->tail(c);
    if (t)
      std::cout << std::format(
          "EVT POT (u=95%, xi={:.3f}, {} exceedances) VaR {:>8.0f}  ES "
          "{:>8.0f}\n",
          pot->gpd.xi, pot->n_exceed, t->var, t->es);
  }
}
