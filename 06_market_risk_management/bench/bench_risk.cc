// Timings for the hot paths of a daily risk run: quantiles, tail estimators,
// variance recursions and fits, and full repricing of the teaching book.
#include <benchmark/benchmark.h>

#include <random>

#include "mrm.h"

namespace {

using namespace cpp4q::mrm;

Vector Losses(std::size_t n) {
  std::mt19937_64 rng(1);
  std::student_t_distribution<double> t(4.0);
  Vector v(n);
  for (double& x : v) x = 10'000 * t(rng);
  return v;
}

void BM_NormPpf(benchmark::State& state) {
  double p = 0.0001;
  for (auto _ : state) {
    benchmark::DoNotOptimize(dist::norm_ppf(p));
    p = p < 0.999 ? p + 0.0001 : 0.0001;
  }
}
BENCHMARK(BM_NormPpf);

void BM_TPpf(benchmark::State& state) {
  for (auto _ : state) benchmark::DoNotOptimize(dist::t_ppf(0.99, 4.5));
}
BENCHMARK(BM_TPpf);

void BM_EmpiricalTail(benchmark::State& state) {
  const Vector l = Losses(static_cast<std::size_t>(state.range(0)));
  for (auto _ : state)
    benchmark::DoNotOptimize(risk::empirical_tail(l, Confidence{0.99}));
  state.SetItemsProcessed(state.iterations() * state.range(0));
}
BENCHMARK(BM_EmpiricalTail)->Arg(500)->Arg(10'000)->Arg(100'000);

void BM_GarchPath(benchmark::State& state) {
  Vector e = Losses(2'000);
  for (double& x : e) x *= 1e-6;
  const vol::Garch11 g{2e-6, 0.08, 0.9};
  for (auto _ : state) benchmark::DoNotOptimize(vol::variance_path(g, e, 1e-4));
}
BENCHMARK(BM_GarchPath);

void BM_GarchFit(benchmark::State& state) {
  std::mt19937_64 rng(3);
  std::normal_distribution<double> nd;
  const vol::Garch11 truth{2e-6, 0.08, 0.9};
  Vector r(500);
  double h = truth.unconditional();
  for (double& x : r) {
    x = std::sqrt(h) * nd(rng);
    h = truth.next(h, x);
  }
  for (auto _ : state) benchmark::DoNotOptimize(vol::fit<vol::Garch11>(r));
}
BENCHMARK(BM_GarchFit)->Unit(benchmark::kMillisecond);

void BM_CaseBookRepricing(benchmark::State& state) {
  const cases::TeachingBook book;
  const cases::MarketState m{{0.0347, 0.0373, 0.0417}, 1.1736, 0.10};
  std::mt19937_64 rng(5);
  const auto n = static_cast<std::size_t>(state.range(0));
  Matrix shocks = risk::standard_normals(n, cases::n_factors, rng);
  for (std::size_t i = 0; i < n; ++i)
    for (double& x : shocks.row(i)) x *= 0.005;
  for (auto _ : state)
    benchmark::DoNotOptimize(portfolio::es_attribution(
        book.loss_table(m, shocks), Confidence{0.99}));
  state.SetItemsProcessed(state.iterations() * state.range(0));
}
BENCHMARK(BM_CaseBookRepricing)
    ->Arg(1'000)
    ->Arg(10'000)
    ->Unit(benchmark::kMillisecond);

}  // namespace
