// C++ implementation vs the independent Python reference (numpy/scipy) on
// identical inputs. Fixtures come from python/gen_fixtures.py.
#include <format>
#include <fstream>
#include <map>
#include <sstream>
#include <string>

#include "mrm.h"
#include "tests/test_util.h"

using namespace cpp4q::mrm;

namespace {

struct Fixtures {
  std::map<std::string, Matrix> m;

  static Fixtures load(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open fixtures: " + path);
    Fixtures f;
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ss(line);
      std::string key;
      std::size_t r, c;
      ss >> key >> r >> c;
      Matrix x(r, c);
      for (std::size_t i = 0; i < r; ++i)
        for (std::size_t j = 0; j < c; ++j) {
          std::string tok;
          ss >> tok;
          x[i, j] = std::stod(tok);
        }
      f.m.emplace(key, std::move(x));
    }
    return f;
  }
  const Matrix& operator[](const std::string& k) const {
    auto it = m.find(k);
    if (it == m.end()) throw std::runtime_error("missing fixture " + k);
    return it->second;
  }
  Vector vec(const std::string& k) const {
    const auto& x = (*this)[k];
    return {x.data().begin(), x.data().end()};
  }
  double scalar(const std::string& k, std::size_t i = 0) const {
    return (*this)[k].data()[i];
  }
};

const Fixtures& fx() {
  static const Fixtures f = Fixtures::load(MRM_FIXTURE_FILE);
  return f;
}

void check_vector(ConstSpan got, ConstSpan want, double rel, double abs,
                  const char* what) {
  EXPECT_EQ(got.size(), want.size()) << what;
  for (std::size_t i = 0; i < std::min(got.size(), want.size()); ++i)
    ExpectClose(got[i], want[i], abs, rel, std::format("{}[{}]", what, i));
}

void check_matrix(const Matrix& got, const Matrix& want, double rel, double abs,
                  const char* what) {
  check_vector(got.data(), want.data(), rel, abs, what);
}

}  // namespace

// dist: normal, t, chi-square, incomplete beta, binomial vs scipy
TEST(CppVsPython, DistNormalTChiSquareIncompleteBetaBinomialVsScipy) {
  const auto& f = fx();
  const Vector p = f.vec("dist.p"), x = f.vec("dist.x"), nu = f.vec("dist.nu"),
               pt = f.vec("dist.pt");
  for (std::size_t i = 0; i < p.size(); ++i)
    EXPECT_REL(dist::norm_ppf(p[i]), f.scalar("dist.norm_ppf", i), 1e-13);
  for (std::size_t i = 0; i < x.size(); ++i)
    EXPECT_NEAR(dist::norm_cdf(x[i]), f.scalar("dist.norm_cdf", i), 1e-15);
  for (std::size_t k = 0; k < nu.size(); ++k) {
    for (std::size_t i = 0; i < x.size(); ++i) {
      EXPECT_NEAR(dist::t_cdf(x[i], nu[k]), (f["dist.t_cdf"][k, i]), 1e-13);
      EXPECT_REL(dist::t_pdf(x[i], nu[k]), (f["dist.t_pdf"][k, i]), 1e-12);
    }
    for (std::size_t i = 0; i < pt.size(); ++i)
      EXPECT_REL(dist::t_ppf(pt[i], nu[k]), (f["dist.t_ppf"][k, i]), 1e-10);
  }
  const Vector xs = f.vec("dist.chi2_x");
  const double ks[] = {1, 2, 5};
  for (std::size_t k = 0; k < 3; ++k)
    for (std::size_t i = 0; i < xs.size(); ++i)
      EXPECT_REL(dist::chi2_sf(xs[i], ks[k]), (f["dist.chi2_sf"][k, i]), 1e-11);
  EXPECT_REL(dist::incomplete_beta(2.5, 0.5, 0.3), f.scalar("dist.ibeta", 0),
             1e-13);
  EXPECT_REL(dist::incomplete_beta(10, 3, 0.9), f.scalar("dist.ibeta", 1),
             1e-13);
  EXPECT_REL(dist::incomplete_beta(0.5, 7, 0.01), f.scalar("dist.ibeta", 2),
             1e-13);
  const int kk[] = {0, 2, 4, 9, 15};
  for (std::size_t i = 0; i < 5; ++i)
    EXPECT_REL(dist::binom_cdf(kk[i], 250, 0.01), f.scalar("dist.binom_cdf", i),
               1e-12);
}

// stats: returns, moments, JB, Ljung-Box, LRV, block resample
TEST(CppVsPython, StatsReturnsMomentsJBLjungBoxLRVBlockResample) {
  const auto& f = fx();
  const Vector r = f.vec("stats.r");
  EXPECT_REL(stats::mean(r), f.scalar("stats.moments", 0), 1e-12);
  EXPECT_REL(stats::variance(r), f.scalar("stats.moments", 1), 1e-12);
  EXPECT_REL(stats::skewness(r), f.scalar("stats.moments", 2), 1e-10);
  EXPECT_REL(stats::excess_kurtosis(r), f.scalar("stats.moments", 3), 1e-10);
  const auto jb = stats::jarque_bera(r);
  EXPECT_REL(jb.statistic, f.scalar("stats.jb", 0), 1e-10);
  EXPECT_NEAR(jb.p_value, f.scalar("stats.jb", 1), 1e-12);
  const auto lb = stats::ljung_box(r, 10);
  EXPECT_REL(lb.statistic, f.scalar("stats.lb", 0), 1e-10);
  EXPECT_NEAR(lb.p_value, f.scalar("stats.lb", 1), 1e-10);
  Vector r2 = r;
  for (double& v : r2) v *= v;
  EXPECT_REL(stats::ljung_box(r2, 5).statistic, f.scalar("stats.lb_sq", 0),
             1e-10);
  const std::size_t lags[] = {1, 2, 5};
  for (std::size_t i = 0; i < 3; ++i)
    EXPECT_REL(stats::autocorrelation(r, lags[i]), f.scalar("stats.acf", i),
               1e-10);
  EXPECT_REL(stats::long_run_variance(r, 5), f.scalar("stats.lrv", 0), 1e-11);
  EXPECT_REL(stats::long_run_variance(r, 20), f.scalar("stats.lrv", 1), 1e-11);
  std::vector<std::size_t> starts;
  for (double s : f.vec("stats.starts"))
    starts.push_back(static_cast<std::size_t>(s));
  check_vector(stats::circular_block_resample(r, 10, starts),
               f.vec("stats.block_resample"), 0, 0, "block_resample");
  const Vector px = f.vec("stats.prices");
  check_vector(stats::simple_returns(px), f.vec("stats.simple"), 1e-12, 1e-17,
               "simple_returns");
  check_vector(stats::log_returns(px), f.vec("stats.log"), 1e-12, 1e-15,
               "log_returns");  // log(b/a) vs log b - log a
}

// vol: EWMA, rolling, ARCH, GARCH/GJR/EGARCH paths and likelihoods
TEST(CppVsPython, VolEWMARollingARCHGARCHGJREGARCHPathsAndLikelihoods) {
  const auto& f = fx();
  const Vector e = f.vec("stats.r");
  const double h0 = f.scalar("vol.h0");
  check_vector(vol::variance_path(vol::Ewma{0.94}, e, h0), f.vec("vol.ewma"),
               1e-12, 0, "ewma");
  Vector roll = vol::rolling_variance(e, 60);
  for (double& v : roll)
    if (std::isnan(v)) v = -1.0;
  check_vector(roll, f.vec("vol.rolling"), 1e-10, 0, "rolling");
  const Vector a{0.2, 0.1, 0.05};
  Vector arch = vol::arch_variance(e, 1e-5, a);
  for (double& v : arch)
    if (std::isnan(v)) v = -1.0;
  check_vector(arch, f.vec("vol.arch"), 1e-12, 0, "arch");

  auto run = [&]<class M>(const std::string& kind) {
    const M m = M::from(f.vec("vol." + kind + ".params"));
    const Vector h = vol::variance_path(m, e, h0);
    check_vector(h, f.vec("vol." + kind + ".path"), 1e-10, 0, kind.c_str());
    EXPECT_REL(vol::log_likelihood(e, h),
               f.scalar("vol." + kind + ".ll_normal"), 1e-11);
    EXPECT_REL(vol::log_likelihood(e, h, vol::Innovations::student_t, 6.0),
               f.scalar("vol." + kind + ".ll_t6"), 1e-11);
  };
  run.operator()<vol::Garch11>("garch");
  run.operator()<vol::GjrGarch>("gjr");
  run.operator()<vol::Egarch>("egarch");
}

// vol: QMLE fits reach the same optimum as scipy
TEST(CppVsPython, VolQMLEFitsReachTheSameOptimumAsScipy) {
  const auto& f = fx();
  const Vector e = f.vec("stats.r");
  // Different optimisers, same likelihood surface: the maxima must agree.
  const auto g = vol::fit<vol::Garch11>(e);
  EXPECT_NEAR(g.log_likelihood, f.scalar("vol.fit.garch.ll"), 1e-3);
  check_vector(g.model.params(), f.vec("vol.fit.garch.params"), 2e-2, 1e-8,
               "garch params");
  const auto gt = vol::fit<vol::Garch11>(e, {vol::Innovations::student_t});
  EXPECT_NEAR(gt.log_likelihood, f.scalar("vol.fit.garch_t.ll"), 1e-3);
  EXPECT_REL(*gt.nu, f.scalar("vol.fit.garch_t.params", 3), 2e-2);
  const auto gj = vol::fit<vol::GjrGarch>(e);
  EXPECT_NEAR(gj.log_likelihood, f.scalar("vol.fit.gjr.ll"), 1e-3);
  const auto eg = vol::fit<vol::Egarch>(e);
  EXPECT_NEAR(eg.log_likelihood, f.scalar("vol.fit.egarch.ll"), 1e-3);
  EXPECT_TRUE(g.converged);
}

// arima: CSS objective, fitted optimum and walk-forward forecasts
TEST(CppVsPython, ArimaCSSObjectiveFittedOptimumAndWalkForwardForecasts) {
  const auto& f = fx();
  const Vector y = f.vec("arima.y");
  const Vector w = mean::difference(y, 1);
  const mean::Arima m{{1, 1, 1}, 1e-4, {0.1}, {-0.2}};
  EXPECT_REL(m.css(w), f.scalar("arima.css_at"), 1e-12);
  for (auto [p, q] : {std::pair{1, 0}, {0, 1}, {1, 1}}) {
    const auto fit = mean::fit_arima_css(y, {p, 1, q});
    EXPECT_REL(fit.css(w), f.scalar(std::format("arima.fit{}1{}.css", p, q)),
               1e-7);
  }
  check_vector(mean::one_step_level_forecasts(m, y, 1200), f.vec("arima.fc"),
               1e-13, 0, "arima forecasts");
}

// risk: empirical (plain, weighted, interpolated), normal, t, delta-normal
TEST(CppVsPython, RiskEmpiricalPlainWeightedInterpolatedNormalTDeltaNormal) {
  const auto& f = fx();
  const Vector l = f.vec("risk.losses"), p = f.vec("risk.probs");
  for (double c : {0.95, 0.975, 0.99}) {
    const auto e = risk::empirical_tail(l, Confidence{c});
    EXPECT_NEAR(e.var, f.scalar(std::format("risk.emp.{}", c), 0), 0);
    EXPECT_REL(e.es, f.scalar(std::format("risk.emp.{}", c), 1), 1e-12);
    const auto we = risk::empirical_tail(l, p, Confidence{c});
    EXPECT_NEAR(we.var, f.scalar(std::format("risk.wemp.{}", c), 0), 0);
    EXPECT_REL(we.es, f.scalar(std::format("risk.wemp.{}", c), 1), 1e-10);
    const auto ie = risk::interpolated_tail(l, Confidence{c});
    EXPECT_REL(ie.var, f.scalar(std::format("risk.interp.{}", c), 0), 1e-12);
    EXPECT_REL(ie.es, f.scalar(std::format("risk.interp.{}", c), 1), 1e-12);
  }
  const auto n1 = risk::normal_tail(-120, 15'000, Confidence{0.99});
  const auto n2 = risk::normal_tail(500, 12'000, Confidence{0.975});
  check_vector(Vector{n1.var, n1.es, n2.var, n2.es}, f.vec("risk.normal"),
               1e-13, 0, "normal");
  const auto t1 = risk::student_t_tail(10, 900, 4, Confidence{0.99});
  const auto t2 = risk::student_t_tail(0, 1, 2.5, Confidence{0.975});
  check_vector(Vector{t1.var, t1.es, t2.var, t2.es}, f.vec("risk.t"), 1e-10, 0,
               "student t");
  EXPECT_REL(risk::effective_sample_size(p), f.scalar("risk.ess"), 1e-12);
  const auto dn = risk::delta_normal(f.vec("risk.w"), f.vec("risk.mu"),
                                     f["risk.cov"], Confidence{0.99});
  check_vector(Vector{dn.var, dn.es}, f.vec("risk.delta_normal"), 1e-12, 0,
               "delta-normal");
  check_matrix(risk::correlate(f["risk.Z"], f["risk.cov"]),
               f["risk.correlated"], 1e-12, 1e-18, "correlate");
}

// evt: GPD likelihood, MLE vs scipy.genpareto.fit, POT tail
TEST(CppVsPython, EvtGPDLikelihoodMLEVsScipyGenparetoFitPOTTail) {
  const auto& f = fx();
  const Vector y = f.vec("evt.excess");
  EXPECT_REL((evt::Gpd{0.3, 1.8}.log_likelihood(y)), f.scalar("evt.ll_at", 0),
             1e-12);
  // xi < 0 puts a finite endpoint (25) below the largest excess: both sides
  // must report an impossible sample, i.e. -inf.
  EXPECT_EQ((evt::Gpd{-0.1, 2.5}.log_likelihood(y)), f.scalar("evt.ll_at", 1));
  EXPECT_REL((evt::Gpd{0.0, 2.0}.log_likelihood(y)), f.scalar("evt.ll_at", 2),
             1e-12);
  const auto g = evt::fit_gpd(y);
  EXPECT_TRUE(g.has_value());
  EXPECT_NEAR(g->log_likelihood(y), f.scalar("evt.fit", 2),
              1e-6);  // C++ optimum at least as good
  EXPECT_TRUE(g->log_likelihood(y) >= f.scalar("evt.fit", 2) - 1e-6);
  EXPECT_REL(g->xi, f.scalar("evt.fit", 0), 1e-3);
  EXPECT_REL(g->beta, f.scalar("evt.fit", 1), 1e-3);
  const evt::PotModel a{25'000, 0.05, 0, {0.2, 6'000}},
      b{1.0, 0.1, 0, {-0.2, 0.5}};
  const auto r1 = *a.tail(Confidence{0.99}), r2 = *a.tail(Confidence{0.999}),
             r3 = *b.tail(Confidence{0.995});
  check_vector(Vector{r1.var, r1.es, r2.var, r2.es, r3.var, r3.es},
               f.vec("evt.pot"), 1e-13, 0, "pot");
}

// rates: curves, bootstrap, bonds, key rates, swaps, Vasicek, CIR
TEST(CppVsPython, RatesCurvesBootstrapBondsKeyRatesSwapsVasicekCIR) {
  const auto& f = fx();
  const rates::ZeroCurve zc(f.vec("rates.tenors"), f.vec("rates.zeros"));
  const Vector tq = f.vec("rates.tq");
  for (std::size_t i = 0; i < tq.size(); ++i)
    EXPECT_REL(zc.df(tq[i]), f.scalar("rates.zero_df", i), 1e-14);
  const std::array<rates::AnnualQuote, 3> q{
      {{1, 0, 96}, {2, 5, 100}, {3, 5.5, 100}}};
  const Vector boot = *rates::bootstrap_annual(q);
  check_vector(boot, f.vec("rates.boot"), 1e-14, 0, "bootstrap");
  const rates::DiscountCurve dc({1, 2, 3}, boot);
  const double ts[] = {0.5, 1.5, 2.25, 3.0, 4.0};
  for (std::size_t i = 0; i < 5; ++i)
    EXPECT_REL(dc.df(ts[i]), f.scalar("rates.loglin_df", i), 1e-13);

  const rates::FixedBond bonds[] = {{5e6, 0.04, 5.0, 2},
                                    {4e6, 0.045, 10.0, 2},
                                    {100.0, 0.0, 3.0, 1},
                                    {1e6, 0.07, 30.0, 4}};
  const auto& rows = f["rates.bonds"];
  std::size_t k = 0;
  for (const auto& b : bonds)
    for (double y : {0.0373, 0.01, 0.08}) {
      const ConstSpan w = rows.row(k++);
      EXPECT_REL(b.price(y), w[0], 1e-13);
      EXPECT_REL(b.modified_duration(y), w[1],
                 1e-7);  // Python uses finite differences
      EXPECT_REL(b.convexity(y), w[2], 1e-5);
      EXPECT_REL(b.dv01(y), w[3], 1e-9);
      EXPECT_NEAR(*b.yield(w[0]), w[4], 1e-12);
      EXPECT_REL(b.price(zc), w[5], 1e-13);
    }
  const rates::FixedBond b10{4e6, 0.045, 10.0, 2};
  check_vector(rates::key_rate_dv01(
                   [&](const rates::ZeroCurve& c) { return b10.price(c); }, zc),
               f.vec("rates.krd10"), 1e-8, 1e-8, "krd");
  EXPECT_REL(rates::par_swap_rate(zc, 5.0), f.scalar("rates.swap", 0), 1e-13);
  EXPECT_REL(rates::par_swap_rate(zc, 10.0, 2), f.scalar("rates.swap", 1),
             1e-13);
  const rates::Vasicek v{0.6, 0.04, 0.012};
  check_vector(v.path(0.03, 1.0 / 12, f.vec("rates.vz")),
               f.vec("rates.vasicek_path"), 1e-12, 1e-16, "vasicek path");
  const double taus[] = {0.5, 2, 10, 30};
  for (std::size_t i = 0; i < 4; ++i)
    EXPECT_REL(v.zero_coupon_price(0.03, taus[i]),
               f.scalar("rates.vasicek_zcb", i), 1e-13);
  const auto cal =
      *rates::Vasicek::calibrate(f.vec("rates.vasicek_long"), 1.0 / 52);
  check_vector(Vector{cal.kappa, cal.theta, cal.sigma},
               f.vec("rates.vasicek_cal"), 1e-8, 0, "vasicek calibration");
  const rates::Cir c1{0.8, 0.04, 0.1}, c2{0.3, 0.05, 0.2};
  // conditional variance closed form vs scipy's noncentral chi-square variance
  check_vector(
      Vector{c1.conditional_mean(0.03, 0.5), c1.conditional_variance(0.03, 0.5),
             c2.conditional_mean(0.01, 2.0),
             c2.conditional_variance(0.01, 2.0)},
      f.vec("rates.cir"), 1e-12, 0, "cir moments");
}

// options: analytic Greeks vs Python finite differences
TEST(CppVsPython, OptionsAnalyticGreeksVsPythonFiniteDifferences) {
  const auto& rows = fx()["opt.cases"];
  for (std::size_t i = 0; i < rows.rows(); ++i) {
    const ConstSpan w = rows.row(i);
    const options::European o{
        w[0] == 0 ? options::Kind::call : options::Kind::put, w[2], w[3]};
    const auto g = options::black_scholes(o, {w[1], w[4], w[5], w[6]});
    const double scale = w[1];
    EXPECT_REL(g.price, w[7], 1e-13);
    EXPECT_NEAR(g.delta, w[8], 1e-6);  // central-difference truncation error
    EXPECT_NEAR(g.gamma * scale, w[9] * scale, 1e-5);
    EXPECT_NEAR(g.vega, w[10], 1e-7 * scale);
    EXPECT_NEAR(g.theta, w[11], 1e-6 * scale);
    EXPECT_NEAR(g.rho, w[12], 1e-7 * scale);
    EXPECT_NEAR(g.rho_foreign, w[13], 1e-7 * scale);
    EXPECT_NEAR(g.vanna, w[14], 1e-4 * std::max(1.0, std::abs(w[14])));
  }
}

// portfolio: covariance, shrinkage, EWMA, PCA, copulas, Euler, ES attribution
TEST(CppVsPython,
     PortfolioCovarianceShrinkageEWMAPCACopulasEulerESAttribution) {
  const auto& f = fx();
  const Matrix s = portfolio::sample_covariance(f["pf.X"]);
  check_matrix(s, f["pf.S"], 1e-12, 1e-20, "sample cov");
  check_matrix(portfolio::shrink_to_diagonal(s, 0.3), f["pf.shrink"], 1e-12,
               1e-20, "shrink");
  check_matrix(portfolio::ewma_covariance(f["pf.X"], 0.97, s), f["pf.ewma"],
               1e-11, 1e-20, "ewma cov");
  const auto pc = portfolio::pca(s);
  check_vector(pc.eig.values, f.vec("pf.eigval"), 1e-11, 1e-20, "eigenvalues");
  check_matrix(pc.eig.vectors, f["pf.eigvec"], 1e-8, 1e-9, "eigenvectors");
  check_matrix(portfolio::gaussian_copula(f["risk.Z"], f["pf.corr"]),
               f["pf.gcop"], 1e-12, 1e-15, "gaussian copula");
  check_matrix(
      portfolio::t_copula(f["risk.Z"], f.vec("pf.chi"), f["pf.corr"], 5.0),
      f["pf.tcop"], 1e-11, 1e-13, "t copula");
  const Vector l = f.vec("risk.losses");
  check_vector(portfolio::pseudo_observations(ConstSpan{l}.first(200)),
               f.vec("pf.pobs"), 1e-15, 0, "pseudo obs");
  check_vector(Vector{portfolio::t_tail_dependence(0.5, 4),
                      portfolio::t_tail_dependence(0.9, 10),
                      portfolio::t_tail_dependence(-0.3, 3)},
               f.vec("pf.taildep"), 1e-11, 1e-15, "tail dependence");
  const auto eu = portfolio::normal_var_euler(f.vec("risk.w"), f["risk.cov"],
                                              Confidence{0.99});
  Vector got{eu.total};
  got.insert(got.end(), eu.marginal.begin(), eu.marginal.end());
  got.insert(got.end(), eu.component.begin(), eu.component.end());
  check_vector(got, f.vec("pf.euler"), 1e-12, 1e-12, "euler");
  for (auto [key, c, weighted] :
       {std::tuple{"pf.esattr", 0.99, false}, {"pf.esattr_w", 0.975, true}}) {
    const Vector w = weighted ? risk::exponential_weights(500, 0.99) : Vector{};
    const auto a = portfolio::es_attribution(f["pf.L"], Confidence{c}, w);
    Vector g{a.portfolio.var, a.portfolio.es};
    g.insert(g.end(), a.contributions.begin(), a.contributions.end());
    check_vector(g, f.vec(key), 1e-10, 1e-9, key);
  }
}

// backtest: Kupiec, Christoffersen, binomial, scoring rules
TEST(CppVsPython, BacktestKupiecChristoffersenBinomialScoringRules) {
  const auto& f = fx();
  std::vector<int> hits;
  for (double h : f.vec("bt.hits")) hits.push_back(static_cast<int>(h));
  int x = 0;
  for (int h : hits) x += h;
  const auto k1 = backtest::kupiec(1000, x, Confidence{0.99}),
             k2 = backtest::kupiec(250, 0, Confidence{0.99}),
             k3 = backtest::kupiec(1000, 20, Confidence{0.99});
  check_vector(Vector{k1.statistic, k1.p_value, k2.statistic, k2.p_value,
                      k3.statistic, k3.p_value},
               f.vec("bt.kupiec"), 1e-10, 1e-13, "kupiec");
  const auto ci = backtest::christoffersen_independence(hits);
  check_vector(Vector{ci.statistic, ci.p_value}, f.vec("bt.christ"), 1e-10,
               1e-13, "christoffersen");
  EXPECT_REL(backtest::binomial_upper_tail(1000, x, Confidence{0.99}),
             f.scalar("bt.binom_tail"), 1e-10);
  const auto& sc = f["bt.scores"];
  const double cases[4][3] = {{110'000, 60'000, 90'000},
                              {50'000, 60'000, 90'000},
                              {1.0, 2.0, 2.5},
                              {3.2, 2.0, 2.5}};
  for (std::size_t i = 0; i < 4; ++i) {
    const Confidence c{0.975};
    EXPECT_REL(backtest::pinball(cases[i][0], cases[i][1], c), (sc[i, 0]),
               1e-13);
    EXPECT_REL(backtest::es_residual(cases[i][0], cases[i][1], cases[i][2], c),
               (sc[i, 1]), 1e-13);
    EXPECT_REL(backtest::fz0(cases[i][0], cases[i][1], cases[i][2], c),
               (sc[i, 2]), 1e-13);
  }
}

// capital: FRTB bucket, liquidity-horizon ES, Sharpe, drawdown
TEST(CppVsPython, CapitalFRTBBucketLiquidityHorizonESSharpeDrawdown) {
  const auto& f = fx();
  EXPECT_REL(capital::frtb_bucket_charge(
                 Vector{45'000, -20'000, 12'000},
                 Matrix{{1, 0.5, 0.3}, {0.5, 1, 0.4}, {0.3, 0.4, 1}}),
             f.scalar("cap.frtb"), 1e-13);
  EXPECT_REL(capital::liquidity_adjusted_es(Vector{1.0, 0.6, 0.3, 0.2, 0.1},
                                            Vector{10, 20, 40, 60, 120}),
             f.scalar("cap.lhes"), 1e-13);
  const Vector r = f.vec("stats.r");
  EXPECT_REL(capital::sharpe_ratio(r), f.scalar("cap.perf", 0), 1e-11);
  EXPECT_REL(capital::max_drawdown(r), f.scalar("cap.perf", 1), 1e-12);
}

// case book: full repricing of the teaching book vs Python
TEST(CppVsPython, CaseBookFullRepricingOfTheTeachingBookVsPython) {
  const auto& f = fx();
  const cases::TeachingBook book;
  const cases::MarketState m{{0.0347, 0.0373, 0.0417}, 1.1736, 0.10};
  const auto v = book.values(m);
  check_vector(Vector(v.begin(), v.end()), f.vec("case.values"), 1e-13, 1e-8,
               "values");
  check_matrix(book.loss_table(m, f["case.shocks"]), f["case.losses"], 1e-10,
               1e-6, "loss table");
}
