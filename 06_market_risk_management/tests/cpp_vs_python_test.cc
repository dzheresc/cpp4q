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

  static Fixtures Load(const std::string& path) {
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
  Vector Vec(const std::string& k) const {
    const auto& x = (*this)[k];
    return {x.data().begin(), x.data().end()};
  }
  double Scalar(const std::string& k, std::size_t i = 0) const {
    return (*this)[k].data()[i];
  }
};

const Fixtures& Fx() {
  static const Fixtures f = Fixtures::Load(MRM_FIXTURE_FILE);
  return f;
}

void CheckVector(ConstSpan got, ConstSpan want, double rel, double abs,
                 const char* what) {
  EXPECT_EQ(got.size(), want.size()) << what;
  for (std::size_t i = 0; i < std::min(got.size(), want.size()); ++i)
    ExpectClose(got[i], want[i], abs, rel, std::format("{}[{}]", what, i));
}

void CheckMatrix(const Matrix& got, const Matrix& want, double rel, double abs,
                 const char* what) {
  CheckVector(got.data(), want.data(), rel, abs, what);
}

}  // namespace

// dist: normal, t, chi-square, incomplete beta, binomial vs scipy
TEST(CppVsPython, DistNormalTChiSquareIncompleteBetaBinomialVsScipy) {
  const auto& f = Fx();
  const Vector p = f.Vec("dist.p"), x = f.Vec("dist.x"), nu = f.Vec("dist.nu"),
               pt = f.Vec("dist.pt");
  for (std::size_t i = 0; i < p.size(); ++i)
    EXPECT_REL(dist::NormPpf(p[i]), f.Scalar("dist.norm_ppf", i), 1e-13);
  for (std::size_t i = 0; i < x.size(); ++i)
    EXPECT_NEAR(dist::NormCdf(x[i]), f.Scalar("dist.norm_cdf", i), 1e-15);
  for (std::size_t k = 0; k < nu.size(); ++k) {
    for (std::size_t i = 0; i < x.size(); ++i) {
      EXPECT_NEAR(dist::TCdf(x[i], nu[k]), (f["dist.t_cdf"][k, i]), 1e-13);
      EXPECT_REL(dist::TPdf(x[i], nu[k]), (f["dist.t_pdf"][k, i]), 1e-12);
    }
    for (std::size_t i = 0; i < pt.size(); ++i)
      EXPECT_REL(dist::TPpf(pt[i], nu[k]), (f["dist.t_ppf"][k, i]), 1e-10);
  }
  const Vector xs = f.Vec("dist.chi2_x");
  const double ks[] = {1, 2, 5};
  for (std::size_t k = 0; k < 3; ++k)
    for (std::size_t i = 0; i < xs.size(); ++i)
      EXPECT_REL(dist::Chi2Sf(xs[i], ks[k]), (f["dist.chi2_sf"][k, i]), 1e-11);
  EXPECT_REL(dist::IncompleteBeta(2.5, 0.5, 0.3), f.Scalar("dist.ibeta", 0),
             1e-13);
  EXPECT_REL(dist::IncompleteBeta(10, 3, 0.9), f.Scalar("dist.ibeta", 1),
             1e-13);
  EXPECT_REL(dist::IncompleteBeta(0.5, 7, 0.01), f.Scalar("dist.ibeta", 2),
             1e-13);
  const int kk[] = {0, 2, 4, 9, 15};
  for (std::size_t i = 0; i < 5; ++i)
    EXPECT_REL(dist::BinomCdf(kk[i], 250, 0.01), f.Scalar("dist.binom_cdf", i),
               1e-12);
}

// stats: returns, moments, JB, Ljung-Box, LRV, block resample
TEST(CppVsPython, StatsReturnsMomentsJBLjungBoxLRVBlockResample) {
  const auto& f = Fx();
  const Vector r = f.Vec("stats.r");
  EXPECT_REL(stats::Mean(r), f.Scalar("stats.moments", 0), 1e-12);
  EXPECT_REL(stats::Variance(r), f.Scalar("stats.moments", 1), 1e-12);
  EXPECT_REL(stats::Skewness(r), f.Scalar("stats.moments", 2), 1e-10);
  EXPECT_REL(stats::ExcessKurtosis(r), f.Scalar("stats.moments", 3), 1e-10);
  const auto jb = stats::JarqueBera(r);
  EXPECT_REL(jb.statistic, f.Scalar("stats.jb", 0), 1e-10);
  EXPECT_NEAR(jb.p_value, f.Scalar("stats.jb", 1), 1e-12);
  const auto lb = stats::LjungBox(r, 10);
  EXPECT_REL(lb.statistic, f.Scalar("stats.lb", 0), 1e-10);
  EXPECT_NEAR(lb.p_value, f.Scalar("stats.lb", 1), 1e-10);
  Vector r2 = r;
  for (double& v : r2) v *= v;
  EXPECT_REL(stats::LjungBox(r2, 5).statistic, f.Scalar("stats.lb_sq", 0),
             1e-10);
  const std::size_t lags[] = {1, 2, 5};
  for (std::size_t i = 0; i < 3; ++i)
    EXPECT_REL(stats::Autocorrelation(r, lags[i]), f.Scalar("stats.acf", i),
               1e-10);
  EXPECT_REL(stats::LongRunVariance(r, 5), f.Scalar("stats.lrv", 0), 1e-11);
  EXPECT_REL(stats::LongRunVariance(r, 20), f.Scalar("stats.lrv", 1), 1e-11);
  std::vector<std::size_t> starts;
  for (double s : f.Vec("stats.starts"))
    starts.push_back(static_cast<std::size_t>(s));
  CheckVector(stats::CircularBlockResample(r, 10, starts),
              f.Vec("stats.block_resample"), 0, 0, "block_resample");
  const Vector px = f.Vec("stats.prices");
  CheckVector(stats::SimpleReturns(px), f.Vec("stats.simple"), 1e-12, 1e-17,
              "simple_returns");
  CheckVector(stats::LogReturns(px), f.Vec("stats.log"), 1e-12, 1e-15,
              "log_returns");  // log(b/a) vs log b - log a
}

// vol: EWMA, rolling, ARCH, GARCH/GJR/EGARCH paths and likelihoods
TEST(CppVsPython, VolEWMARollingARCHGARCHGJREGARCHPathsAndLikelihoods) {
  const auto& f = Fx();
  const Vector e = f.Vec("stats.r");
  const double h0 = f.Scalar("vol.h0");
  CheckVector(vol::VariancePath(vol::Ewma{0.94}, e, h0), f.Vec("vol.ewma"),
              1e-12, 0, "ewma");
  Vector roll = vol::RollingVariance(e, 60);
  for (double& v : roll)
    if (std::isnan(v)) v = -1.0;
  CheckVector(roll, f.Vec("vol.rolling"), 1e-10, 0, "rolling");
  const Vector a{0.2, 0.1, 0.05};
  Vector arch = vol::ArchVariance(e, 1e-5, a);
  for (double& v : arch)
    if (std::isnan(v)) v = -1.0;
  CheckVector(arch, f.Vec("vol.arch"), 1e-12, 0, "arch");

  auto run = [&]<class M>(const std::string& kind) {
    const M m = M::From(f.Vec("vol." + kind + ".params"));
    const Vector h = vol::VariancePath(m, e, h0);
    CheckVector(h, f.Vec("vol." + kind + ".path"), 1e-10, 0, kind.c_str());
    EXPECT_REL(vol::LogLikelihood(e, h), f.Scalar("vol." + kind + ".ll_normal"),
               1e-11);
    EXPECT_REL(vol::LogLikelihood(e, h, vol::Innovations::kStudentT, 6.0),
               f.Scalar("vol." + kind + ".ll_t6"), 1e-11);
  };
  run.operator()<vol::Garch11>("garch");
  run.operator()<vol::GjrGarch>("gjr");
  run.operator()<vol::Egarch>("egarch");
}

// vol: QMLE fits reach the same optimum as scipy
TEST(CppVsPython, VolQMLEFitsReachTheSameOptimumAsScipy) {
  const auto& f = Fx();
  const Vector e = f.Vec("stats.r");
  // Different optimisers, same likelihood surface: the maxima must agree.
  const auto g = vol::Fit<vol::Garch11>(e);
  EXPECT_NEAR(g.log_likelihood, f.Scalar("vol.fit.garch.ll"), 1e-3);
  CheckVector(g.model.Params(), f.Vec("vol.fit.garch.params"), 2e-2, 1e-8,
              "garch params");
  const auto gt = vol::Fit<vol::Garch11>(e, {vol::Innovations::kStudentT});
  EXPECT_NEAR(gt.log_likelihood, f.Scalar("vol.fit.garch_t.ll"), 1e-3);
  EXPECT_REL(*gt.nu, f.Scalar("vol.fit.garch_t.params", 3), 2e-2);
  const auto gj = vol::Fit<vol::GjrGarch>(e);
  EXPECT_NEAR(gj.log_likelihood, f.Scalar("vol.fit.gjr.ll"), 1e-3);
  const auto eg = vol::Fit<vol::Egarch>(e);
  EXPECT_NEAR(eg.log_likelihood, f.Scalar("vol.fit.egarch.ll"), 1e-3);
  EXPECT_TRUE(g.converged);
}

// arima: CSS objective, fitted optimum and walk-forward forecasts
TEST(CppVsPython, ArimaCSSObjectiveFittedOptimumAndWalkForwardForecasts) {
  const auto& f = Fx();
  const Vector y = f.Vec("arima.y");
  const Vector w = mean::Difference(y, 1);
  const mean::Arima m{{1, 1, 1}, 1e-4, {0.1}, {-0.2}};
  EXPECT_REL(m.Css(w), f.Scalar("arima.css_at"), 1e-12);
  for (auto [p, q] : {std::pair{1, 0}, {0, 1}, {1, 1}}) {
    const auto fit = mean::FitArimaCss(y, {p, 1, q});
    EXPECT_REL(fit.Css(w), f.Scalar(std::format("arima.fit{}1{}.css", p, q)),
               1e-7);
  }
  CheckVector(mean::OneStepLevelForecasts(m, y, 1200), f.Vec("arima.fc"), 1e-13,
              0, "arima forecasts");
}

// risk: empirical (plain, weighted, interpolated), normal, t, delta-normal
TEST(CppVsPython, RiskEmpiricalPlainWeightedInterpolatedNormalTDeltaNormal) {
  const auto& f = Fx();
  const Vector l = f.Vec("risk.losses"), p = f.Vec("risk.probs");
  for (double c : {0.95, 0.975, 0.99}) {
    const auto e = risk::EmpiricalTail(l, Confidence{c});
    EXPECT_NEAR(e.var, f.Scalar(std::format("risk.emp.{}", c), 0), 0);
    EXPECT_REL(e.es, f.Scalar(std::format("risk.emp.{}", c), 1), 1e-12);
    const auto we = risk::EmpiricalTail(l, p, Confidence{c});
    EXPECT_NEAR(we.var, f.Scalar(std::format("risk.wemp.{}", c), 0), 0);
    EXPECT_REL(we.es, f.Scalar(std::format("risk.wemp.{}", c), 1), 1e-10);
    const auto ie = risk::InterpolatedTail(l, Confidence{c});
    EXPECT_REL(ie.var, f.Scalar(std::format("risk.interp.{}", c), 0), 1e-12);
    EXPECT_REL(ie.es, f.Scalar(std::format("risk.interp.{}", c), 1), 1e-12);
  }
  const auto n1 = risk::NormalTail(-120, 15'000, Confidence{0.99});
  const auto n2 = risk::NormalTail(500, 12'000, Confidence{0.975});
  CheckVector(Vector{n1.var, n1.es, n2.var, n2.es}, f.Vec("risk.normal"), 1e-13,
              0, "normal");
  const auto t1 = risk::StudentTTail(10, 900, 4, Confidence{0.99});
  const auto t2 = risk::StudentTTail(0, 1, 2.5, Confidence{0.975});
  CheckVector(Vector{t1.var, t1.es, t2.var, t2.es}, f.Vec("risk.t"), 1e-10, 0,
              "student t");
  EXPECT_REL(risk::EffectiveSampleSize(p), f.Scalar("risk.ess"), 1e-12);
  const auto dn = risk::DeltaNormal(f.Vec("risk.w"), f.Vec("risk.mu"),
                                    f["risk.cov"], Confidence{0.99});
  CheckVector(Vector{dn.var, dn.es}, f.Vec("risk.delta_normal"), 1e-12, 0,
              "delta-normal");
  CheckMatrix(risk::Correlate(f["risk.Z"], f["risk.cov"]), f["risk.correlated"],
              1e-12, 1e-18, "correlate");
}

// evt: GPD likelihood, MLE vs scipy.genpareto.fit, POT tail
TEST(CppVsPython, EvtGPDLikelihoodMLEVsScipyGenparetoFitPOTTail) {
  const auto& f = Fx();
  const Vector y = f.Vec("evt.excess");
  EXPECT_REL((evt::Gpd{0.3, 1.8}.LogLikelihood(y)), f.Scalar("evt.ll_at", 0),
             1e-12);
  // xi < 0 puts a finite endpoint (25) below the largest excess: both sides
  // must report an impossible sample, i.e. -inf.
  EXPECT_EQ((evt::Gpd{-0.1, 2.5}.LogLikelihood(y)), f.Scalar("evt.ll_at", 1));
  EXPECT_REL((evt::Gpd{0.0, 2.0}.LogLikelihood(y)), f.Scalar("evt.ll_at", 2),
             1e-12);
  const auto g = evt::FitGpd(y);
  EXPECT_TRUE(g.has_value());
  EXPECT_NEAR(g->LogLikelihood(y), f.Scalar("evt.fit", 2),
              1e-6);  // C++ optimum at least as good
  EXPECT_TRUE(g->LogLikelihood(y) >= f.Scalar("evt.fit", 2) - 1e-6);
  EXPECT_REL(g->xi, f.Scalar("evt.fit", 0), 1e-3);
  EXPECT_REL(g->beta, f.Scalar("evt.fit", 1), 1e-3);
  const evt::PotModel a{25'000, 0.05, 0, {0.2, 6'000}},
      b{1.0, 0.1, 0, {-0.2, 0.5}};
  const auto r1 = *a.Estimate(Confidence{0.99}),
             r2 = *a.Estimate(Confidence{0.999}),
             r3 = *b.Estimate(Confidence{0.995});
  CheckVector(Vector{r1.var, r1.es, r2.var, r2.es, r3.var, r3.es},
              f.Vec("evt.pot"), 1e-13, 0, "pot");
}

// rates: curves, bootstrap, bonds, key rates, swaps, Vasicek, CIR
TEST(CppVsPython, RatesCurvesBootstrapBondsKeyRatesSwapsVasicekCIR) {
  const auto& f = Fx();
  const rates::ZeroCurve zc(f.Vec("rates.tenors"), f.Vec("rates.zeros"));
  const Vector tq = f.Vec("rates.tq");
  for (std::size_t i = 0; i < tq.size(); ++i)
    EXPECT_REL(zc.Df(tq[i]), f.Scalar("rates.zero_df", i), 1e-14);
  const std::array<rates::AnnualQuote, 3> q{
      {{1, 0, 96}, {2, 5, 100}, {3, 5.5, 100}}};
  const Vector boot = *rates::BootstrapAnnual(q);
  CheckVector(boot, f.Vec("rates.boot"), 1e-14, 0, "bootstrap");
  const rates::DiscountCurve dc({1, 2, 3}, boot);
  const double ts[] = {0.5, 1.5, 2.25, 3.0, 4.0};
  for (std::size_t i = 0; i < 5; ++i)
    EXPECT_REL(dc.Df(ts[i]), f.Scalar("rates.loglin_df", i), 1e-13);

  const rates::FixedBond bonds[] = {{5e6, 0.04, 5.0, 2},
                                    {4e6, 0.045, 10.0, 2},
                                    {100.0, 0.0, 3.0, 1},
                                    {1e6, 0.07, 30.0, 4}};
  const auto& rows = f["rates.bonds"];
  std::size_t k = 0;
  for (const auto& b : bonds)
    for (double y : {0.0373, 0.01, 0.08}) {
      const ConstSpan w = rows.row(k++);
      EXPECT_REL(b.Price(y), w[0], 1e-13);
      EXPECT_REL(b.ModifiedDuration(y), w[1],
                 1e-7);  // Python uses finite differences
      EXPECT_REL(b.Convexity(y), w[2], 1e-5);
      EXPECT_REL(b.Dv01(y), w[3], 1e-9);
      EXPECT_NEAR(*b.Yield(w[0]), w[4], 1e-12);
      EXPECT_REL(b.Price(zc), w[5], 1e-13);
    }
  const rates::FixedBond b10{4e6, 0.045, 10.0, 2};
  CheckVector(rates::KeyRateDv01(
                  [&](const rates::ZeroCurve& c) { return b10.Price(c); }, zc),
              f.Vec("rates.krd10"), 1e-8, 1e-8, "krd");
  EXPECT_REL(rates::ParSwapRate(zc, 5.0), f.Scalar("rates.swap", 0), 1e-13);
  EXPECT_REL(rates::ParSwapRate(zc, 10.0, 2), f.Scalar("rates.swap", 1), 1e-13);
  const rates::Vasicek v{0.6, 0.04, 0.012};
  CheckVector(v.Path(0.03, 1.0 / 12, f.Vec("rates.vz")),
              f.Vec("rates.vasicek_path"), 1e-12, 1e-16, "vasicek path");
  const double taus[] = {0.5, 2, 10, 30};
  for (std::size_t i = 0; i < 4; ++i)
    EXPECT_REL(v.ZeroCouponPrice(0.03, taus[i]),
               f.Scalar("rates.vasicek_zcb", i), 1e-13);
  const auto cal =
      *rates::Vasicek::Calibrate(f.Vec("rates.vasicek_long"), 1.0 / 52);
  CheckVector(Vector{cal.kappa, cal.theta, cal.sigma},
              f.Vec("rates.vasicek_cal"), 1e-8, 0, "vasicek calibration");
  const rates::Cir c1{0.8, 0.04, 0.1}, c2{0.3, 0.05, 0.2};
  // conditional variance closed form vs scipy's noncentral chi-square variance
  CheckVector(
      Vector{c1.ConditionalMean(0.03, 0.5), c1.ConditionalVariance(0.03, 0.5),
             c2.ConditionalMean(0.01, 2.0), c2.ConditionalVariance(0.01, 2.0)},
      f.Vec("rates.cir"), 1e-12, 0, "cir moments");
}

// options: analytic Greeks vs Python finite differences
TEST(CppVsPython, OptionsAnalyticGreeksVsPythonFiniteDifferences) {
  const auto& rows = Fx()["opt.cases"];
  for (std::size_t i = 0; i < rows.rows(); ++i) {
    const ConstSpan w = rows.row(i);
    const options::European o{
        w[0] == 0 ? options::Kind::kCall : options::Kind::kPut, w[2], w[3]};
    const auto g = options::BlackScholes(o, {w[1], w[4], w[5], w[6]});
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
  const auto& f = Fx();
  const Matrix s = portfolio::SampleCovariance(f["pf.X"]);
  CheckMatrix(s, f["pf.S"], 1e-12, 1e-20, "sample cov");
  CheckMatrix(portfolio::ShrinkToDiagonal(s, 0.3), f["pf.shrink"], 1e-12, 1e-20,
              "shrink");
  CheckMatrix(portfolio::EwmaCovariance(f["pf.X"], 0.97, s), f["pf.ewma"],
              1e-11, 1e-20, "ewma cov");
  const auto pc = portfolio::ComputePca(s);
  CheckVector(pc.eig.values, f.Vec("pf.eigval"), 1e-11, 1e-20, "eigenvalues");
  CheckMatrix(pc.eig.vectors, f["pf.eigvec"], 1e-8, 1e-9, "eigenvectors");
  CheckMatrix(portfolio::GaussianCopula(f["risk.Z"], f["pf.corr"]),
              f["pf.gcop"], 1e-12, 1e-15, "gaussian copula");
  CheckMatrix(
      portfolio::TCopula(f["risk.Z"], f.Vec("pf.chi"), f["pf.corr"], 5.0),
      f["pf.tcop"], 1e-11, 1e-13, "t copula");
  const Vector l = f.Vec("risk.losses");
  CheckVector(portfolio::PseudoObservations(ConstSpan{l}.first(200)),
              f.Vec("pf.pobs"), 1e-15, 0, "pseudo obs");
  CheckVector(Vector{portfolio::TTailDependence(0.5, 4),
                     portfolio::TTailDependence(0.9, 10),
                     portfolio::TTailDependence(-0.3, 3)},
              f.Vec("pf.taildep"), 1e-11, 1e-15, "tail dependence");
  const auto eu = portfolio::NormalVarEuler(f.Vec("risk.w"), f["risk.cov"],
                                            Confidence{0.99});
  Vector got{eu.total};
  got.insert(got.end(), eu.marginal.begin(), eu.marginal.end());
  got.insert(got.end(), eu.component.begin(), eu.component.end());
  CheckVector(got, f.Vec("pf.euler"), 1e-12, 1e-12, "euler");
  for (auto [key, c, weighted] :
       {std::tuple{"pf.esattr", 0.99, false}, {"pf.esattr_w", 0.975, true}}) {
    const Vector w = weighted ? risk::ExponentialWeights(500, 0.99) : Vector{};
    const auto a = portfolio::AttributeEs(f["pf.L"], Confidence{c}, w);
    Vector g{a.portfolio.var, a.portfolio.es};
    g.insert(g.end(), a.contributions.begin(), a.contributions.end());
    CheckVector(g, f.Vec(key), 1e-10, 1e-9, key);
  }
}

// backtest: Kupiec, Christoffersen, binomial, scoring rules
TEST(CppVsPython, BacktestKupiecChristoffersenBinomialScoringRules) {
  const auto& f = Fx();
  std::vector<int> hits;
  for (double h : f.Vec("bt.hits")) hits.push_back(static_cast<int>(h));
  int x = 0;
  for (int h : hits) x += h;
  const auto k1 = backtest::Kupiec(1000, x, Confidence{0.99}),
             k2 = backtest::Kupiec(250, 0, Confidence{0.99}),
             k3 = backtest::Kupiec(1000, 20, Confidence{0.99});
  CheckVector(Vector{k1.statistic, k1.p_value, k2.statistic, k2.p_value,
                     k3.statistic, k3.p_value},
              f.Vec("bt.kupiec"), 1e-10, 1e-13, "kupiec");
  const auto ci = backtest::ChristoffersenIndependence(hits);
  CheckVector(Vector{ci.statistic, ci.p_value}, f.Vec("bt.christ"), 1e-10,
              1e-13, "christoffersen");
  EXPECT_REL(backtest::BinomialUpperTail(1000, x, Confidence{0.99}),
             f.Scalar("bt.binom_tail"), 1e-10);
  const auto& sc = f["bt.scores"];
  const double cases[4][3] = {{110'000, 60'000, 90'000},
                              {50'000, 60'000, 90'000},
                              {1.0, 2.0, 2.5},
                              {3.2, 2.0, 2.5}};
  for (std::size_t i = 0; i < 4; ++i) {
    const Confidence c{0.975};
    EXPECT_REL(backtest::Pinball(cases[i][0], cases[i][1], c), (sc[i, 0]),
               1e-13);
    EXPECT_REL(backtest::EsResidual(cases[i][0], cases[i][1], cases[i][2], c),
               (sc[i, 1]), 1e-13);
    EXPECT_REL(backtest::Fz0(cases[i][0], cases[i][1], cases[i][2], c),
               (sc[i, 2]), 1e-13);
  }
}

// capital: FRTB bucket, liquidity-horizon ES, Sharpe, drawdown
TEST(CppVsPython, CapitalFRTBBucketLiquidityHorizonESSharpeDrawdown) {
  const auto& f = Fx();
  EXPECT_REL(capital::FrtbBucketCharge(
                 Vector{45'000, -20'000, 12'000},
                 Matrix{{1, 0.5, 0.3}, {0.5, 1, 0.4}, {0.3, 0.4, 1}}),
             f.Scalar("cap.frtb"), 1e-13);
  EXPECT_REL(capital::LiquidityAdjustedEs(Vector{1.0, 0.6, 0.3, 0.2, 0.1},
                                          Vector{10, 20, 40, 60, 120}),
             f.Scalar("cap.lhes"), 1e-13);
  const Vector r = f.Vec("stats.r");
  EXPECT_REL(capital::SharpeRatio(r), f.Scalar("cap.perf", 0), 1e-11);
  EXPECT_REL(capital::MaxDrawdown(r), f.Scalar("cap.perf", 1), 1e-12);
}

// case book: full repricing of the teaching book vs Python
TEST(CppVsPython, CaseBookFullRepricingOfTheTeachingBookVsPython) {
  const auto& f = Fx();
  const cases::TeachingBook book;
  const cases::MarketState m{{0.0347, 0.0373, 0.0417}, 1.1736, 0.10};
  const auto v = book.Values(m);
  CheckVector(Vector(v.begin(), v.end()), f.Vec("case.values"), 1e-13, 1e-8,
              "values");
  CheckMatrix(book.LossTable(m, f["case.shocks"]), f["case.losses"], 1e-10,
              1e-6, "loss table");
}
