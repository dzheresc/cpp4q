// C++ implementation vs the book: the worked numbers printed in the handbook,
// and the defining identities/integrals behind each closed form.
#include <array>
#include <random>

#include "mrm.h"
#include "tests/test_util.h"

using namespace cpp4q::mrm;
using namespace cpp4q::mrm::literals;

namespace {
/// (1/(1-c)) * integral_c^1 q(u) du by the midpoint rule: ES from its
/// definition.
template <class Q>
double es_from_quantiles(Q&& q, double c, int n = 400'000) {
  double s = 0;
  for (int i = 0; i < n; ++i) s += q(c + (1 - c) * (i + 0.5) / n);
  return s / n;
}
}  // namespace

// =============================================================== Module 1 ==

// 1.2 EUR cash revaluation and loss
TEST(CppVsBook, Sec1_2_EURCashRevaluationAndLoss) {
  EXPECT_NEAR(2e6 * 1.1736, 2'347'200, 1e-6);
  EXPECT_NEAR(stats::fx_cash_loss(2e6, 1.1736, std::log(0.98)), 46'944, 1e-6);
}

// 1.5 EWMA half-life
TEST(CppVsBook, Sec1_5_EWMAHalfLife) {
  EXPECT_NEAR(vol::Ewma{0.94}.half_life(), 11.2, 0.05);
  EXPECT_NEAR(vol::Ewma{0.97}.half_life(), 22.76, 0.01);
}

// 1.8 standard error and Gaussian 4-sigma tail
TEST(CppVsBook, Sec1_8_StandardErrorAndGaussian4SigmaTail) {
  EXPECT_NEAR(0.01 / std::sqrt(500.0), 0.000447, 5e-7);
  EXPECT_NEAR(1 - dist::norm_cdf(4.0), 0.000032, 5e-7);
  const Vector four{0.02, -0.02, 0.02, -0.02};
  EXPECT_NEAR(stats::compound(four), -0.0008, 1e-6);
}

// 1.9 AR(1) conditional mean
TEST(CppVsBook, Sec1_9_AR1ConditionalMean) {
  const mean::Ar1 m{0.0001, 0.15};
  EXPECT_NEAR(m.forecast(-0.012), -0.001715, 1e-9);
  EXPECT_NEAR(m.forecast(-0.012, 2), -0.00017225, 1e-9);
}

// 1.10 EWMA update, normal VaR and breach
TEST(CppVsBook, Sec1_10_EWMAUpdateNormalVaRAndBreach) {
  const double h = vol::Ewma{0.94}.next(0.0001, -0.03);
  EXPECT_NEAR(h, 0.000148, 1e-12);
  EXPECT_NEAR(std::sqrt(h), 0.01217, 1e-5);
  const auto t = risk::normal_tail(0, 1e6 * 0.01, 99_conf);
  EXPECT_NEAR(t.var, 23'263, 1);
  EXPECT_TRUE(30'000 > t.var);
}

// 1.10 GARCH long-run and k-step variance
TEST(CppVsBook, Sec1_10_GARCHLongRunAndKStepVariance) {
  const vol::Garch11 g{0.000002, 0.08, 0.90};
  EXPECT_REL(g.unconditional(), 0.0001, 1e-12);
  EXPECT_REL(g.expected_variance(0.0004, 3), 0.00038812, 1e-12);
  EXPECT_NEAR(g.horizon_variance(0.0004, 3) / 3, 0.00039404, 1e-8);
  // closed form == iterated expectations
  double e = 0.0004;
  for (int k = 1; k < 40; ++k, e = g.omega + g.persistence() * e)
    EXPECT_REL(g.expected_variance(0.0004, k), e, 1e-12);
  // EWMA is the omega = 0 boundary case
  const auto ge = vol::Garch11::from_ewma({0.94});
  EXPECT_REL(ge.next(0.0001, -0.03), 0.000148, 1e-12);
}

// 1.3 unit-variance t innovation scale
TEST(CppVsBook, Sec1_3_UnitVarianceTInnovationScale) {
  std::mt19937_64 rng(1);
  std::student_t_distribution<double> t(6.0);
  double s = 0;
  const int n = 400'000;
  const double k = dist::t_unit_variance_scale(6.0);
  for (int i = 0; i < n; ++i) s += square(k * t(rng));
  EXPECT_NEAR(s / n, 1.0, 0.02);
}

// =============================================================== Module 2 ==

// 2.1 hand calculation with the inverse empirical CDF
TEST(CppVsBook, Sec2_1_HandCalculationWithTheInverseEmpiricalCDF) {
  const Vector l{-10, 0, 5, 40};
  auto a = risk::empirical_tail(l, Confidence{0.75});
  EXPECT_NEAR(a.var, 5, 0);
  EXPECT_NEAR(a.es, 40, 1e-12);
  auto b = risk::empirical_tail(l, Confidence{0.80});
  EXPECT_NEAR(b.var, 40, 0);
  EXPECT_NEAR(b.es, 40, 1e-12);
  auto c = risk::empirical_tail(l, Confidence{0.70});
  EXPECT_NEAR(c.var, 5, 0);
  EXPECT_NEAR(c.es, 34.1666666667, 1e-9);
}

// 2.1 VaR fails subadditivity, ES does not
TEST(CppVsBook, Sec2_1_VaRFailsSubadditivityESDoesNot) {
  const double p = 0.0075;
  const Vector single{0, 100}, ps{1 - p, p};
  EXPECT_NEAR(risk::empirical_tail(single, ps, 99_conf).var, 0, 0);
  const Vector port{0, 100, 200}, pp{(1 - p) * (1 - p), 2 * p * (1 - p), p * p};
  const auto tp = risk::empirical_tail(port, pp, 99_conf);
  EXPECT_NEAR(tp.var, 100, 0);
  EXPECT_TRUE(tp.es <= 2 * risk::empirical_tail(single, ps, 99_conf).es + 1e-9);
}

// 2.2 normal VaR and ES
TEST(CppVsBook, Sec2_2_NormalVaRAndES) {
  const auto t = risk::normal_tail(0, 10'000, 99_conf);
  EXPECT_NEAR(t.var, 23'263, 1);
  EXPECT_NEAR(t.es, 26'652, 1);
}

// 2.2 normal and t ES equal the quantile integral
TEST(CppVsBook, Sec2_2_NormalAndTESEqualTheQuantileIntegral) {
  for (double c : {0.95, 0.975, 0.99, 0.999}) {
    const auto n = risk::normal_tail(1.0, 2.0, Confidence{c});
    EXPECT_REL(n.es,
               es_from_quantiles(
                   [](double u) { return 1.0 + 2.0 * dist::norm_ppf(u); }, c),
               2e-5);
  }
  for (double nu : {3.0, 4.5, 8.0, 30.0}) {
    const auto t = risk::student_t_tail(0.5, 1.5, nu, 99_conf);
    EXPECT_REL(
        t.es,
        es_from_quantiles(
            [nu](double u) { return 0.5 + 1.5 * dist::t_ppf(u, nu); }, 0.99),
        5e-4);
  }
}

// 2.6 quantiles move abruptly with the worst observation
TEST(CppVsBook, Sec2_6_QuantilesMoveAbruptlyWithTheWorstObservation) {
  Vector l(250);
  for (std::size_t i = 0; i < 247; ++i)
    l[i] = -50'000 + 110'000.0 * static_cast<double>(i) / 246;
  l[247] = 72'000;
  l[248] = 90'000;
  l[249] = 120'000;
  auto a = risk::empirical_tail(l, 99_conf);
  EXPECT_NEAR(a.var, 72'000, 0);
  EXPECT_NEAR(a.es, 98'400, 1e-6);
  l[249] = 160'000;
  auto b = risk::empirical_tail(l, 99_conf);
  EXPECT_NEAR(b.var, 72'000, 0);
  EXPECT_NEAR(b.es, 114'400, 1e-6);
}

// 2.6 jump-to-default discontinuity
TEST(CppVsBook, Sec2_6_JumpToDefaultDiscontinuity) {
  const Vector l{0, 1e6}, p{0.98, 0.02};
  auto a = risk::empirical_tail(l, p, 98_conf);
  EXPECT_NEAR(a.var, 0, 0);
  EXPECT_NEAR(a.es, 1e6, 1e-6);
  auto b = risk::empirical_tail(l, p, 99_conf);
  EXPECT_NEAR(b.var, 1e6, 0);
}

// 2.7 weighted historical example and ESS
TEST(CppVsBook, Sec2_7_WeightedHistoricalExampleAndESS) {
  const Vector l{0, 10, 15, 40}, p{0.1, 0.2, 0.4, 0.3};
  auto t = risk::empirical_tail(l, p, 65_conf);
  EXPECT_NEAR(t.var, 15, 0);
  EXPECT_NEAR(t.es, 36.43, 0.005);
  const Vector w = risk::exponential_weights(500, 0.99);
  const double lam = 0.99, n = 500;
  const double closed = square(1 - std::pow(lam, n)) / square(1 - lam) /
                        ((1 - std::pow(lam, 2 * n)) / (1 - lam * lam));
  EXPECT_REL(risk::effective_sample_size(w), closed, 1e-10);
}

// 2.8 expected tail counts
TEST(CppVsBook, Sec2_8_ExpectedTailCounts) {
  EXPECT_NEAR(risk::expected_tail_count(5'000, 99_conf), 50, 1e-9);
  EXPECT_NEAR(risk::expected_tail_count(100'000, 99_conf), 1'000, 1e-9);
}

// 2.8 Monte Carlo linear book converges to analytic normal
TEST(CppVsBook, Sec2_8_MonteCarloLinearBookConvergesToAnalyticNormal) {
  std::mt19937_64 rng(42);
  const Matrix cov{{4e-5, 1e-5}, {1e-5, 2e-5}};
  const Vector w{1e6, -5e5};
  const Matrix x =
      risk::correlate(risk::standard_normals(400'000, 2, rng, true), cov);
  Vector l(x.rows());
  for (std::size_t i = 0; i < l.size(); ++i) l[i] = -dot(w, x.row(i));
  const auto mc = risk::empirical_tail(l, 99_conf);
  const auto an = risk::delta_normal(w, Vector{0, 0}, cov, 99_conf);
  EXPECT_REL(mc.var, an.var, 0.01);
  EXPECT_REL(mc.es, an.es, 0.01);
}

// 2.9 EVT worked example and quantile-integral ES
TEST(CppVsBook, Sec2_9_EVTWorkedExampleAndQuantileIntegralES) {
  const evt::PotModel m{25'000, 0.05, 50, {0.2, 6'000}};
  auto t = m.tail(99_conf);
  EXPECT_TRUE(t.has_value());
  EXPECT_NEAR(t->var, 36'392, 1);
  EXPECT_NEAR(t->es, 46'740, 1);
  // q_c is the inverse of the tail probability, ES integrates q_u
  EXPECT_REL(m.tail_probability(t->var), 0.01, 1e-12);
  auto q = [&](double u) { return m.tail(Confidence{u})->var; };
  EXPECT_REL(t->es, es_from_quantiles(q, 0.99, 200'000), 2e-4);
  // xi -> 0 limit, xi >= 1 refusal, threshold stability
  const evt::PotModel e0{10, 0.05, 50, {0.0, 3}}, e1{10, 0.05, 50, {1e-9, 3}};
  EXPECT_REL(e0.tail(99_conf)->var, e1.tail(99_conf)->var, 1e-7);
  const evt::PotModel heavy{10, 0.05, 50, {1.1, 3}};
  EXPECT_FALSE(heavy.tail(99_conf).has_value());
  EXPECT_NEAR(m.gpd.scale_at(25'000, 30'000), 7'000, 1e-9);
}

// =============================================================== Module 3 ==

// 3.1/3.7 bootstrap a classroom curve
TEST(CppVsBook, Sec3_1_3_7_BootstrapAClassroomCurve) {
  const std::array<rates::AnnualQuote, 3> q{
      {{1, 0, 96}, {2, 5, 100}, {3, 5.5, 100}}};
  auto d = rates::bootstrap_annual(q);
  EXPECT_TRUE(d.has_value());
  EXPECT_NEAR((*d)[0], 0.960000, 5e-7);
  EXPECT_NEAR((*d)[1], 0.906667, 5e-7);
  EXPECT_NEAR((*d)[2], 0.850553, 5e-7);
  const rates::DiscountCurve c({1, 2, 3}, *d);
  EXPECT_NEAR(rates::zero_rate(c, 2.0), 0.049, 1e-3);
  EXPECT_NEAR(rates::simple_forward(c, 1.0, 2.0), 0.0588, 1e-4);
  EXPECT_NEAR(5 * c.df(1) + 105 * c.df(2), 100, 1e-9);
  // log-linear DF interpolation => constant instantaneous forward on a segment
  EXPECT_REL(rates::forward_rate(c, 1.0, 1.5), rates::forward_rate(c, 1.5, 2.0),
             1e-12);
}

// 3.2 five-year bond: price, duration, DV01, convexity
TEST(CppVsBook, Sec3_2_FiveYearBondPriceDurationDV01Convexity) {
  const rates::FixedBond b{5e6, 0.04, 5.0, 2};
  const double y = 0.0373, p = b.price(y);
  EXPECT_NEAR(p, 5'061'063, 1);
  EXPECT_NEAR(b.modified_duration(y), 4.5003, 1e-4);
  EXPECT_NEAR(b.dv01(y), -2'277, 1);
  EXPECT_NEAR(p - b.price(y + 0.01), 221'908, 1);
  auto [dur, dur_cx] = b.taylor_pnl(y, 0.01);
  EXPECT_NEAR(-dur, 227'762, 2);
  EXPECT_NEAR(-dur_cx, 221'795, 3);
  EXPECT_NEAR(*b.yield(p), y, 1e-12);
  // analytic derivatives vs finite differences
  const double h = 1e-6;
  EXPECT_REL(b.modified_duration(y),
             -(b.price(y + h) - b.price(y - h)) / (2 * h * p), 1e-7);
  const double h2 = 1e-4;
  EXPECT_REL(b.convexity(y),
             (b.price(y + h2) - 2 * p + b.price(y - h2)) / (h2 * h2 * p), 1e-5);
}

// 3.2 key-rate ladder sums to the parallel DV01
TEST(CppVsBook, Sec3_2_KeyRateLadderSumsToTheParallelDV01) {
  const rates::ZeroCurve c({2, 5, 10}, {0.0347, 0.0373, 0.0417});
  const rates::FixedBond b{4e6, 0.045, 10, 2};
  auto pv = [&](const rates::ZeroCurve& cc) { return b.price(cc); };
  const Vector krd = rates::key_rate_dv01(pv, c);
  const double parallel = b.price(c.parallel(basis_point)) - b.price(c);
  EXPECT_REL(krd[0] + krd[1] + krd[2], parallel,
             1e-4);              // equal up to convexity
  EXPECT_TRUE(krd[2] < krd[0]);  // long end dominates a 10y bond
}

// 3.3/3.9 Vasicek calibration example and zero-coupon duration
TEST(CppVsBook, Sec3_3_3_9_VasicekCalibrationExampleAndZeroCouponDuration) {
  auto v = rates::Vasicek::from_ar1(0.002, 0.95, 0.004, 1.0 / 12);
  EXPECT_TRUE(v.has_value());
  EXPECT_NEAR(v->theta, 0.04, 1e-12);
  EXPECT_NEAR(v->kappa, 0.6155, 1e-4);
  EXPECT_NEAR(v->sigma, 0.01421, 1e-5);
  const rates::Vasicek m{0.4, 0.05, 0.01};
  const double h = 1e-6, tau = 7;
  const double dlogp = (std::log(m.zero_coupon_price(0.03 + h, tau)) -
                        std::log(m.zero_coupon_price(0.03 - h, tau))) /
                       (2 * h);
  EXPECT_REL(-dlogp, (1 - std::exp(-0.4 * tau)) / 0.4, 1e-7);
}

// 3.3 CIR exact sampler matches conditional moments, never negative
TEST(CppVsBook, Sec3_3_CIRExactSamplerMatchesConditionalMomentsNeverNegative) {
  const rates::Cir m{0.8, 0.04, 0.1};
  std::mt19937_64 rng(9);
  const int n = 200'000;
  double s = 0, s2 = 0, mn = 1;
  for (int i = 0; i < n; ++i) {
    const double r = m.step(0.03, 0.5, rng);
    s += r;
    s2 += r * r;
    mn = std::min(mn, r);
  }
  const double mean = s / n, var = s2 / n - mean * mean;
  EXPECT_REL(mean, m.conditional_mean(0.03, 0.5), 3e-3);
  EXPECT_REL(var, m.conditional_variance(0.03, 0.5), 2e-2);
  EXPECT_TRUE(mn >= 0.0);
  EXPECT_TRUE(m.feller());
}

// 3.4/3.5 FX put: parity, book delta and the delta-gamma table
TEST(CppVsBook, Sec3_4_3_5_FXPutParityBookDeltaAndTheDeltaGammaTable) {
  const options::European put{options::Kind::put, 1.15, 0.5},
      call{options::Kind::call, 1.15, 0.5};
  const options::MarketInputs m{1.1736, 0.0347, 0.02, 0.10};
  const auto gp = options::black_scholes(put, m),
             gc = options::black_scholes(call, m);
  EXPECT_NEAR(gc.price - gp.price,
              m.spot * std::exp(-m.q * 0.5) - 1.15 * std::exp(-m.r * 0.5),
              1e-15);
  EXPECT_NEAR(gp.delta, -0.3315, 1e-4);
  struct Row {
    double move, full, delta_only, delta_gamma;
  };
  for (auto [mv, full, d_only, dg] :
       {Row{-0.10, 70'861, 38'906, 68'833}, Row{-0.05, 27'529, 19'453, 26'935},
        Row{0.05, -13'003, -19'453, -11'971},
        Row{0.10, -17'502, -38'906, -8'979}}) {
    auto shocked = m;
    shocked.spot *= 1 + mv;
    // the book holds the option short: loss = + change in option value
    EXPECT_NEAR(options::full_pnl(put, 1e6, m, shocked), full, 2);
    const auto t = options::spot_taylor(gp, 1e6, m.spot * mv);
    EXPECT_NEAR(t.delta_only, d_only, 2);
    EXPECT_NEAR(t.delta_gamma, dg, 3);
  }
  // 3.8: short put contributes +331,510 EUR of delta, book about +2.33m
  EXPECT_NEAR(-1e6 * gp.delta, 331'510, 100);
  EXPECT_NEAR(2e6 - 1e6 * gp.delta, 2.33e6, 5e3);
  // implied vol round trip
  EXPECT_NEAR(*options::implied_vol(put, m, gp.price), 0.10, 1e-10);
}

// 3.4/3.7 swap par rate and FX forward identities
TEST(CppVsBook, Sec3_4_3_7_SwapParRateAndFXForwardIdentities) {
  const rates::ZeroCurve c({1, 30}, {0.035, 0.035});
  const double k = rates::par_swap_rate(c, 5.0);
  double floating = 0;
  for (int t = 1; t <= 5; ++t)
    floating += c.df(t) * (c.df(t - 1) / c.df(t) - 1);
  EXPECT_REL(k * rates::annuity(c, 5.0), floating, 1e-12);
  EXPECT_NEAR(rates::receive_fixed_swap_value(c, 5e6, k, 5.0), 0.0, 1e-6);
  EXPECT_TRUE(rates::receive_fixed_swap_value(c.parallel(0.01), 5e6, k, 5.0) <
              0);  // receiver loses as rates rise
  EXPECT_NEAR(rates::fx_forward_value(3e6, 1.16, 1.12, 1.0), 120'000, 1e-6);
}

// 3.10 banking-book EVE and NII
TEST(CppVsBook, Sec3_10_BankingBookEVEAndNII) {
  EXPECT_NEAR(rates::eve_change(100e6, 4, 90e6, 1, 0.01), -3.1e6, 1e-6);
  EXPECT_NEAR(rates::nii_change(35e6, 60e6, 0.01), -250'000, 1e-6);
}

// =============================================================== Module 4 ==

// 4.2/4.8 two-factor volatility and VaR
TEST(CppVsBook, Sec4_2_4_8_TwoFactorVolatilityAndVaR) {
  EXPECT_NEAR(portfolio::two_asset_vol(40'000, 30'000, 0.25), 55'678, 1);
  EXPECT_NEAR(portfolio::two_asset_vol(40'000, 30'000, 0.80), 66'483, 1);
  EXPECT_NEAR(
      dist::norm_ppf(0.99) * portfolio::two_asset_vol(40'000, 30'000, 0.25),
      129'526, 2);
  EXPECT_NEAR(
      dist::norm_ppf(0.99) * portfolio::two_asset_vol(40'000, 30'000, 0.80),
      154'663, 2);
}

// 4.3/4.9 PCA of two equal-variance correlated changes
TEST(CppVsBook, Sec4_3_4_9_PCAOfTwoEqualVarianceCorrelatedChanges) {
  const auto p = portfolio::pca(Matrix{{1, 0.9}, {0.9, 1}});
  const auto ex = p.explained_ratio();
  EXPECT_NEAR(ex[0], 0.95, 1e-12);
  const Vector spread{1, -1};
  EXPECT_NEAR(p.exposures(spread)[0], 0.0,
              1e-12);  // hedged spread has no level risk
  EXPECT_NEAR(p.variance_retained(spread, 1), 0.0, 1e-12);
  EXPECT_NEAR(p.variance_retained(spread, 2), 0.2, 1e-12);
}

// 4.5 Euler components reconcile; marginal = finite difference
TEST(CppVsBook, Sec4_5_EulerComponentsReconcileMarginalFiniteDifference) {
  const Matrix s = 1e-4 * Matrix{{4, 1.2, -0.4}, {1.2, 9, 0.5}, {-0.4, 0.5, 1}};
  const Vector w{1e6, -5e5, 2e6};
  const auto d = portfolio::normal_var_euler(w, s, 99_conf);
  EXPECT_REL(d.component[0] + d.component[1] + d.component[2], d.total, 1e-12);
  for (std::size_t i = 0; i < 3; ++i) {
    Vector dw(3, 0.0);
    dw[i] = 1.0;
    EXPECT_REL(portfolio::incremental_normal_var(w, dw, s, 99_conf),
               d.marginal[i], 1e-5);
  }
}

// 4.7 three joint scenarios
TEST(CppVsBook, Sec4_7_ThreeJointScenarios) {
  const Matrix l{{30, -10}, {10, 35}, {-5, 5}};
  const auto a = portfolio::es_attribution(l, Confidence{2.0 / 3.0});
  EXPECT_NEAR(a.portfolio.var, 20, 0);
  EXPECT_NEAR(a.portfolio.es, 45, 1e-9);
  EXPECT_NEAR(a.contributions[0] + a.contributions[1], a.portfolio.es, 1e-9);
  const Vector tot{20, 45, 0};
  EXPECT_NEAR(risk::empirical_tail(tot, Confidence{0.6667}).var, 45, 0);
}

// 4.9 t-copula tail dependence limits
TEST(CppVsBook, Sec4_9_TCopulaTailDependenceLimits) {
  EXPECT_TRUE(portfolio::t_tail_dependence(0.5, 1e6) < 1e-6);
  EXPECT_NEAR(portfolio::t_tail_dependence(1 - 1e-12, 4), 1.0, 1e-3);
}

// =============================================================== Module 5 ==

// 5.2 zero exceptions probability and Kupiec exercise
TEST(CppVsBook, Sec5_2_ZeroExceptionsProbabilityAndKupiecExercise) {
  EXPECT_NEAR(backtest::prob_no_exceptions(250, 99_conf), 0.081, 5e-4);
  const auto k = backtest::kupiec(1000, 20, 99_conf);
  const double direct = 2 * (20 * std::log(0.02) + 980 * std::log(0.98) -
                             20 * std::log(0.01) - 980 * std::log(0.99));
  EXPECT_REL(k.statistic, direct, 1e-12);
  EXPECT_TRUE(k.p_value < 0.01);
}

// 5.8 transition counts of the clustered sequence
TEST(CppVsBook, Sec5_8_TransitionCountsOfTheClusteredSequence) {
  const std::vector<int> hits{0, 0, 1, 1, 1, 0, 0, 0, 0, 0};
  const auto t = backtest::transitions(hits);
  EXPECT_TRUE(t.n00 == 5 && t.n01 == 1 && t.n10 == 1 && t.n11 == 2);
  const std::vector<int> dispersed{1, 0, 0, 1, 0, 0, 1, 0, 0, 0};
  EXPECT_TRUE(backtest::christoffersen_independence(hits).statistic >
              backtest::christoffersen_independence(dispersed).statistic);
}

// 5.8 ES calibration residual worked example
TEST(CppVsBook, Sec5_8_ESCalibrationResidualWorkedExample) {
  EXPECT_NEAR(backtest::es_residual(110'000, 60'000, 90'000, Confidence{0.975}),
              1'970'000, 1e-6);
  EXPECT_NEAR(backtest::es_residual(50'000, 60'000, 90'000, Confidence{0.975}),
              -30'000, 1e-6);
}

// 5.3 FZ0 is minimised by the true VaR/ES pair
TEST(CppVsBook, Sec5_3_FZ0IsMinimisedByTheTrueVaRESPair) {
  std::mt19937_64 rng(11);
  std::normal_distribution<double> nd(50, 1000);
  Vector x(100'000);
  for (double& v : x) v = nd(rng);
  const Confidence c{0.975};
  const auto t = risk::normal_tail(50, 1000, c);
  auto avg = [&](double q, double e) {
    double s = 0;
    for (double l : x) s += backtest::fz0(l, q, e, c);
    return s / static_cast<double>(x.size());
  };
  const double base = avg(t.var, t.es);
  EXPECT_TRUE(avg(t.var + 200, t.es) > base);
  EXPECT_TRUE(avg(t.var - 200, t.es) > base);
  EXPECT_TRUE(avg(t.var, t.es + 200) > base);
  EXPECT_TRUE(avg(t.var, t.es - 150) > base);
}

// 6.4 Basel traffic light
TEST(CppVsBook, Sec6_4_BaselTrafficLight) {
  EXPECT_TRUE(backtest::basel_zone(4) == backtest::TrafficLight::green);
  EXPECT_TRUE(backtest::basel_zone(5) == backtest::TrafficLight::amber);
  EXPECT_TRUE(backtest::basel_zone(9) == backtest::TrafficLight::amber);
  EXPECT_TRUE(backtest::basel_zone(10) == backtest::TrafficLight::red);
}

// =============================================================== Module 6 ==

// 6.2 limit utilisation from the case decision
TEST(CppVsBook, Sec6_2_LimitUtilisationFromTheCaseDecision) {
  EXPECT_TRUE(capital::check_limit(93, 100).status ==
              capital::LimitStatus::watch);
  EXPECT_TRUE(capital::check_limit(102'000, 100'000).status ==
              capital::LimitStatus::breach);
  EXPECT_TRUE(capital::check_limit(744'558, 500'000).status ==
              capital::LimitStatus::breach);
  EXPECT_NEAR(capital::check_limit(744'558, 500'000).utilisation, 1.49, 0.005);
  EXPECT_TRUE(capital::check_limit(496'476, 500'000).status ==
              capital::LimitStatus::watch);
  EXPECT_TRUE(capital::check_limit(79, 100).status == capital::LimitStatus::ok);
}

// 6.3/6.11 RAROC and information ratio
TEST(CppVsBook, Sec6_3_6_11_RAROCAndInformationRatio) {
  EXPECT_NEAR(capital::raroc(325'000, 0, 1.279e6), 0.254, 5e-4);
  EXPECT_NEAR(capital::raroc(8, 2, 45), 0.1333, 1e-4);
  EXPECT_NEAR(capital::raroc(5, 1, 35), 0.1143, 1e-4);
  EXPECT_NEAR(capital::raroc(13, 3, 80), 0.125, 1e-12);
  EXPECT_NEAR(capital::information_ratio(0.024, 0.04), 0.60, 1e-12);
}

// 6.4/6.9 FRTB bucket illustration
TEST(CppVsBook, Sec6_4_6_9_FRTBBucketIllustration) {
  const Vector ws{45'000, -20'000};
  for (auto [rho, want] :
       {std::pair{0.50, 39'051.0}, {0.25, 44'441.0}, {0.75, 32'787.0}})
    EXPECT_NEAR(capital::frtb_bucket_charge(ws, Matrix{{1, rho}, {rho, 1}}),
                want, 1);
}

// 6.10 liquidity-horizon ES miniature
TEST(CppVsBook, Sec6_10_LiquidityHorizonESMiniature) {
  EXPECT_NEAR(capital::liquidity_adjusted_es(Vector{1.0, 0.6}, Vector{10, 20}),
              1.166, 5e-4);
}

// 6.6/6.13 UCITS, leverage and liquidity ladder
TEST(CppVsBook, Sec6_6_6_13_UCITSLeverageAndLiquidityLadder) {
  EXPECT_NEAR(capital::ucits_absolute_var(14, 100), 0.14, 1e-12);
  EXPECT_NEAR(capital::ucits_relative_var(14, 6), 2.33, 0.005);
  EXPECT_NEAR(capital::leverage_ratio(180, 100), 1.80, 1e-12);
  EXPECT_NEAR(capital::leverage_ratio(145, 100), 1.45, 1e-12);
  // Sec. 5.9 table: opening 7.0; day 3 cannot cure the day-2 failure
  const std::array<capital::LadderDay, 3> days{
      {{6.0, 1.0}, {10.0, 6.5}, {1.0, 4.0}}};
  const auto r = capital::liquidity_ladder(7.0, days);
  EXPECT_NEAR(r.closing[0], 2.0, 1e-12);
  EXPECT_NEAR(r.closing[1], -1.5, 1e-12);
  EXPECT_NEAR(r.closing[2], 1.5, 1e-12);
  EXPECT_TRUE(r.first_shortfall_day == 1u);
}

// 6.3 drawdown and Sharpe
TEST(CppVsBook, Sec6_3_DrawdownAndSharpe) {
  EXPECT_NEAR(capital::max_drawdown(Vector{0.1, -0.5, 0.2}), 0.5, 1e-12);
}

// 4.8 sequential attribution: day-over-day bridge reconciles
TEST(CppVsBook, Sec4_8_SequentialAttributionDayOverDayBridgeReconciles) {
  // VaR(positions, calibration) toy: bilinear so the order matters.
  auto f = [](ConstSpan s) { return 100'000 * s[0] * s[1]; };
  const Vector from{1.0, 1.0}, to{1.25, 1.16};
  const std::vector<std::vector<std::size_t>> blocks{{0}, {1}};
  const Vector fwd = stress::sequential_attribution(f, from, to, blocks);
  EXPECT_NEAR(fwd[0], 25'000, 1e-9);  // position effect
  EXPECT_NEAR(fwd[0] + fwd[1], f(to) - f(from), 1e-9);
  const Vector sym = stress::symmetric_attribution(f, from, to, blocks);
  EXPECT_NEAR(sym[0] + sym[1], f(to) - f(from), 1e-9);
}

// 5.9 reverse stress finds the first crossing
TEST(CppVsBook, Sec5_9_ReverseStressFindsTheFirstCrossing) {
  auto loss = [](double s) {
    return 744'558 * s * s * 0.7 + 744'558 * 0.3 * s;
  };
  auto s = stress::reverse_stress_scale(loss, 600'000, 2.0);
  EXPECT_TRUE(s.has_value());
  EXPECT_NEAR(loss(*s), 600'000, 1e-4);
  EXPECT_TRUE(!stress::reverse_stress_scale(loss, 1e9, 2.0).has_value());
}

// 5.4/6.7 compound hypothetical stress on the teaching book
TEST(CppVsBook, Sec5_4_6_7_CompoundHypotheticalStressOnTheTeachingBook) {
  // +40/+80/+100 bp, EUR/USD -8%, +8 vol points (Sec. 5.4). Curve levels are
  // assumed (the FRED snapshot is not in the PDF): 2y 3.47%, 5y 3.73%,
  // 10y 4.17%.
  const cases::TeachingBook book;
  const cases::MarketState m{{0.0347, 0.0373, 0.0417}, 1.1736, 0.10};
  const cases::Shock s{{0.004, 0.008, 0.010}, std::log(0.92), 0.08};
  const auto l = book.losses(m, s);
  EXPECT_NEAR(l[3], 71'206, 1);      // option leg: book "about USD 71,206"
  EXPECT_NEAR(l[2], 187'776, 1e-6);  // EUR cash: 2m x 1.1736 x 8%
  EXPECT_NEAR(l[1], 308'387,
              0.002 * 308'387);  // ten-year bond: book "roughly USD 308,387"
  EXPECT_REL(book.total_loss(m, s), 744'558, 1e-3);
  EXPECT_TRUE(capital::check_limit(book.total_loss(m, s), 500'000).status ==
              capital::LimitStatus::breach);
}
