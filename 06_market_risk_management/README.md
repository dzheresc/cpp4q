# Book 6: Market Risk Management: Measurement, portfolio decisions and risk controls with Python (handbook, December 2026)

This folder holds original C++23 code for each of the handbook's six modules. It does not reproduce the
book's text, and it is not a translation of its Python. The PDF contains only two short usage
snippets of the book's `market_risk` package, not the package source, so the formulas themselves
are the specification. Next to the C++ is an independent Python reference
(`python/mrm_ref`, numpy/scipy). Three suites check the book, the Python and the C++ against each other:

```
             book worked numbers + defining identities
               ▲                                  ▲
  mrm_python_vs_book (pytest, 61)      CppVsBook (GoogleTest, 44)
               │                                  │
        Python reference  ◄── CppVsPython ──►  C++ library
                    (GoogleTest, 13 cases, ~15k values on shared fixtures)
```

The library is header-only: one folder per book module, plus `core/` and an umbrella `mrm.h`.

| Module | Folder | What it shows |
| --- | --- | --- |
| (shared) | `core/` | `Confidence` value type, `Result<T>` = `std::expected`, the concepts used across the book. Hand-written special functions: incomplete beta/gamma, t and χ² quantiles, and Φ⁻¹ to about 1e-15. A dense `Matrix` with C++23 `operator[](i, j)`, Cholesky, Jacobi eigen, Nelder–Mead and root finding |
| 1. Financial statistics and volatility | `m1_statistics_volatility/` | returns and data transforms, moments, Jarque–Bera, Ljung–Box, Bartlett long-run variance, block bootstrap. ARIMA by CSS with walk-forward holdout. Rolling, EWMA, ARCH, GARCH, GJR and EGARCH, each fitted by one concept-constrained `vol::Fit<M>` (normal or t QMLE, percent scaling) |
| 2. VaR, ES and EVT | `m2_var_es_evt/` | lower-inverse-CDF VaR, with ES as exact tail mass (ties, weights); the interpolated convention; normal, t and delta-normal; FHS and correlated MC; POT/GPD fit, VaR/ES and threshold diagnostics |
| 3. Fixed income and derivatives | `m3_fixed_income_derivatives/` | zero and discount curves, bootstrap, bond price/yield/duration/convexity/DV01, key-rate ladders, swaps, FX forwards. Vasicek (exact paths, ZCB, AR(1) calibration) and CIR (exact noncentral-χ² sampler). Garman–Kohlhagen with Greeks, implied vol, delta–gamma and gamma–vega hedges |
| 4. Portfolio risk and attribution | `m4_portfolio_risk/` | sample, shrunk and EWMA covariance, PSD repair, PCA, Gaussian and t copulas, tail dependence, Euler and incremental VaR, scenario ES attribution. The book's recurring teaching book as a full-repricing scenario engine (`case_book.h`). Demo: committee-pack run |
| 5. Backtesting, stress and validation | `m5_backtesting_stress/` | exceptions, Kupiec, Christoffersen, conditional coverage, pinball, ES calibration residual, FZ0, Basel zones; reverse stress, Mahalanobis size, waterfall attribution. Demo: walk-forward FX VaR model comparison |
| 6. Risk controlling and reporting | `m6_risk_control/` | limit utilisation, RAROC, Sharpe, drawdown, TE/IR, FRTB bucket, liquidity-horizon ES, UCITS/AIFMD ratios, liquidity ladder |

## Formula map

| Book section | Formula / method | Header, entry point |
|---|---|---|
| 1.2 | simple/log returns, FX cash loss −N S₀(eʳ−1), compounding | `m1_statistics_volatility/stats.h` `SimpleReturns`, `LogReturns`, `FxCashLoss`, `Compound` |
| 1.3 | skew, excess kurtosis, Jarque–Bera, Ljung–Box, unit-variance t | `m1_statistics_volatility/stats.h` `JarqueBera`, `LjungBox`; `core/dist.h` `TUnitVarianceScale` |
| 1.4, 1.9 | ARIMA(p,d,q) by CSS, AR(1) k-step mean, walk-forward holdout, RMSE/MAE | `m1_statistics_volatility/mean_models.h` `FitArimaCss`, `OneStepLevelForecasts`, `Ar1` |
| 1.5 | rolling, EWMA + half-life, ARCH(p), GARCH(1,1), GJR, EGARCH, QLIKE | `m1_statistics_volatility/volatility.h` |
| 1.8 | Bartlett long-run variance, HAC s.e., circular block bootstrap | `m1_statistics_volatility/stats.h` `LongRunVariance`, `BlockBootstrapMeanCi` |
| 1.10 | h̄ = ω/(1−a−b), k-step and horizon variance, percent-unit fitting | `vol::Garch11::ExpectedVariance`, `HorizonVariance`, `vol::Fit` |
| 2.1, 2.6, 2.7 | VaR = inf{l : F(l) ≥ c}; ES as exact tail mass with ties; weighted HS; ESS | `m2_var_es_evt/risk_measures.h` `EmpiricalTail`, `ExponentialWeights`, `EffectiveSampleSize` |
| 2.1 | interpolated-quantile convention (the book's "introductory helpers") | `risk::InterpolatedTail` |
| 2.2 | normal and Student-t VaR/ES, delta-normal μ_L = −wᵀμ, σ_L = √(wᵀΣw) | `risk::NormalTail`, `StudentTTail`, `DeltaNormal` |
| 2.3, 2.8 | FHS, correlated MC, antithetic draws, tail counts M(1−c) | `risk::Standardize`, `FhsLosses`, `Correlate`, `StandardNormals` |
| 2.4, 2.9 | GPD, POT VaR/ES, ξ→0 limit, β_v = β_u + ξ(v−u), mean excess, MLE | `m2_var_es_evt/evt.h` |
| 2.7 | √time scaling, overlapping and non-overlapping aggregation | `risk::SqrtTimeScale`, `Aggregate*` |
| 3.1, 3.7 | discount/zero/forward rates, sequential bootstrap, log-linear DF | `m3_fixed_income_derivatives/rates.h` `ZeroCurve`, `DiscountCurve`, `BootstrapAnnual` |
| 3.2 | price/yield, Macaulay and modified duration, convexity, DV01, Taylor P&L, key-rate DV01 | `rates::FixedBond`, `KeyRateDv01` |
| 3.3, 3.9 | Vasicek exact path, ZCB A·e^(−Br), AR(1) calibration; CIR exact (noncentral χ²) sampler, Feller | `rates::Vasicek`, `rates::Cir` |
| 3.4, 3.7 | CIP forward and value, swap annuity, par rate, receive-fixed value | `rates::FxForward*`, `ParSwapRate`, `ReceiveFixedSwapValue` |
| 3.4, 3.5, 3.8 | Black–Scholes/Garman–Kohlhagen with Greeks (incl. vanna), implied vol, delta/delta–gamma, gamma–vega hedge | `m3_fixed_income_derivatives/options.h` |
| 3.10 | EVE and NII duration/gap approximations | `rates::EveChange`, `NiiChange` |
| 4.2, 4.8 | sample, shrunk and EWMA covariance; PSD repair; two-asset vol | `m4_portfolio_risk/portfolio.h` |
| 4.3, 4.9 | PCA, explained ratio, PC exposures Qᵀw, retained variance | `portfolio::ComputePca` |
| 4.4, 4.9 | pseudo-observations, Gaussian/t copula, t tail dependence | `portfolio::GaussianCopula`, `TCopula`, `TTailDependence` |
| 4.5, 4.10 | Euler marginal/component normal VaR, incremental VaR, scenario ES attribution | `portfolio::NormalVarEuler`, `IncrementalNormalVar`, `AttributeEs` |
| 4.5, 4.8 | sequential and order-averaged attribution bridge | `stress::SequentialAttribution`, `SymmetricAttribution` |
| 4.1, 4.7 | the recurring teaching book as a full-repricing scenario engine | `m4_portfolio_risk/case_book.h` |
| 5.2 | exceptions, Kupiec, Christoffersen, conditional coverage, exact binomial | `m5_backtesting_stress/backtest.h` |
| 5.3, 5.8 | ES calibration residual, pinball loss, FZ0 joint VaR–ES score | `backtest::EsResidual`, `Pinball`, `Fz0` |
| 5.4, 5.9 | reverse stress (grid then root), Mahalanobis size, liquidity ladder | `stress::ReverseStressScale`, `Mahalanobis`, `capital::LiquidityLadder` |
| 6.2 | limit utilisation: watch from 80%, breach above 100% | `capital::CheckLimit` |
| 6.3, 6.11 | RAROC, economic capital, Sharpe, max drawdown, TE, IR | `m6_risk_control/capital.h` |
| 6.4, 6.9 | Basel traffic light; FRTB bucket K = √(WSᵀ R WS) | `backtest::BaselZone`, `capital::FrtbBucketCharge` |
| 6.10 | liquidity-horizon ES | `capital::LiquidityAdjustedEs` |
| 6.6, 6.13 | UCITS absolute/relative VaR, leverage ratios | `capital::Ucits*`, `LeverageRatio` |

## Build

From the repository root:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build -R "CppVs|mrm"
build/06_market_risk_management/mrm_m4_portfolio_risk_demo
build/06_market_risk_management/mrm_m5_backtesting_stress_demo
build/06_market_risk_management/bench/mrm_bench          # Google Benchmark
cmake --build build --target mrm_fixtures                # regenerate the C++-vs-Python fixtures
```

* **C++23 for this book only.** It uses `std::expected`, multidimensional `operator[]`, `views::zip`
  and `ranges::fold_left`. The standard is raised on the `mrm` target, so the other books stay on C++20.
* **Toolchains:** GCC 13 builds clean under the repository's warning set, and its tests pass under
  ASan and UBSan. Clang 18 builds clean with **libc++**. Clang 18 with libstdc++ 13 cannot see
  `std::expected`, so use libc++ or Clang 19+. `std::print`, `std::mdspan`, `views::adjacent` and
  deducing `this` are avoided so that GCC 13 and libc++ 18 work.
* **Python suite:** needs `numpy scipy pytest`. CMake skips it, with a message, when they are missing.
* **Naming:** Google C++ style, like books 1–5: functions and types `CamelCase`, constants and
  enumerators `kName`, variables `snake_case`, private members with a trailing `_`. Plain accessors
  keep variable-style names (`rows()`, `level()`, `tail()`), as the style guide allows.

## How the cross-validation works

1. **Python vs book** (`python/tests/test_python_vs_book.py`):
   * Every worked number in the book is checked, among them the bond (5,061,063 / 4.5003 / −2,277),
     EVT (36,392 / 46,740), the full delta–gamma option table, Vasicek κ = 0.6155, FRTB 39,051 and
     LH-ES 1.166.
   * Each closed form is also checked against its definition:
     * ES equals ∫VaR_u du for the normal, t, GPD and discrete cases.
     * Black–Scholes is checked against parity and a lognormal payoff integral.
     * Kupiec is checked against scipy binomial likelihoods.
     * FZ0 is minimized at the true VaR/ES.
     * The Vasicek ZCB duration equals B.
2. **C++ vs book** (`tests/cpp_vs_book_test.cc`): the same worked numbers and identities, plus a few more:
   * a Monte Carlo convergence check to the analytic delta-normal
   * a CIR sampler moment check
   * a key-rate ladder that sums to the parallel DV01
   * the Sec. 5.4 compound stress on the teaching book
3. **C++ vs Python** (`tests/cpp_vs_python_test.cc`):
   * `python/gen_fixtures.py` writes seeded inputs and Python outputs to `tests/fixtures/reference.txt`.
     C++ recomputes everything from those inputs.
   * Exact formulas agree to 1e-10…1e-15 relative.
   * Python computes Greeks by finite differences, so the C++ analytic Greeks are checked independently.
   * GARCH/GJR/EGARCH and GPD fits use different optimizers (scipy Nelder–Mead and `genpareto.fit` vs
     the C++ simplex). They are compared on the **maximized log-likelihood** (within 1e-3), with
     parameters checked more loosely.

## Teaching-book reproduction

The book's market snapshot (FRED, 31 Dec 2025) is not in the PDF. `m4_portfolio_risk/case_book.h` therefore takes
levels as input, and the demos assume 2y/5y/10y = 3.47% / 3.73% / 4.17%, EUR/USD 1.1736 and vol 10%.
The 3.47% USD rate reproduces the book's option table exactly. With those levels:

| Quantity | Book | mrm |
|---|---|---|
| short put loss in compound stress | 71,206 | 71,206 |
| ten-year bond in compound stress | ~308,387 | 308,661 |
| compound stress total | 744,558 | 744,832 |
| reverse-stress scale to USD 600k | ~0.83 | 0.827 |
| compound stress after reduction | 496,476 | 496,613 |

VaR/ES in `mrm_m4_portfolio_risk_demo` come from an assumed t-copula factor model, not the book's historical
scenarios. They illustrate the workflow and do not reproduce the 102,409 / 121,082 figures. To get
those, feed the real historical shock matrix into `TeachingBook::LossTable`.

## Benchmarks

`mrm_bench` on the 4-core cloud container used for development (Release, GCC 13):

| Benchmark | Time |
| --- | --- |
| `NormPpf` | 24 ns |
| `TPpf(0.99, 4.5)` | 10 µs (Newton on the incomplete beta; fine for per-run use, not per scenario) |
| empirical VaR/ES, 10k scenarios | 0.62 ms |
| GARCH(1,1) variance path, 2k obs | 4.5 µs |
| GARCH(1,1) QMLE fit, 500 obs | 2.0 ms |
| teaching book full repricing + ES attribution, 10k scenarios | 9.0 ms (1.1M scenarios/s) |
