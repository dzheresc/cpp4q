# MC4FE: a C++23 code companion to *Monte Carlo Methods in Financial Engineering*

This repository is a header-only C++23 library, nine chapter examples and ten test suites that
implement the algorithms of

> Paul Glasserman, *Monte Carlo Methods in Financial Engineering*, Springer (Stochastic Modelling and
> Applied Probability, vol. 53), 2003.

**Source PDF used for this companion:**
<https://www.bauer.uh.edu/spirrong/Monte_Carlo_Methods_In_Financial_Enginee.pdf>

Book 3 in this repository ([`03_glasserman_monte_carlo/`](../03_glasserman_monte_carlo/)) covers the same book in C++20 and
Google style, with GoogleTest and benchmarks. MC4FE is a separate header-only C++23 take on it. It adds the
LIBOR market model, the Andersen-Broadie duality bound, PCA paths, Latin hypercube sampling, the
second-order weak scheme, 1024-dimensional Sobol' and Dockerfiles.

[docs/CONCEPTS.md](docs/CONCEPTS.md) digests the concepts and formulas of every chapter and maps each
one to the code.

## Quick start

Building natively needs Ubuntu 24.04, GCC 14, CMake 3.25 or later, and Ninja:

```bash
sudo apt-get install g++-14 cmake ninja-build
cd mc4fe   # standalone build of this folder
cmake --preset release && cmake --build --preset release && ctest --preset release
./build/release/examples/mc4fe_ch04_variance_reduction
```

It is also part of the cpp4q root build. When the compiler lacks C++23 `<print>` (GCC 13), the root build
skips this folder with a warning. To include it, configure the root build with `-DCMAKE_CXX_COMPILER=g++-14`.

The `debug` preset turns on AddressSanitizer and UBSan:
`cmake --preset debug && cmake --build --preset debug && ctest --preset debug`.

With Docker:

```bash
cd mc4fe
docker build -f docker/Dockerfile -t mc4fe .          # builds, runs all tests, makes a slim runtime image
docker run --rm mc4fe                                 # runs every chapter example
docker run --rm mc4fe mc4fe_ch08_american             # runs one example

docker build -f docker/Dockerfile.dev -t mc4fe-dev .  # GCC 14, gdb, valgrind, ccache
docker run --rm -it -v "$PWD":/work mc4fe-dev
```

`docker build --build-arg NATIVE=ON` adds `-march=native`. Leave it off for portable images.

## Using the library

The library is header-only. Add `#include <mc4fe/mc4fe.hpp>` and link the `mc4fe::mc4fe` CMake target,
or use `add_subdirectory`/`install`.

```cpp
#include <mc4fe/mc4fe.hpp>
using namespace mc4fe;

Mrg32k3a rng(42);
auto grid = TimeGrid::uniform(1.0, 64);
BrownianBridge bridge(grid);
// Randomized QMC price of a 64-fixing Asian call: Sobol' + Brownian bridge, 16 digital shifts.
auto est = qmc::rqmc_sobol(rng, 64, 4096, 16, [&](std::span<const double> u) {
    std::array<double, 64> z, w;
    qmc::to_normals(u, z);
    bridge.build(z, w);
    double avg = 0;
    for (std::size_t i = 0; i < 64; ++i) avg += 100 * std::exp((0.05 - 0.02) * grid[i] + 0.2 * w[i]);
    return std::exp(-0.05) * std::max(avg / 64 - 100, 0.0);
});
std::println("{}", est.str());
```

The design follows the book's structure:

- **Path builders** map a vector of N(0,1) inputs to a path. The same payoff code then runs under
  pseudo-random numbers, antithetics, stratification, LHS or QMC, and the bridge or PCA decides
  which inputs matter most (Sections 3.1 and 5.5.2).
- **Generators** satisfy `UniformSource` (`next_u01()` in (0,1)). MRG32k3a also models
  `std::uniform_random_bit_generator` and has O(log n) `discard` and `stream(k)` for parallel runs.
- **Every estimator returns an `Estimate`** with a standard error. RQMC, stratification and LHS use
  independent replications, so their error bars stay valid.

## What's implemented

| Ch. | Topic | Header | Main algorithms |
|---|---|---|---|
| 1 | Foundations | `stats.hpp`, `analytic.hpp`, `parallel.hpp` | Welford mean/variance (mergeable), CIs, Black-Scholes and other closed forms, multithreaded runner on MRG32k3a streams |
| 2 | Random numbers | `rng.hpp`, `normal.hpp`, `distributions.hpp`, `linalg.hpp` | LCG with Schrage; MRG32k3a with jump-ahead; Beasley-Springer-Moro Φ⁻¹ (+Newton); Box-Muller; Marsaglia polar; acceptance-rejection; gamma, χ², noncentral χ², Poisson, inverse Gaussian; Cholesky; Jacobi eigen/PCA |
| 3 | Sample paths | `paths.hpp`, `lmm.hpp` | Random walk, Brownian bridge (any grid), PCA; exact GBM and correlated GBM; Vasicek; CIR exact (noncentral χ²); Merton jumps; variance gamma; LIBOR market model (spot measure, log-Euler) |
| 4 | Variance reduction | `variance_reduction.hpp` | Control variates, antithetics, stratified sampling (coordinate and projection), Latin hypercube, moment matching, mean-shift importance sampling |
| 5 | Quasi-Monte Carlo | `qmc.hpp` | Radical inverse, Halton, Sobol' (Joe-Kuo, 1024 dims, Gray code), Korobov lattice, random digital shift / Cranley-Patterson, RQMC estimators |
| 6 | Discretization | `sde.hpp` | Euler, Milstein, simplified 2nd-order weak scheme, Richardson extrapolation, Brownian-bridge barrier correction, BGK constant |
| 7 | Greeks | `greeks.hpp` | Finite differences with CRN, pathwise delta and vega (European and Asian), likelihood-ratio delta, vega and gamma, mixed LR-pathwise gamma |
| 8 | American options | `american.hpp` | Longstaff-Schwartz, Andersen-Broadie duality upper bound, Broadie-Glasserman random tree, binomial reference |
| 9 | Risk management | `risk.hpp` | VaR, diagonalized delta-gamma, exponential-twist IS for P(L > x), one-factor Gaussian copula with factor-shift IS |

Not implemented yet:
- HJM forward-curve simulation (3.6)
- Faure sequences and scrambling (5.2.2, 5.4)
- the stochastic mesh, parametric-boundary and state-space-partitioning methods (8.2, 8.4, 8.5)
- heavy-tailed (multivariate t) IS (9.3)
- the conditional-twist step of the Glasserman-Li credit IS (9.4)

Gamma variates use Marsaglia-Tsang rather than the book's Cheng-Feast and Ahrens-Dieter methods.

## Tests

The tests are deterministic (fixed seeds) and check:

- results against closed forms, within 4 standard errors
- exact identities, such as MRG32k3a jump-ahead against brute force, Sobol' points against SciPy,
  BSM error ≤ 3e-9, and Cholesky/PCA reconstruction
- that variance reduction actually reduces variance
- that discretization bias is ordered as theory predicts
- that American option low and high estimators bracket the binomial price

Every suite passes under GCC 14 in Release, and in Debug with ASan and UBSan.

## Layout

```
include/mc4fe/      header-only library (mc4fe.hpp includes everything)
examples/           ch01 ... ch09: one program per chapter (target mc4fe_chNN_...)
tests/              ten CTest suites, with no external test framework
docs/CONCEPTS.md    chapter-by-chapter concepts and formulas
docker/             Dockerfile (build + test + runtime), Dockerfile.dev
tools/              generator for the Sobol' direction-number table
```

## Credits

The Sobol' direction numbers are from S. Joe and F. Y. Kuo, "Constructing Sobol sequences with better
two-dimensional projections", SIAM J. Sci. Comput. 30 (2008). They are taken from the copy distributed
with SciPy.
