# Concepts and formulas, chapter by chapter

A working digest of Paul Glasserman, *Monte Carlo Methods in Financial Engineering* (Springer, 2003).
Section and equation numbers refer to the book. Each block names the header in this repository that
implements it. Notation: $Z \sim N(0,1)$, $U \sim U(0,1)$, $\Phi$ / $\phi$ the normal cdf / pdf.

---

## 1. Foundations

**Monte Carlo estimator** (1.1). For $\alpha = E[Y]$, average $n$ i.i.d. copies:
$\hat\alpha_n = \frac1n \sum_{i=1}^n Y_i$. By the CLT, $\hat\alpha_n \approx N(\alpha, \sigma^2/n)$, so the
error is $O(n^{-1/2})$ *in any dimension*. The 95% confidence interval is $\hat\alpha_n \pm 1.96\, s_n/\sqrt n$
(Appendix A.2).

**Efficiency** (1.1.3). With work $b$ per replication and a budget $s$, the estimator error is
$\approx \sigma\sqrt{b/s}$. Compare estimators by $\sigma^2 b$, not $\sigma^2$ alone. Bias also counts:
mean squared error = bias² + variance.

**Risk-neutral pricing** (1.2). With no arbitrage, price = $E^Q[\text{discounted payoff}]$. Under GBM,
$S(T) = S(0)\exp((r - \tfrac12\sigma^2)T + \sigma\sqrt T Z)$, which gives Black-Scholes
$C = S\Phi(d_1) - Ke^{-rT}\Phi(d_2)$ with $d_{1,2} = [\log(S/K) + (r \pm \tfrac12\sigma^2)T]/(\sigma\sqrt T)$.

**Change of numeraire** (1.2.3). For any positive numeraire $N$, $V(0)/N(0) = E^N[V(T)/N(T)]$. The forward
measure (numeraire = a bond $B(t,T)$) and the spot LIBOR measure (Section 3.7) are the two used in this book.

Code: `stats.hpp` (`RunningStats` uses Welford's update and can `merge` across threads, `Estimate`),
`analytic.hpp` (`bs_call`, greeks), `parallel.hpp`.

---

## 2. Generating random numbers and random variables

**Linear congruential generators** (2.1.2). $x_{i+1} = a x_i \bmod m$, $u_i = x_i/m$. Lewis-Goodman-Miller:
$a = 16807$, $m = 2^{31}-1$. **Schrage's trick** (2.1.3): write $m = aq + r$ with $r < q$. Then
$a x \bmod m = a(x \bmod q) - r\lfloor x/q\rfloor$ (add $m$ if the result is negative), which avoids overflow.
**Lattice structure** (2.1.4): $d$-tuples of LCG outputs lie on a small number of hyperplanes.

**Combined MRG** (2.1.5). MRG32k3a is the recommended generator:
$x_{1,n} = (1403580\,x_{1,n-2} - 810728\,x_{1,n-3}) \bmod m_1$ and
$x_{2,n} = (527612\,x_{2,n-1} - 1370589\,x_{2,n-3}) \bmod m_2$, output $(x_1 - x_2) \bmod m_1$. Its period is
about $2^{191}$. Each component updates its state linearly, $s \mapsto A s \bmod m$, so $A^n$ (computed by
repeated squaring) **jumps ahead** $n$ steps. That gives independent substreams for parallel runs.

**Inverse transform** (2.2.1). $X = F^{-1}(U)$. For example, the exponential is $-\log U/\lambda$. Inversion is
monotone and uses exactly one uniform per variate, so it is **required** for stratification, LHS and QMC.

**Acceptance-rejection** (2.2.2). Given $f \le c\,g$: draw $X \sim g$ and accept with probability
$f(X)/(c\,g(X))$. The expected number of trials is $c$. Example: a normal from the double exponential, with
$c = \sqrt{2e/\pi}$.

**Normals** (2.3.2).
- Box-Muller: $R = -2\log U_1$, $V = 2\pi U_2$, giving $(\sqrt R\cos V, \sqrt R \sin V)$.
- Marsaglia polar: rejection inside the unit disc, which avoids trigonometric functions.
- **Beasley-Springer-Moro** $\Phi^{-1}$: a rational approximation for $|u-\tfrac12| < 0.42$ and
  $\sum_{n=0}^8 c_n[\log(-\log(1-u))]^n$ in the tails. The maximum error is $3\times10^{-9}$, and one Newton
  step brings it to about $10^{-15}$.
- The Hastings cdf approximation has error below $7.5\times 10^{-8}$.

**Multivariate normals** (2.3.3). $X = \mu + AZ$ with $AA^\top = \Sigma$.
- Cholesky (lower triangular) costs $d(d+1)/2$ multiplies per draw.
- PCA $A = [\sqrt{\lambda_1}v_1, \dots]$ concentrates variance in the first columns, which matters for QMC.

Code: `rng.hpp`, `normal.hpp`, `distributions.hpp`, `linalg.hpp`.

---

## 3. Generating sample paths

**Brownian motion** (3.1).
- Random walk: $W(t_{i+1}) = W(t_i) + \sqrt{t_{i+1}-t_i}\,Z_{i+1}$.
- **Brownian bridge**: given $W(u)=x$ and $W(v)=y$, $W(s) \sim N\big(\frac{(v-s)x + (s-u)y}{v-u},\ \frac{(s-u)(v-s)}{v-u}\big)$.
  Sample $W(T)$ first, then midpoints recursively. The first few normals then fix the coarse shape of the path.
- **PCA**: use the eigenvectors of $\mathrm{Cov}(W(t_i),W(t_j)) = \min(t_i,t_j)$. For 32 steps, the first
  factor explains about 81% of the variance.

**GBM** (3.2). Simulate exactly: $S(t_{i+1}) = S(t_i)\exp((\mu-\tfrac12\sigma^2)\Delta t + \sigma\sqrt{\Delta t} Z)$.
For several assets, use Cholesky of the correlation matrix.

**Gaussian short rates** (3.3). For Vasicek $dr = \alpha(b-r)dt + \sigma dW$, the transition is exactly Gaussian:
$r(t+h) = e^{-\alpha h}r + b(1-e^{-\alpha h}) + \sigma\sqrt{(1-e^{-2\alpha h})/(2\alpha)}\,Z$. The integral
$\int r$ is jointly normal with $r$. Bond: $B(0,T) = \exp(A - B r_0)$.

**Square-root (CIR) diffusion** (3.4). For $dr = \alpha(b-r)dt + \sigma\sqrt r\, dW$, the transition is a scaled
**noncentral chi-square**: $r(t+h) = c\,\chi'^2_d(\lambda)$ with $c = \sigma^2(1-e^{-\alpha h})/(4\alpha)$,
$d = 4b\alpha/\sigma^2$ and $\lambda = r(t)e^{-\alpha h}/c$. To sample it:
- if $d>1$: $(Z+\sqrt\lambda)^2 + \chi^2_{d-1}$;
- otherwise: $\chi^2_{d+2N}$ with $N\sim\text{Poisson}(\lambda/2)$.

Chi-square is $2\,\text{Gamma}(\nu/2)$. Euler applied to CIR is biased and can go negative.

**Jumps** (3.5).
- Merton: $\log S$ gets a drift with compensator $-\lambda m$, $m = E[Y]-1$, plus $N(h)\sim\text{Poisson}(\lambda h)$
  lognormal jumps. The price is a Poisson-weighted sum of Black-Scholes prices.
- Pure-jump Lévy processes: variance gamma is BM with drift run on a gamma clock. NIG uses inverse Gaussian
  subordination.

**HJM** (3.6). Under the risk-neutral measure, the forward-curve drift is fixed by the volatility:
$\mu(t,T) = \sigma(t,T)\cdot\int_t^T\sigma(t,u)\,du$. To discretize it, the drift must make discrete bond prices
martingales (Fig. 3.16).

**LIBOR market model** (3.7). Simple forwards $L_n$ on a tenor grid, with
$dL_n/L_n = \mu_n dt + \sigma_n^\top dW$. Under the **spot measure** (numeraire
$B^*(t) = B_{\eta(t)}(t)\prod_{j<\eta(t)}(1+\delta_j L_j(T_j))$):
$\mu_n = \sum_{j=\eta(t)}^{n} \frac{\delta_j L_j\, \sigma_j^\top\sigma_n}{1+\delta_j L_j}$. Simulate with
**log-Euler**: $L_n \leftarrow L_n\exp((\mu_n - \tfrac12\|\sigma_n\|^2)h + \sqrt h\,\sigma_n^\top Z)$, which keeps
rates positive. The price is $E[\text{payoff}/B^*]$. Caplets check against Black's formula.

Code: `paths.hpp`, `lmm.hpp`, `analytic.hpp`.

---

## 4. Variance reduction

| Method | Idea | Formula | Header |
|---|---|---|---|
| Control variates (4.1) | Subtract a correlated $X$ with known mean | $Y - b(X - E X)$, $b^* = \mathrm{Cov}(X,Y)/\mathrm{Var}(X)$; the variance ratio is $1-\rho^2$ | `vr::control_variate` |
| Antithetic (4.2) | Pair $Z$ with $-Z$ | $\tfrac12[f(Z)+f(-Z)]$; helps when $f$ is monotone | `vr::antithetic` |
| Stratified (4.3) | Force equal shares into strata | $V = (k-1+U)/K$; proportional allocation never increases variance | `vr::stratified_*` |
| Stratify a projection (4.3.2) | Stratify $v^\top Z$ | $Z \mid v^\top Z=x \sim N(vx, I - vv^\top)$ | `vr::stratified_projection` |
| Latin hypercube (4.4) | Stratify every 1-D margin at once | $V^{(j)}_i = (\pi_j(i)-1+U)/n$ | `vr::latin_hypercube` |
| Moment matching (4.5) | Rescale the sample to the exact moments | $\tilde Z = (Z-\bar Z)/s_Z$ (slight bias) | `vr::moment_match` |
| Importance sampling (4.6) | Sample from $g$, weight by $f/g$ | Mean shift: $Z\sim N(\mu,I)$, weight $e^{-\mu^\top Z + \|\mu\|^2/2}$ | `vr::importance_mean_shift` |

The classic pairing: an **arithmetic Asian option with a geometric Asian control**. $\log G$ is normal, so the
control has a closed-form price, and $\rho^2 > 0.99$. In `ch04` this cuts the variance about 1000-fold. For
path-dependent options, IS shifts the drift along the **most likely path** to the payoff region (4.6.2).

---

## 5. Quasi-Monte Carlo

**Discrepancy and the Koksma-Hlawka bound** (5.1.3):
$|\frac1n\sum f(x_i) - \int f| \le V_{HK}(f)\,D^*(x_1..x_n)$. Low-discrepancy sets reach
$D^* = O((\log n)^d/n)$.

**Constructions** (5.2).
- **Van der Corput**: the radical inverse $\psi_b(k)$ mirrors the base-$b$ digits of $k$.
- **Halton**: coordinate $j$ uses the $j$-th prime. It degrades in high dimensions.
- Faure and Sobol' are $(t,m,d)$-nets.
- **Sobol'**: direction numbers $v_k = m_k/2^k$ follow the recurrence from a primitive polynomial. With
  **Gray-code** ordering (Antonov-Saleev), $x_{n+1} = x_n \oplus v_{c(n)}$, where $c(n)$ is the index of the
  rightmost zero bit of $n$.

**Lattice rules** (5.3): $x_i = \{i g/n\}$ with a Korobov vector $g = (1, a, a^2, \dots) \bmod n$.

**Randomized QMC** (5.4): a random shift $\{x + \Delta\}$ (Cranley-Patterson), a digital shift $x \oplus \Delta$, or
scrambling. Each randomization gives an unbiased estimate, so $m$ independent randomizations give a valid
error bar.

**In finance** (5.5). Effective dimension decides how much QMC helps. Generate the most important variables
from the first coordinates: **Brownian bridge or PCA plus Sobol'**. In `ch05` (64-dim Asian), Sobol'+PCA has
about 50× smaller std error than MC at 16k points.

Code: `qmc.hpp`, `sobol_direction_numbers.hpp` (Joe-Kuo, 1024 dims).

---

## 6. Discretization methods

For $dX = a(X)dt + b(X)dW$:
- **Strong order** is the rate of $E|X_h - X|$.
- **Weak order** is the rate of $|E f(X_h) - E f(X)|$. Pricing needs weak order.

| Scheme | Step | Strong | Weak |
|---|---|---|---|
| Euler (6.1.1) | $X + ah + b\Delta W$ | 1/2 | 1 |
| Milstein (6.10) | $+\ \tfrac12 bb'(\Delta W^2 - h)$ | 1 | 1 |
| Simplified 2nd-order (6.36) | $+\ \tfrac12(a'b+ab'+\tfrac12b''b^2)\Delta W h + \tfrac12(aa'+\tfrac12a''b^2)h^2$ | 1 | 2 |
| Richardson (6.43) | $2E f(X_{h/2}) - E f(X_h)$ | n/a | 2 |

**Mean square error tradeoff** (6.3.3). With bias $\propto h^\beta$ and a fixed budget, the optimal error decays
like $s^{-\beta/(2\beta+1)}$. That is $s^{-1/3}$ for Euler and $s^{-2/5}$ for second order.

**Barriers and extremes** (6.4). Between grid points, use the Brownian bridge. The probability of *not*
crossing a lower barrier $c$ is $1 - \exp(-2(x-c)(y-c)/(\sigma^2 h))$. Multiplying these factors removes the
$O(\sqrt h)$ monitoring bias. The BGK shift $e^{\pm0.5826\sigma\sqrt h}$ maps discrete to continuous barriers.

**Change of variables** (6.5). Discretize $\log S$ rather than $S$, or bond prices rather than rates, to keep
positivity and reduce error.

Code: `sde.hpp`.

---

## 7. Estimating sensitivities

- **Finite differences** (7.1).
  - Forward differences have bias $O(h)$; central differences have bias $O(h^2)$.
  - With **common random numbers**, $\mathrm{Var} = O(h^{-1})$ for Lipschitz payoffs, instead of
    $O(h^{-2})$ with independent draws.
  - The optimal $h$ balances bias against variance.
- **Pathwise** (7.2). Differentiate inside the expectation. For a call, $\Delta = E[e^{-rT}1\{S_T>K\}S_T/S_0]$
  and $\mathcal V = E[e^{-rT}1\{S_T>K\}S_T(\log(S_T/S_0) - (r+\tfrac12\sigma^2)T)/\sigma]$.
  - It is unbiased if the payoff is Lipschitz.
  - It fails for digitals and for gamma of a call.
  - For general SDEs, propagate the tangent process $d\Delta = a'\Delta dt + b'\Delta dW$ (7.25).
- **Likelihood ratio** (7.3). Differentiate the density: $\frac{d}{d\theta}E_\theta[f] = E[f\,\frac{d}{d\theta}\log g_\theta]$.
  - GBM delta score: $Z/(S_0\sigma\sqrt T)$ (7.34).
  - Path-dependent: only the first increment depends on $S_0$, so the score is
    $Z_1/(S_0\sigma\sqrt{t_1})$ (7.35)-(7.36).
  - It handles any payoff, but the variance is higher and grows with the number of steps.
- **Mixed** (7.3.4): LR applied to the pathwise delta gives a low-variance gamma.

Code: `greeks.hpp`.

---

## 8. Pricing American options

Optimal stopping over exercise dates $t_1..t_m$ (8.1):
$V_i(x) = \max(h_i(x), C_i(x))$ with $C_i(x) = E[D_{i,i+1}V_{i+1}(X_{i+1}) \mid X_i=x]$.
- Any exercise policy gives a **low** estimate.
- Jensen-type inequalities give **high** estimates.
- Report both as a confidence interval.

- **Parametric approximations** (8.2): optimize the exercise boundary over a parametric family.
- **Random tree** (8.3) with branching $b$. High estimator: $\max(h, \frac1b\sum_j D\hat V_j)$. Low estimator:
  decide with $b-1$ branches and value with the left-out one. Both are consistent as $b\to\infty$. The cost is
  exponential in $m$.
- **State-space partitioning** (8.4) and **stochastic mesh** (8.5): weights $w_{jk}$ give
  $\hat C_i(X_{ij}) = \frac1b \sum_k w_{jk}\hat V_{i+1}(X_{i+1,k})$. Likelihood-ratio weights use transition
  densities.
- **Regression / Longstaff-Schwartz** (8.6): $C_i(x) \approx \beta_i^\top\psi(x)$ with
  $\beta_i = B_\psi^{-1}B_{\psi V}$ (8.48). Regress realized discounted cash flows on in-the-money paths, and
  apply the policy on **fresh** paths for an unbiased low estimate.
- **Duality** (8.7) (Haugh-Kogan, Rogers): $V_0 = \inf_M E[\max_k (h_k - M_k)]$ over martingales $M$.
  - Andersen-Broadie build $M$ from the policy's value process, using inner simulations at each date.
  - This gives an upper bound, and the duality gap measures policy quality.

Code: `american.hpp` implements LSM, duality, the random tree, and a binomial reference. Stochastic mesh,
parametric boundary and state-space partitioning are not implemented yet.

---

## 9. Applications in risk management

- **VaR** (9.1): the $p$-quantile of the loss $L$ over the horizon. Estimate it from order statistics. Tail
  probabilities $P(L>x)$ are rare events, so they need variance reduction.
- **Delta-gamma** (9.2). $L \approx a - \delta^\top\Delta S - \tfrac12\Delta S^\top\Gamma\Delta S$. Choose $C$ with
  $CC^\top = \Sigma$ and $-\tfrac12C^\top\Gamma C = \Lambda$ diagonal. Then $Q = a + \sum_j b_jZ_j + \lambda_jZ_j^2$,
  and the CGF is $\psi(\theta) = a\theta + \sum_j \tfrac12\big(\frac{\theta^2b_j^2}{1-2\theta\lambda_j} - \log(1-2\theta\lambda_j)\big)$.
  - Use $Q$ as a control variate (9.2.1), or for **importance sampling** by exponential twisting.
  - Under $P_\theta$, $Z_j\sim N\big(\frac{\theta b_j}{1-2\theta\lambda_j}, \frac1{1-2\theta\lambda_j}\big)$, with weight
    $e^{-\theta Q+\psi(\theta)}$. Pick $\theta_x$ so that $\psi'(\theta_x)=x$.
  - Stratifying $Q$ gives more variance reduction (9.2.3).
- **Heavy tails** (9.3): multivariate $t$ via $X = Z/\sqrt{Y/\nu}$, with IS on both $Z$ and $Y$.
- **Credit** (9.4).
  - Default times come from intensities: $\tau = \inf\{t: \int_0^t\lambda \ge E\}$ with $E\sim\text{Exp}(1)$.
  - Dependence comes from a Gaussian copula. In the one-factor model, $Y_k = \rho_kZ + \sqrt{1-\rho_k^2}\epsilon_k$
    and the obligor defaults when $Y_k < \Phi^{-1}(p_k)$.
  - Two-step IS (Glasserman-Li): shift the factor mean, then twist the conditional default probabilities.

Code: `risk.hpp`. It has delta-gamma IS, a Gaussian copula, and factor-shift IS. Heavy-tailed IS and the
conditional twisting step are not implemented yet.

---

## Appendices
- **A**: convergence modes, CLT, confidence intervals, and the delta method for ratio estimators.
- **B**: Itô's formula, SDE existence, martingales, and Girsanov (the change of measure behind IS and the
  numeraire).
- **C**: term-structure terminology: forwards, swaps, caps and swaptions.
