"""Generate C++-vs-Python cross-check fixtures.

Every fixture line is   <key> <rows> <cols> <values...>   (row-major, %.17g).
Inputs (random but seeded) and the Python reference outputs live side by side,
so the C++ test reads the inputs, recomputes, and compares to the outputs.

Usage:  python python/gen_fixtures.py tests/fixtures/reference.txt
"""
import math
import pathlib
import sys

import numpy as np
from scipy import special, stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mrm_ref as R  # noqa: E402

rng = np.random.default_rng(20251231)
out = []


def put(key, value):
    a = np.atleast_2d(np.asarray(value, dtype=float))
    if np.ndim(value) == 1:
        a = a.reshape(1, -1)
    out.append(f"{key} {a.shape[0]} {a.shape[1]} " + " ".join(f"{v:.17g}" for v in a.ravel()))


# ------------------------------------------------------------ dist ----
p = np.array([1e-10, 1e-4, 0.0125, 0.025, 0.3, 0.5, 0.7, 0.975, 0.99, 0.999, 1 - 1e-9])
put("dist.p", p)
put("dist.norm_ppf", stats.norm.ppf(p))
x = np.linspace(-6, 6, 25)
put("dist.x", x)
put("dist.norm_cdf", stats.norm.cdf(x))
nus = np.array([1.5, 3, 4.5, 8, 30])
put("dist.nu", nus)
put("dist.t_cdf", np.array([stats.t.cdf(x, n) for n in nus]))
put("dist.t_pdf", np.array([stats.t.pdf(x, n) for n in nus]))
pt = np.array([0.001, 0.05, 0.4, 0.9, 0.975, 0.99, 0.9999])
put("dist.pt", pt)
put("dist.t_ppf", np.array([stats.t.ppf(pt, n) for n in nus]))
xs = np.array([0.01, 0.5, 1, 3.84, 5.99, 10, 40])
put("dist.chi2_x", xs)
put("dist.chi2_sf", np.array([stats.chi2.sf(xs, k) for k in (1, 2, 5)]))
put("dist.ibeta", [special.betainc(2.5, 0.5, 0.3), special.betainc(10, 3, 0.9), special.betainc(0.5, 7, 0.01)])
put("dist.binom_cdf", [stats.binom.cdf(k, 250, 0.01) for k in (0, 2, 4, 9, 15)])

# ----------------------------------------------------------- stats ----
# GARCH(1,1)-t5 data so that the volatility fits are well identified.
z = stats.t.rvs(5, size=1500, random_state=rng) * math.sqrt(3 / 5)
r = np.empty(1500)
hh = 1e-4
for i in range(1500):
    r[i] = math.sqrt(hh) * z[i]
    hh = 2e-6 + 0.08 * r[i] ** 2 + 0.9 * hh
put("stats.r", r)
put("stats.moments", [r.mean(), r.var(ddof=1), stats.skew(r), stats.kurtosis(r)])
put("stats.jb", R.jarque_bera(r))
put("stats.lb", R.ljung_box(r, 10))
put("stats.lb_sq", R.ljung_box(r**2, 5))
put("stats.acf", [R.autocov(r, k) / R.autocov(r, 0) for k in (1, 2, 5)])
put("stats.lrv", [R.long_run_variance(r, 5), R.long_run_variance(r, 20)])
starts = rng.integers(0, len(r), size=150)
put("stats.starts", starts)
put("stats.block_resample", R.circular_block_resample(r, 10, starts))
prices = 1.1 * np.exp(np.cumsum(r))
put("stats.prices", prices)
put("stats.simple", R.simple_returns(prices))
put("stats.log", R.log_returns(prices))

# ------------------------------------------------------ volatility ----
eps = r
h0 = float(np.mean(eps**2))
put("vol.h0", [h0])
put("vol.ewma", R.ewma_path(eps, 0.94, h0))
put("vol.rolling", np.nan_to_num(R.rolling_variance(eps, 60), nan=-1.0))
put("vol.arch", np.nan_to_num(R.arch_path(eps, 1e-5, [0.2, 0.1, 0.05]), nan=-1.0))
params = {"garch": [1.5e-6, 0.07, 0.9], "gjr": [1.2e-6, 0.03, 0.06, 0.9], "egarch": [-0.35, 0.12, -0.05, 0.965]}
for kind, prm in params.items():
    h = R.variance_path(kind, prm, eps, h0)
    put(f"vol.{kind}.params", prm)
    put(f"vol.{kind}.path", h)
    put(f"vol.{kind}.ll_normal", [R.loglik(eps, h)])
    put(f"vol.{kind}.ll_t6", [R.loglik(eps, h, 6.0)])
# fitted optimum: compare log-likelihood (optimisers differ, optimum must not)
for kind, t in (("garch", False), ("garch", True), ("gjr", False), ("egarch", False)):
    prm, nu, ll = R.fit_variance_model(kind, eps, student_t=t)
    tag = f"vol.fit.{kind}{'_t' if t else ''}"
    put(tag + ".params", list(prm) + ([nu] if t else []))
    put(tag + ".ll", [ll])

# ----------------------------------------------------------- arima ----
y = np.log(prices)
w = np.diff(y)
put("arima.y", y)
put("arima.css_at", [R.arima_css(w, 1e-4, [0.1], [-0.2])])
for (pp, qq) in ((1, 0), (0, 1), (1, 1)):
    c, ar, ma, css = R.fit_arima_css(y, pp, 1, qq)
    put(f"arima.fit{pp}1{qq}.css", [css])
c, ar, ma, _ = 1e-4, [0.1], [-0.2], None
put("arima.fc", R.arima_one_step_levels(y, 1, 1e-4, [0.1], [-0.2], 1200))

# ------------------------------------------------------------ risk ----
losses = np.round(rng.normal(0, 1000, 997) + rng.standard_t(3, 997) * 300, 0)  # rounding => ties
put("risk.losses", losses)
probs = R.exponential_weights(len(losses), 0.995)
put("risk.probs", probs)
for c in (0.95, 0.975, 0.99):
    put(f"risk.emp.{c}", R.empirical_tail(losses, c))
    put(f"risk.wemp.{c}", R.empirical_tail(losses, c, probs))
    put(f"risk.interp.{c}", R.interpolated_tail(losses, c))
put("risk.normal", [*R.normal_tail(-120.0, 15_000.0, 0.99), *R.normal_tail(500, 12_000, 0.975)])
put("risk.t", [*R.student_t_tail(10.0, 900.0, 4.0, 0.99), *R.student_t_tail(0.0, 1.0, 2.5, 0.975)])
put("risk.ess", [1 / np.sum(probs**2)])
cov = np.array([[4.0, 1.0, 0.3], [1.0, 2.0, -0.4], [0.3, -0.4, 1.5]]) * 1e-5
wexp = np.array([2e6, -1e6, 5e5])
mu = np.array([1e-4, -5e-5, 0.0])
put("risk.cov", cov)
put("risk.w", wexp)
put("risk.mu", mu)
put("risk.delta_normal", R.normal_tail(-wexp @ mu, math.sqrt(wexp @ cov @ wexp), 0.99))
Z = rng.standard_normal((50, 3))
put("risk.Z", Z)
put("risk.correlated", Z @ np.linalg.cholesky(cov).T)

# ------------------------------------------------------------- evt ----
gl = stats.genpareto.rvs(0.25, scale=2.0, size=400, random_state=rng)
put("evt.excess", gl)
put("evt.ll_at", [R.gpd_loglik(0.3, 1.8, gl), R.gpd_loglik(-0.1, 2.5, gl), R.gpd_loglik(0.0, 2.0, gl)])
xi, beta = R.fit_gpd(gl)
put("evt.fit", [xi, beta, R.gpd_loglik(xi, beta, gl)])
put("evt.pot", [*R.pot_tail(25_000, 0.05, 0.2, 6_000, 0.99), *R.pot_tail(25_000, 0.05, 0.2, 6_000, 0.999), *R.pot_tail(1.0, 0.1, -0.2, 0.5, 0.995)])

# ----------------------------------------------------------- rates ----
ten, zs = [1.0, 2.0, 5.0, 10.0, 30.0], [0.031, 0.0347, 0.0373, 0.0417, 0.045]
put("rates.tenors", ten)
put("rates.zeros", zs)
tq = np.array([0.25, 1.0, 1.5, 3.3, 7.0, 10.0, 22.0, 40.0])
put("rates.tq", tq)
put("rates.zero_df", R.zero_curve_df(ten, zs, tq))
dft, dfv = [1.0, 2.0, 3.0], R.bootstrap_annual([(1, 0, 96), (2, 5, 100), (3, 5.5, 100)])
put("rates.boot", dfv)
put("rates.loglin_df", [R.loglinear_df(dft, dfv, t) for t in (0.5, 1.5, 2.25, 3.0, 4.0)])
bonds = [(5e6, 0.04, 5.0, 2), (4e6, 0.045, 10.0, 2), (100.0, 0.0, 3.0, 1), (1e6, 0.07, 30.0, 4)]
rows = []
for b in bonds:
    for y_ in (0.0373, 0.01, 0.08):
        pr = R.bond_price_yield(*b, y_)
        rows.append([pr, R.bond_mod_duration_fd(*b, y_), R.bond_convexity_fd(*b, y_), R.bond_price_yield(*b, y_ + 1e-4) - pr, R.bond_ytm(*b, pr), R.bond_price_curve(*b, ten, zs)])
put("rates.bonds", rows)
krd = []
base = R.bond_price_curve(4e6, 0.045, 10.0, 2, ten, zs)
for i in range(len(zs)):
    z2 = list(zs)
    z2[i] += 1e-4
    krd.append(R.bond_price_curve(4e6, 0.045, 10.0, 2, ten, z2) - base)
put("rates.krd10", krd)
dfn = lambda t: float(R.zero_curve_df(ten, zs, t))
put("rates.swap", [R.par_swap_rate(dfn, 5), R.par_swap_rate(dfn, 10, 2)])
vz = rng.standard_normal(24)
put("rates.vz", vz)
put("rates.vasicek_path", R.vasicek_path(0.6, 0.04, 0.012, 0.03, 1 / 12, vz))
put("rates.vasicek_zcb", [R.vasicek_zcb(0.6, 0.04, 0.012, 0.03, t) for t in (0.5, 2, 10, 30)])
long_path = R.vasicek_path(0.5, 0.035, 0.01, 0.02, 1 / 52, rng.standard_normal(3000))
put("rates.vasicek_long", long_path)
put("rates.vasicek_cal", R.vasicek_calibrate(long_path, 1 / 52))
put("rates.cir", [*R.cir_moments(0.8, 0.04, 0.1, 0.03, 0.5), *R.cir_moments(0.3, 0.05, 0.2, 0.01, 2.0)])

# --------------------------------------------------------- options ----
cases = []
for kind in ("call", "put"):
    for S, K, tau, rd, rf, vol in ((1.1736, 1.15, 0.5, 0.0347, 0.02, 0.10), (100, 120, 2.0, 0.05, 0.01, 0.35), (50, 45, 0.1, -0.005, 0.03, 0.6)):
        g = R.gk_greeks_fd(kind, S, K, tau, rd, rf, vol)
        cases.append([0 if kind == "call" else 1, S, K, tau, rd, rf, vol, g["price"], g["delta"], g["gamma"], g["vega"], g["theta"], g["rho"], g["rho_foreign"], g["vanna"]])
put("opt.cases", cases)

# ------------------------------------------------------- portfolio ----
X = rng.multivariate_normal([0, 0, 0, 0], np.array([[4, 2, 1, 0.5], [2, 3, 1.2, 0.4], [1, 1.2, 2, 0.6], [0.5, 0.4, 0.6, 1]]) * 1e-6, size=600)
put("pf.X", X)
S = np.cov(X, rowvar=False)
put("pf.S", S)
put("pf.shrink", R.shrink_to_diagonal(S, 0.3))
put("pf.ewma", R.ewma_cov(X, 0.97, S))
vals, vecs = R.pca(S)
put("pf.eigval", vals)
put("pf.eigvec", vecs)
corr = np.array([[1, 0.6, -0.2], [0.6, 1, 0.1], [-0.2, 0.1, 1]])
put("pf.corr", corr)
put("pf.gcop", R.gaussian_copula(Z, corr))
chi = stats.chi2.rvs(5, size=Z.shape[0], random_state=rng)
put("pf.chi", chi)
put("pf.tcop", R.t_copula(Z, chi, corr, 5.0))
put("pf.pobs", R.pseudo_obs(losses[:200]))
put("pf.taildep", [R.t_tail_dependence(0.5, 4), R.t_tail_dependence(0.9, 10), R.t_tail_dependence(-0.3, 3)])
tot, marg, comp = R.normal_var_euler(wexp, cov, 0.99)
put("pf.euler", [tot, *marg, *comp])
Lpos = np.round(rng.normal(0, 1, (500, 4)) @ np.diag([300, 500, 200, 100]), 0)
put("pf.L", Lpos)
v, e, contrib = R.es_attribution(Lpos, 0.99)
put("pf.esattr", [v, e, *contrib])
v, e, contrib = R.es_attribution(Lpos, 0.975, R.exponential_weights(500, 0.99))
put("pf.esattr_w", [v, e, *contrib])

# -------------------------------------------------------- backtest ----
hits = (rng.random(1000) < 0.018).astype(int)
hits[400:404] = 1
put("bt.hits", hits)
put("bt.kupiec", [*R.kupiec(1000, int(hits.sum()), 0.99), *R.kupiec(250, 0, 0.99), *R.kupiec(1000, 20, 0.99)])
put("bt.christ", R.christoffersen(hits))
put("bt.binom_tail", [1 - stats.binom.cdf(int(hits.sum()) - 1, 1000, 0.01)])
sc = []
for L_, q_, e_ in ((110_000, 60_000, 90_000), (50_000, 60_000, 90_000), (1.0, 2.0, 2.5), (3.2, 2.0, 2.5)):
    sc.append([R.pinball(L_, q_, 0.975), R.es_residual(L_, q_, e_, 0.975), R.fz0(L_, q_, e_, 0.975)])
put("bt.scores", sc)

# --------------------------------------------------------- capital ----
put("cap.frtb", [R.frtb_bucket([45_000, -20_000, 12_000], np.array([[1, 0.5, 0.3], [0.5, 1, 0.4], [0.3, 0.4, 1]]))])
put("cap.lhes", [R.liquidity_adjusted_es([1.0, 0.6, 0.3, 0.2, 0.1], [10, 20, 40, 60, 120])])
put("cap.perf", [R.sharpe(r), R.max_drawdown(r)])

# ------------------------------------------------------ case book ----
m = R.Market(0.0347, 0.0373, 0.0417, 1.1736, 0.10)
shocks = np.column_stack([rng.normal(0, 0.006, 40), rng.normal(0, 0.007, 40), rng.normal(0, 0.007, 40), rng.normal(0, 0.03, 40), rng.normal(0, 0.02, 40)])
shocks[0] = [0.004, 0.008, 0.010, math.log(0.92), 0.08]  # the book's compound hypothetical
put("case.shocks", shocks)
put("case.values", R.case_values(m))
put("case.losses", [R.case_losses(m, s) for s in shocks])

path = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "tests/fixtures/reference.txt")
path.parent.mkdir(parents=True, exist_ok=True)
path.write_text("# generated by python/gen_fixtures.py - do not edit\n" + "\n".join(out) + "\n")
print(f"wrote {len(out)} fixtures to {path}")
