"""Reference formulas, organised by handbook section."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats

# --------------------------------------------------------------- Module 1 ---


def simple_returns(p):
    p = np.asarray(p, float)
    return p[1:] / p[:-1] - 1.0


def log_returns(p):
    return np.diff(np.log(np.asarray(p, float)))


def jarque_bera(x):
    x = np.asarray(x, float)
    s = stats.skew(x)  # population moments, bias=True
    k = stats.kurtosis(x)  # excess
    jb = len(x) / 6.0 * (s * s + k * k / 4.0)
    return jb, stats.chi2.sf(jb, 2)


def autocov(x, k):
    x = np.asarray(x, float)
    d = x - x.mean()
    return np.dot(d[k:], d[: len(d) - k]) / len(x)


def ljung_box(x, lags, fitted=0):
    n = len(x)
    g0 = autocov(x, 0)
    q = n * (n + 2) * sum((autocov(x, k) / g0) ** 2 / (n - k) for k in range(1, lags + 1))
    return q, stats.chi2.sf(q, lags - fitted)


def long_run_variance(x, m):
    return autocov(x, 0) + 2 * sum((1 - k / (m + 1)) * autocov(x, k) for k in range(1, m + 1))


def circular_block_resample(x, block, starts):
    x = np.asarray(x, float)
    n = len(x)
    idx = np.concatenate([(s + np.arange(block)) % n for s in starts])[:n]
    return x[idx]


def ewma_path(eps, lam, h0):
    h = np.empty(len(eps))
    cur = h0
    for t, e in enumerate(eps):
        h[t] = cur
        cur = lam * cur + (1 - lam) * e * e
    return h


def rolling_variance(eps, w):
    eps = np.asarray(eps, float)
    out = np.full(len(eps), np.nan)
    for t in range(w, len(eps)):
        out[t] = np.var(eps[t - w : t], ddof=1)
    return out


def arch_path(eps, omega, a):
    eps = np.asarray(eps, float)
    p = len(a)
    out = np.full(len(eps), np.nan)
    for t in range(p, len(eps)):
        out[t] = omega + sum(a[j] * eps[t - 1 - j] ** 2 for j in range(p))
    return out


def garch_step(kind, params, h, e):
    if kind == "garch":
        w, a, b = params
        return w + a * e * e + b * h
    if kind == "gjr":
        w, a, g, b = params
        return w + (a + (g if e < 0 else 0.0)) * e * e + b * h
    if kind == "egarch":
        w, a, g, b = params
        z = e / math.sqrt(h)
        return math.exp(w + b * math.log(h) + a * (abs(z) - math.sqrt(2 / math.pi)) + g * z)
    raise ValueError(kind)


def variance_path(kind, params, eps, h0):
    h = np.empty(len(eps))
    cur = h0
    for t, e in enumerate(eps):
        h[t] = cur
        cur = garch_step(kind, params, cur, e)
    return h


def loglik(eps, h, nu=None):
    eps, h = np.asarray(eps), np.asarray(h)
    if nu is None:
        return float(np.sum(stats.norm.logpdf(eps, scale=np.sqrt(h))))
    scale = np.sqrt(h * (nu - 2) / nu)  # unit-variance t
    return float(np.sum(stats.t.logpdf(eps, nu, scale=scale)))


def _admissible(kind, p):
    if kind == "garch":
        w, a, b = p
        return w > 0 and a >= 0 and b >= 0 and a + b < 1
    if kind == "gjr":
        w, a, g, b = p
        return w > 0 and a >= 0 and a + g >= 0 and b >= 0 and a + b + g / 2 < 1
    return abs(p[3]) < 1


def fit_variance_model(kind, eps, student_t=False, scale=100.0):
    """QMLE in percent units with scipy's Nelder-Mead; returns decimal-unit
    parameters and the decimal-unit log-likelihood (same h0 rule as C++)."""
    e = np.asarray(eps, float) * scale
    h0 = float(np.mean(e * e))
    npar = 3 if kind == "garch" else 4
    if kind == "garch":
        x0 = [0.05 * h0, 0.05, 0.90]
    elif kind == "gjr":
        x0 = [0.05 * h0, 0.03, 0.04, 0.90]
    else:
        x0 = [0.05 * math.log(h0), 0.10, 0.0, 0.95]
    if student_t:
        x0.append(8.0)

    def nll(th):
        p = th[:npar]
        nu = th[npar] if student_t else None
        if not _admissible(kind, p) or (student_t and not (2.05 < nu < 500)):
            return 1e300
        h = variance_path(kind, p, e, h0)
        if not np.all(np.isfinite(h)) or np.any(h <= 0):
            return 1e300
        return -loglik(e, h, nu)

    best = None
    x = np.array(x0)
    for _ in range(4):
        r = optimize.minimize(nll, x, method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 40000, "maxfev": 80000})
        if best is None or r.fun < best.fun - 1e-12:
            best = r
            x = r.x
        else:
            break
    p = list(best.x[:npar])
    s2 = 1.0 / scale**2
    if kind == "egarch":
        p[0] = p[0] + (1 - p[3]) * math.log(s2)
    else:
        p[0] *= s2
    nu = best.x[npar] if student_t else None
    ll = loglik(eps, variance_path(kind, p, np.asarray(eps, float), h0 * s2), nu)
    return p, nu, ll


def qlike(h, v):
    return math.log(h) + v / h


# ----------------------------------------------------- ARIMA (Sec. 1.4) ---


def arima_innovations(w, const, ar, ma):
    w = np.asarray(w, float)
    p, q = len(ar), len(ma)
    eps = np.zeros(len(w))
    for t in range(p, len(w)):
        e = w[t] - const - sum(ar[i] * w[t - 1 - i] for i in range(p))
        e -= sum(ma[j] * eps[t - 1 - j] for j in range(q) if j < t)
        eps[t] = e
    return eps


def arima_css(w, const, ar, ma):
    return float(np.sum(arima_innovations(w, const, ar, ma)[len(ar) :] ** 2))


def fit_arima_css(y, p, d, q, with_constant=True):
    w = np.diff(np.asarray(y, float), n=d) if d else np.asarray(y, float)
    k = p + q + (1 if with_constant else 0)
    if k == 0:
        return 0.0, [], [], arima_css(w, 0.0, [], [])
    scale = np.var(w) * len(w)

    def unpack(th):
        off = 1 if with_constant else 0
        return (th[0] if with_constant else 0.0), list(th[off : off + p]), list(th[off + p :])

    def obj(th):
        c, ar, ma = unpack(th)
        if any(abs(v) >= 1 for v in ar + ma):
            return 1e10
        return arima_css(w, c, ar, ma) / scale

    x0 = np.zeros(k)
    if with_constant:
        x0[0] = w.mean()
    r = optimize.minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-16, "maxiter": 40000})
    r = optimize.minimize(obj, r.x, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-16, "maxiter": 40000})
    c, ar, ma = unpack(r.x)
    return c, ar, ma, arima_css(w, c, ar, ma)


def arima_one_step_levels(y, d, const, ar, ma, start):
    y = np.asarray(y, float)
    w = np.diff(y) if d else y
    eps = arima_innovations(w, const, ar, ma)
    out = []
    for t in range(start, len(y)):
        tw = t - d
        wh = const + sum(ar[i] * w[tw - 1 - i] for i in range(len(ar)) if tw >= i + 1)
        wh += sum(ma[j] * eps[tw - 1 - j] for j in range(len(ma)) if tw >= j + 1)
        out.append(y[t - 1] + wh if d else wh)
    return np.array(out)


# --------------------------------------------------------------- Module 2 ---


def empirical_tail(losses, c, probs=None):
    """Lower-inverse-CDF VaR and exact tail-mass ES (ties share the boundary)."""
    losses = np.asarray(losses, float)
    p = np.ones_like(losses) if probs is None else np.asarray(probs, float)
    p = p / p.sum()
    order = np.argsort(losses, kind="stable")
    ls, ps = losses[order], p[order]
    cum = np.cumsum(ps)
    k = int(np.argmax(cum >= c - 1e-12))
    var = ls[k]
    above = ls > var
    es = (np.sum(ps[above] * ls[above]) + max(0.0, (1 - c) - ps[above].sum()) * var) / (1 - c)
    return var, es


def es_by_integral(losses, c, probs=None, n=200001):
    """ES_c = 1/(1-c) * int_c^1 VaR_u du on a fine grid: the *definition*."""
    losses = np.asarray(losses, float)
    p = np.ones_like(losses) if probs is None else np.asarray(probs, float)
    p = p / p.sum()
    order = np.argsort(losses)
    ls, cum = losses[order], np.cumsum(p[order])
    u = c + (1 - c) * (np.arange(n) + 0.5) / n
    idx = np.minimum(np.searchsorted(cum, u - 1e-15, side="left"), len(ls) - 1)
    return float(np.mean(ls[idx]))


def interpolated_tail(losses, c):
    q = float(np.quantile(np.asarray(losses, float), c))  # numpy "linear"
    l = np.asarray(losses, float)
    return q, float(l[l >= q].mean())


def normal_tail(mu, sigma, c):
    z = stats.norm.ppf(c)
    return mu + sigma * z, mu + sigma * stats.norm.pdf(z) / (1 - c)


def student_t_tail(mu, s, nu, c):
    z = stats.t.ppf(c, nu)
    return mu + s * z, mu + s * (nu + z * z) * stats.t.pdf(z, nu) / ((nu - 1) * (1 - c))


def exponential_weights(n, lam):
    w = lam ** (n - 1 - np.arange(n))
    return w / w.sum()


def gpd_loglik(xi, beta, y):
    return float(np.sum(stats.genpareto.logpdf(y, xi, loc=0.0, scale=beta)))


def pot_tail(u, pu, xi, beta, c):
    alpha = 1 - c
    q = u + beta * math.log(pu / alpha) if abs(xi) < 1e-12 else u + beta / xi * ((pu / alpha) ** xi - 1)
    return q, q + (beta + xi * (q - u)) / (1 - xi)


def fit_gpd(y):
    xi, _, beta = stats.genpareto.fit(np.asarray(y, float), floc=0.0)
    return xi, beta


# --------------------------------------------------------------- Module 3 ---


def zero_curve_df(tenors, zeros, t):
    z = np.interp(t, tenors, zeros)  # linear, flat beyond the ends
    return np.exp(-z * np.asarray(t))


def loglinear_df(times, dfs, t):
    """Log-linear DF interpolation (flat instantaneous forward between knots),
    flat-forward extrapolation from the last segment."""
    times = np.concatenate([[0.0], times]) if times[0] != 0 else np.asarray(times, float)
    lnd = np.log(np.concatenate([[1.0], dfs]) if len(dfs) < len(times) else np.asarray(dfs, float))
    if t >= times[-1]:
        f = -(lnd[-1] - lnd[-2]) / (times[-1] - times[-2])
        return float(np.exp(lnd[-1] - f * (t - times[-1])))
    return float(np.exp(np.interp(t, times, lnd)))


def bootstrap_annual(quotes):
    d = []
    for n, c, p in quotes:
        d.append((p - c * sum(d)) / (100 + c))
    return d


def bond_cashflows(face, cpn, mat, freq):
    n = int(round(mat * freq))
    t = np.arange(1, n + 1) / freq
    cf = np.full(n, face * cpn / freq)
    cf[-1] += face
    return t, cf


def bond_price_yield(face, cpn, mat, freq, y):
    t, cf = bond_cashflows(face, cpn, mat, freq)
    return float(np.sum(cf * (1 + y / freq) ** (-freq * t)))


def bond_price_curve(face, cpn, mat, freq, tenors, zeros):
    t, cf = bond_cashflows(face, cpn, mat, freq)
    return float(np.sum(cf * zero_curve_df(tenors, zeros, t)))


def bond_ytm(face, cpn, mat, freq, price):
    return optimize.brentq(lambda y: bond_price_yield(face, cpn, mat, freq, y) - price, -0.5, 2.0, xtol=1e-15)


def bond_mod_duration_fd(face, cpn, mat, freq, y, h=1e-6):
    p = bond_price_yield(face, cpn, mat, freq, y)
    return -(bond_price_yield(face, cpn, mat, freq, y + h) - bond_price_yield(face, cpn, mat, freq, y - h)) / (2 * h * p)


def bond_convexity_fd(face, cpn, mat, freq, y, h=1e-4):
    p0 = bond_price_yield(face, cpn, mat, freq, y)
    pu, pd = bond_price_yield(face, cpn, mat, freq, y + h), bond_price_yield(face, cpn, mat, freq, y - h)
    return (pu - 2 * p0 + pd) / (h * h * p0)


def par_swap_rate(df_fn, mat, freq=1):
    t = np.arange(1, int(round(mat * freq)) + 1) / freq
    a = np.sum([df_fn(x) for x in t]) / freq
    return (1 - df_fn(mat)) / a


def vasicek_path(k, th, s, r0, dt, normals):
    b = math.exp(-k * dt)
    sd = s * math.sqrt((1 - b * b) / (2 * k))
    r = [r0]
    for z in normals:
        r.append(th + (r[-1] - th) * b + sd * z)
    return np.array(r)


def vasicek_zcb(k, th, s, r, tau):
    B = (1 - math.exp(-k * tau)) / k
    lnA = (th - s * s / (2 * k * k)) * (B - tau) - s * s * B * B / (4 * k)
    return math.exp(lnA - B * r)


def vasicek_calibrate(r, dt):
    r = np.asarray(r, float)
    x, y = r[:-1], r[1:]
    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    sd = math.sqrt(resid @ resid / (len(y) - 2))
    a, b = beta
    k = -math.log(b) / dt
    return k, a / (1 - b), sd * math.sqrt(2 * k / (1 - b * b))


def cir_moments(k, th, s, r, dt):
    e = math.exp(-k * dt)
    mean = th + (r - th) * e
    c = s * s * (1 - e) / (4 * k)
    df = 4 * k * th / (s * s)
    lam = r * e / c
    var = c * c * stats.ncx2.var(df, lam)  # from scipy's noncentral chi-square
    return mean, var


def gk_price(kind, S, K, tau, rd, rf, vol):
    d1 = (math.log(S / K) + (rd - rf + 0.5 * vol * vol) * tau) / (vol * math.sqrt(tau))
    d2 = d1 - vol * math.sqrt(tau)
    if kind == "call":
        return S * math.exp(-rf * tau) * stats.norm.cdf(d1) - K * math.exp(-rd * tau) * stats.norm.cdf(d2)
    return K * math.exp(-rd * tau) * stats.norm.cdf(-d2) - S * math.exp(-rf * tau) * stats.norm.cdf(-d1)


def gk_greeks_fd(kind, S, K, tau, rd, rf, vol):
    """Greeks by central finite differences of the price: independent of the
    analytic derivatives coded in C++."""
    f = lambda **kw: gk_price(kind, kw.get("S", S), K, kw.get("tau", tau), kw.get("rd", rd), kw.get("rf", rf), kw.get("vol", vol))
    hS, hv, hr, ht = 1e-4 * S, 1e-5, 1e-6, 1e-6
    p = f()
    return dict(
        price=p,
        delta=(f(S=S + hS) - f(S=S - hS)) / (2 * hS),
        gamma=(f(S=S + hS) - 2 * p + f(S=S - hS)) / (hS * hS),
        vega=(f(vol=vol + hv) - f(vol=vol - hv)) / (2 * hv),
        theta=-(f(tau=tau + ht) - f(tau=tau - ht)) / (2 * ht),
        rho=(f(rd=rd + hr) - f(rd=rd - hr)) / (2 * hr),
        rho_foreign=(f(rf=rf + hr) - f(rf=rf - hr)) / (2 * hr),
        vanna=((f(S=S + hS, vol=vol + hv) - f(S=S + hS, vol=vol - hv)) - (f(S=S - hS, vol=vol + hv) - f(S=S - hS, vol=vol - hv))) / (4 * hS * hv),
    )


# --------------------------------------------------------------- Module 4 ---


def shrink_to_diagonal(S, delta):
    return (1 - delta) * S + delta * np.diag(np.diag(S))


def ewma_cov(X, lam, init):
    S = np.array(init, float)
    for x in X:
        S = lam * S + (1 - lam) * np.outer(x, x)
    return S


def pca(S):
    vals, vecs = np.linalg.eigh(S)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    for k in range(vecs.shape[1]):  # sign convention: largest |loading| positive
        if vecs[np.argmax(np.abs(vecs[:, k])), k] < 0:
            vecs[:, k] *= -1
    return vals, vecs


def pseudo_obs(x):
    return stats.rankdata(x) / (len(x) + 1)


def gaussian_copula(normals, corr):
    L = np.linalg.cholesky(corr)
    return stats.norm.cdf(normals @ L.T)


def t_copula(normals, chi2, corr, nu):
    L = np.linalg.cholesky(corr)
    y = (normals @ L.T) * np.sqrt(nu / np.asarray(chi2))[:, None]
    return stats.t.cdf(y, nu)


def t_tail_dependence(rho, nu):
    return 2 * stats.t.cdf(-math.sqrt((nu + 1) * (1 - rho) / (1 + rho)), nu + 1)


def normal_var_euler(w, S, c):
    w = np.asarray(w, float)
    z = stats.norm.ppf(c)
    sigma = math.sqrt(w @ S @ w)
    marginal = z * (S @ w) / sigma
    return z * sigma, marginal, w * marginal


def es_attribution(L, c, probs=None):
    L = np.asarray(L, float)
    n = L.shape[0]
    p = np.full(n, 1.0 / n) if probs is None else np.asarray(probs, float) / np.sum(probs)
    tot = L.sum(axis=1)
    var, es = empirical_tail(tot, c, p)
    tw = np.where(tot > var, p, 0.0)
    at = tot == var
    tw[at] = max(0.0, (1 - c) - tw.sum()) * p[at] / p[at].sum()
    return var, es, (tw[:, None] * L).sum(axis=0) / (1 - c)


# --------------------------------------------------------------- Module 5 ---


def _bll(x, n, p):
    return (x * math.log(p) if x > 0 else 0.0) + ((n - x) * math.log1p(-p) if n - x > 0 else 0.0)


def kupiec(n, x, c):
    lr = 2 * (_bll(x, n, x / n) - _bll(x, n, 1 - c))
    return lr, stats.chi2.sf(lr, 1)


def transitions(hits):
    h = np.asarray(hits, int)
    a, b = h[:-1], h[1:]
    return (int(np.sum((a == 0) & (b == 0))), int(np.sum((a == 0) & (b == 1))), int(np.sum((a == 1) & (b == 0))), int(np.sum((a == 1) & (b == 1))))


def christoffersen(hits):
    n00, n01, n10, n11 = transitions(hits)
    n0, n1 = n00 + n01, n10 + n11
    p01 = n01 / n0 if n0 else 0.0
    p11 = n11 / n1 if n1 else 0.0
    p = (n01 + n11) / (n0 + n1)
    lr = 2 * (_bll(n01, n0, p01) + _bll(n11, n1, p11) - _bll(n01 + n11, n0 + n1, p))
    return lr, stats.chi2.sf(lr, 1)


def pinball(L, q, c):
    return (c - (1.0 if L < q else 0.0)) * (L - q)


def es_residual(L, q, e, c):
    return q - e + max(L - q, 0.0) / (1 - c)


def fz0(L, q, e, c):
    return ((L - q) / ((1 - c) * e) if L > q else 0.0) + q / e + math.log(e) - 1


# --------------------------------------------------------------- Module 6 ---


def frtb_bucket(ws, R):
    ws = np.asarray(ws, float)
    return math.sqrt(max(0.0, ws @ R @ ws))


def liquidity_adjusted_es(es, lh):
    s = es[0] ** 2 + sum(es[j] ** 2 * (lh[j] - lh[j - 1]) / lh[0] for j in range(1, len(es)))
    return math.sqrt(s)


def max_drawdown(r):
    w = np.cumprod(1 + np.asarray(r, float))
    peak = np.maximum.accumulate(np.concatenate([[1.0], w]))[1:]
    return float(np.max(1 - w / peak))


def sharpe(r, periods=252):
    r = np.asarray(r, float)
    return math.sqrt(periods) * r.mean() / r.std(ddof=1)


# ------------------------------------------------------- Teaching book ---


@dataclass
class Market:
    z2: float
    z5: float
    z10: float
    fx: float
    vol: float


def case_values(m: Market):
    ten, zs = [2.0, 5.0, 10.0], [m.z2, m.z5, m.z10]
    b5 = bond_price_curve(5e6, 0.04, 5.0, 2, ten, zs)
    b10 = bond_price_curve(4e6, 0.045, 10.0, 2, ten, zs)
    cash = 2e6 * m.fx
    put = -1e6 * gk_price("put", m.fx, 1.15, 0.5, m.z2, 0.02, m.vol)
    return np.array([b5, b10, cash, put])


def case_losses(m: Market, shock):
    dz2, dz5, dz10, dlfx, dvol = shock
    m2 = Market(m.z2 + dz2, m.z5 + dz5, m.z10 + dz10, m.fx * math.exp(dlfx), m.vol + dvol)
    return case_values(m) - case_values(m2)
