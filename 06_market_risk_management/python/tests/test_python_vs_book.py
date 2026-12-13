"""Python reference vs the book: (a) the worked numbers printed in the
handbook and (b) the defining closed forms / integrals behind each formula.

Run:  python -m pytest python/tests -q
"""
import math

import numpy as np
import pytest
from scipy import integrate, stats

import mrm_ref as R

approx = pytest.approx

# ======================================================= Module 1 ======


def test_1_2_fx_cash_example():
    v = 2e6 * 1.1736
    assert v == approx(2_347_200)
    assert v * 0.02 == approx(46_944)


def test_1_7_worked_map_interaction():
    usd = 10_000 * 50 * 1.10
    ret = (1 - 0.06) * (1 - 0.04) - 1
    assert ret == approx(-0.0976)
    assert -usd * ret == approx(53_680)
    assert usd * 0.10 - (-usd * ret) == approx(1_320)


def test_1_5_ewma_half_life():
    assert math.log(0.5) / math.log(0.94) == approx(11.2, abs=0.05)


def test_1_8_standard_error_and_normal_tail():
    assert 0.01 / math.sqrt(500) == approx(0.000447, abs=5e-7)
    assert stats.norm.sf(4) == approx(0.000032, abs=5e-7)


def test_1_8_sampling_contrast():
    assert (1.02 * 0.98) ** 2 - 1 == approx(-0.0008, abs=1e-6)


def test_1_9_ar1_forecast():
    mu, phi, x = 0.0001, 0.15, -0.012
    one = mu + phi * (x - mu)
    assert one == approx(-0.001715, abs=1e-7)
    assert mu + phi * (one - mu) == approx(-0.000172, abs=1e-6)


def test_1_10_ewma_update_and_var():
    h = 0.94 * 0.0001 + 0.06 * 0.03**2
    assert h == approx(0.000148)
    assert math.sqrt(h) == approx(0.01217, abs=1e-5)
    assert R.normal_tail(0, 1e6 * 0.01, 0.99)[0] == approx(23_263, abs=1)


def test_1_10_garch_variance_paths():
    w, a, b = 0.000002, 0.08, 0.90
    hbar = w / (1 - a - b)
    assert hbar == approx(0.0001)
    k3 = hbar + (a + b) ** 2 * (0.0004 - hbar)
    assert k3 == approx(0.00038812)
    avg = np.mean([hbar + (a + b) ** (k - 1) * (0.0004 - hbar) for k in (1, 2, 3)])
    assert avg == approx(0.00039404, abs=1e-8)


def test_garch_k_step_matches_recursion_of_expectations():
    """Closed form hbar + (a+b)^(k-1)(h1-hbar) == iterating E[h_{k+1}] = w + (a+b) E[h_k]."""
    w, a, b, h = 2e-6, 0.08, 0.9, 4e-4
    hbar = w / (1 - a - b)
    for k in range(1, 30):
        assert hbar + (a + b) ** (k - 1) * (0.0004 - hbar) == approx(h, rel=1e-12)
        h = w + (a + b) * h


def test_unit_variance_t():
    nu = 6
    z = stats.t.rvs(nu, size=400_000, random_state=1) * math.sqrt((nu - 2) / nu)
    assert np.var(z) == approx(1.0, abs=0.02)


def test_lrv_equals_sum_formula_for_iid_is_close_to_variance():
    x = np.random.default_rng(3).normal(size=20000)
    assert R.long_run_variance(x, 10) == approx(np.var(x), rel=0.05)


# ======================================================= Module 2 ======


@pytest.mark.parametrize(
    "c,var,es",
    [(0.75, 5, 40), (0.80, 40, 40), (0.70, 5, (40 + 0.2 * 5) / 1.2)],
)
def test_2_1_hand_calculation(c, var, es):
    v, e = R.empirical_tail([-10, 0, 5, 40], c)
    assert v == approx(var)
    assert e == approx(es)
    assert R.es_by_integral([-10, 0, 5, 40], c) == approx(es, rel=1e-4)


def test_2_1_var_not_subadditive():
    p = 0.0075
    single = R.empirical_tail([0, 100], 0.99, [1 - p, p])[0]
    assert single == 0
    port = R.empirical_tail([0, 100, 200], 0.99, [(1 - p) ** 2, 2 * p * (1 - p), p * p])[0]
    assert port == 100
    assert 1 - (1 - p) ** 2 == approx(0.01494, abs=1e-5)


def test_2_2_normal_var_es():
    v, e = R.normal_tail(0, 10_000, 0.99)
    assert v == approx(23_263, abs=1)
    assert e == approx(26_652, abs=1)


@pytest.mark.parametrize("c", [0.95, 0.975, 0.99, 0.999])
def test_normal_es_is_integral_of_quantiles(c):
    e = R.normal_tail(1.0, 2.0, c)[1]
    integral = integrate.quad(lambda u: 1.0 + 2.0 * stats.norm.ppf(u), c, 1, limit=200)[0] / (1 - c)
    assert e == approx(integral, rel=1e-7)


@pytest.mark.parametrize("nu", [3, 4.5, 8, 30])
def test_t_es_is_integral_of_quantiles(nu):
    c = 0.99
    e = R.student_t_tail(0.5, 1.5, nu, c)[1]
    integral = integrate.quad(lambda u: 0.5 + 1.5 * stats.t.ppf(u, nu), c, 1, limit=400)[0] / (1 - c)
    assert e == approx(integral, rel=1e-6)


def test_2_5_exercise_normal_es_with_mean():
    for c in (0.975, 0.99):
        v, e = R.normal_tail(500, 12_000, c)
        assert e == approx(500 + 12_000 * stats.norm.pdf(stats.norm.ppf(c)) / (1 - c))


def test_2_6_quantiles_move_abruptly():
    base = list(np.linspace(-50_000, 60_000, 247)) + [72_000, 90_000, 120_000]
    v, e = R.empirical_tail(base, 0.99)
    assert v == approx(72_000)
    assert e == approx(98_400)
    base[-1] = 160_000
    v2, e2 = R.empirical_tail(base, 0.99)
    assert v2 == approx(72_000)
    assert e2 == approx(114_400)


def test_2_6_jump_to_default():
    assert R.empirical_tail([0, 1e6], 0.98, [0.98, 0.02]) == approx((0, 1e6))
    assert R.empirical_tail([0, 1e6], 0.99, [0.98, 0.02]) == approx((1e6, 1e6))


def test_2_6_fx_translation():
    before = 1e6 * 1.10
    after = (1e6 - 25_000) * 1.06
    assert before - after == approx(66_500)
    assert 25_000 * 1.06 == approx(26_500)


def test_2_7_weighted_example():
    v, e = R.empirical_tail([0, 10, 15, 40], 0.65, [0.1, 0.2, 0.4, 0.3])
    assert v == 15
    assert e == approx(36.43, abs=0.005)
    assert R.es_by_integral([0, 10, 15, 40], 0.65, [0.1, 0.2, 0.4, 0.3]) == approx(e, rel=1e-4)


def test_2_7_effective_sample_size():
    w = R.exponential_weights(500, 0.99)
    ess = 1 / np.sum(w**2)
    # closed form for geometric weights
    lam, n = 0.99, 500
    closed = (1 - lam**n) ** 2 / (1 - lam) ** 2 / ((1 - lam ** (2 * n)) / (1 - lam**2))
    assert ess == approx(closed)


def test_2_8_tail_counts():
    assert 5000 * 0.01 == 50 and 100_000 * 0.01 == 1000


@pytest.mark.parametrize("c", [0.99, 0.999])
def test_2_9_evt_example_and_scipy(c):
    u, pu, xi, beta = 25_000, 0.05, 0.2, 6_000
    q, es = R.pot_tail(u, pu, xi, beta, c)
    # quantile closed form vs scipy's GPD inverse survival function
    assert q == approx(u + stats.genpareto.isf((1 - c) / pu, xi, scale=beta))
    # ES closed form vs integral of quantiles
    integral = integrate.quad(lambda a: u + stats.genpareto.isf((1 - a) / pu, xi, scale=beta), c, 1, limit=400)[0] / (1 - c)
    assert es == approx(integral, rel=1e-6)
    if c == 0.99:
        assert q == approx(36_392, abs=1)
        assert es == approx(46_740, abs=1)


def test_gpd_xi_zero_limit():
    q0 = R.pot_tail(10, 0.05, 0.0, 3, 0.99)[0]
    q1 = R.pot_tail(10, 0.05, 1e-9, 3, 0.99)[0]
    assert q0 == approx(q1, rel=1e-7)


# ======================================================= Module 3 ======


def test_3_1_3_7_bootstrap():
    d = R.bootstrap_annual([(1, 0, 96), (2, 5, 100), (3, 5.5, 100)])
    assert d == approx([0.96, 0.906667, 0.850553], abs=1e-6)
    assert -math.log(d[1]) / 2 == approx(0.049, abs=0.001)
    assert d[0] / d[1] - 1 == approx(0.0588, abs=1e-4)
    # reprice the calibration instruments
    assert 5 * d[0] + 105 * d[1] == approx(100)
    assert 5.5 * (d[0] + d[1]) + 105.5 * d[2] == approx(100)


def test_3_2_bond_worked_example():
    args = (5e6, 0.04, 5.0, 2)
    y = 0.0373
    p = R.bond_price_yield(*args, y)
    assert p == approx(5_061_063, abs=1)
    dm = R.bond_mod_duration_fd(*args, y)
    assert dm == approx(4.5003, abs=1e-4)
    assert R.bond_price_yield(*args, y + 1e-4) - p == approx(-2_277, abs=1)
    assert p - R.bond_price_yield(*args, y + 0.01) == approx(221_908, abs=1)
    cx = R.bond_convexity_fd(*args, y)
    assert p * dm * 0.01 == approx(227_762, abs=2)
    assert p * dm * 0.01 - 0.5 * p * cx * 1e-4 == approx(221_795, abs=3)
    assert R.bond_ytm(*args, p) == approx(y, abs=1e-12)


def test_3_3_vasicek_moments_vs_closed_form():
    k, th, s, r0, dt = 0.6, 0.04, 0.015, 0.02, 0.25
    z = np.random.default_rng(7).standard_normal(400_000)
    r1 = np.array([R.vasicek_path(k, th, s, r0, dt, [zz])[1] for zz in z[:2000]])  # cheap sanity
    assert r1.mean() == approx(th + (r0 - th) * math.exp(-k * dt), abs=3 * s * 0.5 / math.sqrt(2000))


def test_3_9_vasicek_ar1_calibration():
    b, dt = 0.95, 1 / 12
    k = -math.log(b) / dt
    assert k == approx(0.6155, abs=1e-4)
    assert 0.002 / (1 - b) == approx(0.04)
    assert 0.004 * math.sqrt(2 * k / (1 - b * b)) == approx(0.01421, abs=1e-5)


def test_3_9_vasicek_zcb_duration_is_B():
    k, th, s, tau = 0.4, 0.05, 0.01, 7.0
    h = 1e-6
    dlogp = (math.log(R.vasicek_zcb(k, th, s, 0.03 + h, tau)) - math.log(R.vasicek_zcb(k, th, s, 0.03 - h, tau))) / (2 * h)
    assert -dlogp == approx((1 - math.exp(-k * tau)) / k, rel=1e-7)


def test_3_4_put_call_parity_and_lognormal_integral():
    S, K, tau, rd, rf, vol = 1.1736, 1.15, 0.5, 0.0347, 0.02, 0.10
    c, p = R.gk_price("call", S, K, tau, rd, rf, vol), R.gk_price("put", S, K, tau, rd, rf, vol)
    assert c - p == approx(S * math.exp(-rf * tau) - K * math.exp(-rd * tau), abs=1e-14)
    F = S * math.exp((rd - rf) * tau)
    sd = vol * math.sqrt(tau)
    integrand = lambda z: max(K - F * math.exp(-0.5 * sd * sd + sd * z), 0) * stats.norm.pdf(z)
    assert p == approx(math.exp(-rd * tau) * integrate.quad(integrand, -12, 12, points=[math.log(K / F) / sd + sd / 2], limit=400)[0], rel=1e-8)


def test_3_5_delta_gamma_table():
    S0, K, tau, rd, rf, vol = 1.1736, 1.15, 0.5, 0.0347, 0.02, 0.10
    g = R.gk_greeks_fd("put", S0, K, tau, rd, rf, vol)
    assert g["delta"] == approx(-0.3315, abs=1e-4)
    p0 = g["price"]
    rows = {-0.10: (70_861, 38_906, 68_833), -0.05: (27_529, 19_453, 26_935), 0.05: (-13_003, -19_453, -11_971), 0.10: (-17_502, -38_906, -8_979)}
    for m, (full, d_only, dg) in rows.items():
        dS = S0 * m
        loss_full = 1e6 * (R.gk_price("put", S0 + dS, K, tau, rd, rf, vol) - p0)  # short => loss = +change in put value
        assert loss_full == approx(full, abs=2)
        assert 1e6 * g["delta"] * dS == approx(d_only, abs=2)
        assert 1e6 * (g["delta"] * dS + 0.5 * g["gamma"] * dS * dS) == approx(dg, abs=3)


def test_3_7_swap_par_rate_single_curve_identity():
    d = lambda t: math.exp(-0.035 * t)
    k = R.par_swap_rate(d, 5)
    fixed = k * sum(d(t) for t in range(1, 6))
    floating = sum(d(t) * (d(t - 1) / d(t) - 1) for t in range(1, 6))  # sum D_i delta F_i
    assert fixed == approx(floating)


def test_3_10_fx_forward_and_banking_book():
    assert 3e6 * 1.12 == approx(3.36e6)
    assert 3e6 * (1.16 - 1.12) == approx(120_000)
    assert 3e6 * (1.12 - 1.06) == approx(180_000)
    assert 100e6 * 4 * 0.01 - 90e6 * 1 * 0.01 == approx(3.1e6)
    assert (60e6 - 35e6) * 0.01 == approx(250_000)


# ======================================================= Module 4 ======


def test_4_8_two_factor_vol():
    for rho, vol, var in ((0.25, 55_678, 129_526), (0.80, 66_483, 154_663)):
        s = math.sqrt(40_000**2 + 30_000**2 + 2 * rho * 40_000 * 30_000)
        assert s == approx(vol, abs=1)
        assert stats.norm.ppf(0.99) * s == approx(var, abs=2)


def test_4_7_three_scenarios():
    L = np.array([[30, -10], [10, 35], [-5, 5]], float)
    v, e, contrib = R.es_attribution(L, 2 / 3)
    assert (v, e) == approx((20, 45))
    assert contrib.sum() == approx(e)
    assert R.empirical_tail(L.sum(axis=1), 0.6667)[0] == 45


def test_4_9_pca_two_factors():
    vals, vecs = R.pca(np.array([[1, 0.9], [0.9, 1]]))
    assert vals / vals.sum() == approx([0.95, 0.05])
    assert abs(vecs[:, 0] @ np.array([1, -1])) < 1e-12


def test_4_5_euler_sums_to_total():
    S = np.array([[4, 1.2, -0.4], [1.2, 9, 0.5], [-0.4, 0.5, 1]], float) * 1e-4
    w = np.array([1e6, -5e5, 2e6])
    tot, marg, comp = R.normal_var_euler(w, S, 0.99)
    assert comp.sum() == approx(tot)
    h = 1.0  # marginal == finite difference of VaR in each exposure
    for i in range(3):
        w2 = w.copy()
        w2[i] += h
        assert (R.normal_var_euler(w2, S, 0.99)[0] - tot) / h == approx(marg[i], rel=1e-5)


def test_4_9_t_tail_dependence_limits():
    assert R.t_tail_dependence(0.5, 1e6) < 1e-6  # Gaussian limit: no tail dependence
    assert R.t_tail_dependence(1 - 1e-12, 4) == approx(1.0, abs=1e-3)


# ======================================================= Module 5 ======


def test_5_2_prob_no_exceptions():
    assert 0.99**250 == approx(0.081, abs=0.0005)


def test_5_6_kupiec_exercise_vs_scipy_binomial_likelihood():
    lr, p = R.kupiec(1000, 20, 0.99)
    direct = 2 * (stats.binom.logpmf(20, 1000, 0.02) - stats.binom.logpmf(20, 1000, 0.01))
    assert lr == approx(direct)
    assert p == approx(stats.chi2.sf(direct, 1))


def test_5_8_transition_counts():
    hits = [0, 0, 1, 1, 1, 0, 0, 0, 0, 0]
    n00, n01, n10, n11 = R.transitions(hits)
    assert (n00, n01, n10, n11) == (5, 1, 1, 2)
    assert n11 / (n10 + n11) == approx(2 / 3)
    assert n01 / (n00 + n01) == approx(1 / 6)


def test_5_8_es_residual_worked():
    assert R.es_residual(110_000, 60_000, 90_000, 0.975) == approx(1_970_000)
    assert R.es_residual(50_000, 60_000, 90_000, 0.975) == approx(-30_000)


def test_5_3_es_identity_holds_for_correct_forecast():
    """E[(L-q)+] = (1-c)(e-q) at the true VaR/ES of a normal loss."""
    c = 0.975
    q, e = R.normal_tail(0, 1, c)
    lhs = integrate.quad(lambda x: (x - q) * stats.norm.pdf(x), q, np.inf)[0]
    assert lhs == approx((1 - c) * (e - q))


def test_fz0_is_minimised_by_true_var_es():
    c = 0.975
    x = stats.norm.rvs(size=200_000, random_state=11) * 1000 + 50
    q, e = R.normal_tail(50, 1000, c)
    base = np.mean([R.fz0(l, q, e, c) for l in x[:50_000]])
    for dq, de in ((200, 0), (-200, 0), (0, 200), (0, -150)):
        assert np.mean([R.fz0(l, q + dq, e + de, c) for l in x[:50_000]]) > base


# ======================================================= Module 6 ======


@pytest.mark.parametrize("rho,charge", [(0.50, 39_051), (0.25, 44_441), (0.75, 32_787)])
def test_6_9_frtb_bucket(rho, charge):
    assert R.frtb_bucket([45_000, -20_000], np.array([[1, rho], [rho, 1]])) == approx(charge, abs=1)


def test_6_10_liquidity_horizon():
    assert R.liquidity_adjusted_es([1.0, 0.6], [10, 20]) == approx(1.166, abs=5e-4)


def test_6_3_6_11_raroc_ir():
    assert 325_000 / 1.279e6 == approx(0.254, abs=5e-4)
    assert (8 - 2) / 45 == approx(0.1333, abs=1e-4)
    assert (5 - 1) / 35 == approx(0.1143, abs=1e-4)
    assert (13 - 3) / 80 == approx(0.125)
    assert 0.024 / 0.04 == approx(0.60)


def test_6_6_ucits_and_liquidity():
    assert 14 / 100 == approx(0.14)
    assert 14 / 6 == approx(2.33, abs=0.005)
    assert 7 + 10 * 0.85 + 2 == approx(17.5)
    assert 19 - 17.5 == approx(1.5)


def test_max_drawdown_simple():
    assert R.max_drawdown([0.1, -0.5, 0.2]) == approx(0.5)
