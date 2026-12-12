import numpy as np
import pytest
from scipy import integrate, stats

import xgamma as xg

VALUES = dict(theta=1.3, theta2=0.8, alpha=1.7, shape=2.2, mix=0.9, r=1.5, power=1.8, expo=2.3, a=1.6, b=1.4,
              tilt=0.6, lam=0.7, lower=0.3, upper=4.0, c=2.1, n=3, p=0.4, rate=0.9, k=1.7, s=1.2, mu=0.4,
              sigma=1.1, pzero=0.25)
CONT = [n for n, d in xg.REGISTRY.items() if not d.is_discrete]
DISC = [n for n, d in xg.REGISTRY.items() if d.is_discrete]


def args_of(name):
    return [VALUES[p.name] for p in xg.REGISTRY[name].params_info]


@pytest.mark.parametrize("name", CONT)
def test_continuous(name):
    d, a = xg.REGISTRY[name], args_of(name)
    law = d.law(*a)
    q = np.array([0.001, 0.1, 0.5, 0.9, 0.999])
    x = d.ppf(q, *a)
    assert np.all(np.diff(x) > 0)
    np.testing.assert_allclose(d.cdf(x, *a), q, rtol=1e-7)
    np.testing.assert_allclose(d.cdf(x, *a) + d.sf(x, *a), 1, rtol=1e-9)
    np.testing.assert_allclose(d.isf(1 - q, *a), x, rtol=1e-6)
    # density integrates to the cdf increments (piecewise between quantiles)
    for i in range(len(q) - 1):
        area = integrate.quad(lambda t: float(law.pdf(t)), x[i], x[i + 1], limit=200)[0]
        assert abs(area - (q[i + 1] - q[i])) < 1e-6
    # and the whole mass is one
    lo, hi = law.support
    mid = float(x[2])
    edges = [lo] + [float(v) for v in x] + [hi]
    mass = sum(integrate.quad(lambda t: float(law.pdf(t)), u, v, limit=400)[0] for u, v in zip(edges[:-1], edges[1:]))
    assert abs(mass - 1) < 1e-5, (mass, mid)
    sample = d.rvs(*a, size=1500, random_state=123)
    assert stats.kstest(sample, law.cdf).pvalue > 1e-3


@pytest.mark.parametrize("name", DISC)
def test_discrete(name):
    d, a = xg.REGISTRY[name], args_of(name)
    k = np.arange(0, 400)
    pmf = d.pmf(k, *a)
    assert np.all(pmf >= -1e-15)
    assert abs(pmf.sum() + d.sf(399, *a) - 1) < 1e-9
    np.testing.assert_allclose(d.cdf(k[:40], *a), np.cumsum(pmf)[:40], rtol=1e-9)
    sample = d.rvs(*a, size=3000, random_state=5)
    for j in range(4):
        assert abs(np.mean(sample == j) - pmf[j]) < 0.04


def test_identities():
    x = np.linspace(0.05, 0.95, 19)
    t = 0.681
    np.testing.assert_allclose(xg.oxg_exponential.cdf(x, t, 1.0), xg.xgamma.cdf(np.expm1(x), t))
    u = stats.uniform()
    np.testing.assert_allclose(xg.odds_xg_g(u, t).cdf(x), xg.xgamma_unit.cdf(x, t))
    y = np.linspace(0.1, 8, 30)
    np.testing.assert_allclose(xg.xg_exponential.cdf(y, 1.3, 0.9), xg.xgamma2.cdf(y, 1.3 * 0.9, 0.9))
    np.testing.assert_allclose(xg.xg_weibull.cdf(y, 1.3, 1.7, 1.2), xg.xgamma2.cdf((y / 1.2) ** 1.7, 1.3, 1.0))
    np.testing.assert_allclose(xg.xgamma2.cdf(y, 1.3, 1.0), xg.xgamma.cdf(y, 1.3))


def test_poisson_matches_numeric_mixing():
    for k in (0, 2, 7):
        val = integrate.quad(lambda l: stats.poisson.pmf(k, l) * xg.xgamma2.pdf(l, 1.3, 1.7), 0, np.inf)[0]
        assert abs(val - xg.xgamma_poisson.pmf(k, 1.3, 1.7)) < 1e-9


def test_published_fit_shasta():
    data = np.array([0.338936, 0.431915, 0.759932, 0.724626, 0.757583, 0.811556, 0.785339, 0.783660, 0.815627,
                     0.847413, 0.768007, 0.843485, 0.787408, 0.849868, 0.695970, 0.842316, 0.828689, 0.580194,
                     0.430681, 0.742563])
    r = xg.xgamma_unit.fit_data(data)
    assert abs(r.params["theta"] - 0.681) < 5e-4
    assert abs(r.loglik - 14.024) < 1e-3
    assert abs(r.stderr["theta"] - 0.0985) < 5e-4
    g = r.gof()
    assert abs(g["KS"] - 0.2466) < 5e-4 and abs(g["CvM"] - 0.3052) < 5e-4 and abs(g["AD"] - 1.6225) < 2e-3


@pytest.mark.parametrize("method", ["mle", "mom", "lse", "wlse", "cvm", "ad", "mps"])
def test_every_method_recovers(method):
    sample = xg.xgamma.rvs(1.5, size=800, random_state=1)
    r = xg.fit(xg.xgamma, sample, method=method)
    assert abs(r.params["theta"] - 1.5) < 0.15


def test_censored_and_interval():
    rng = np.random.default_rng(2)
    x = xg.xgamma.rvs(1.0, size=800, random_state=rng)
    c = rng.exponential(5, 800)
    r = xg.fit(xg.xgamma, np.minimum(x, c), right=c < x)
    assert abs(r.params["theta"] - 1.0) < 0.12
    lo = np.floor(x)
    r = xg.fit(xg.xgamma, interval=(lo, lo + 1))
    assert abs(r.params["theta"] - 1.0) < 0.12
    r = xg.fit(xg.xgamma, np.maximum(x, 0.5), left=x < 0.5)
    assert abs(r.params["theta"] - 1.0) < 0.12


def test_bivariate():
    x, y = xg.bivariate_rvs(4000, 1.0, 2.0, 0.8, random_state=3)
    assert abs(np.mean((x <= 2) & (y <= 1)) - xg.bivariate_cdf(2, 1, 1.0, 2.0, 0.8)) < 0.03


def test_vectorised_parameters_and_frozen():
    th = np.array([0.5, 1.0, 2.0])
    np.testing.assert_allclose(xg.xgamma.cdf(1.0, th), [xg.xgamma.cdf(1.0, t) for t in th])
    f = xg.xgamma(1.5)
    assert abs(f.mean() - (1.5 + 3) / (1.5 * 2.5)) < 1e-6
    assert np.isnan(xg.xgamma.pdf(1.0, -1))


@pytest.mark.parametrize("name", ["xgamma", "xgamma2", "xgamma_ext", "xgamma_power", "xgamma_log", "xg_weibull"])
def test_moments_against_quadrature(name):
    d, a = xg.REGISTRY[name], args_of(name)
    law = d.law(*a)
    for r in (1, 2, 3):
        lo, hi = law.support
        val = integrate.quad(lambda t: float(t ** r * law.pdf(t)), lo, hi, limit=300)[0]
        assert abs(d.moment(r, *a) / val - 1) < 1e-6


def test_infinite_moments_of_inverse():
    assert np.isinf(xg.xgamma_inverse.moment(1, 1.3))
    assert np.isfinite(xg.xgamma_geninverse.moment(1, 1.3, 2.0))


@pytest.mark.parametrize("name", CONT)
def test_logpdf_and_fit_runs(name):
    d, a = xg.REGISTRY[name], args_of(name)
    x = d.rvs(*a, size=60, random_state=7)
    lp = d.logpdf(x, *a)
    assert np.all(np.isfinite(lp))
    if name in ("xgamma_truncated", "xg_weibull_truncated"):
        return
    r = d.fit_data(x, start={p.name: v for p, v in zip(d.params_info, a)}, se=False)
    assert r.loglik >= lp.sum() - 1e-6


def test_lindley_quasi_validity_region():
    assert np.isnan(xg.xgamma_lindleyquasi.pdf(1.0, 0.5, 0.01))   # density would be negative
    assert xg.xgamma_lindleyquasi.pdf(0.0, 0.5, 2.0) >= 0
    k = 4
    val = integrate.quad(lambda l: stats.poisson.pmf(k, l) * xg.xgamma_lindleyquasi.pdf(l, 1.3, 0.7), 0, np.inf)[0]
    assert abs(val - xg.xgamma_poisson_lindleyquasi.pmf(k, 1.3, 0.7)) < 1e-9
