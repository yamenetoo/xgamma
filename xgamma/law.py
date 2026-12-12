"""A 'Law' is a continuous distribution with fixed parameters.

Every transform and generator is a function Law -> Law, so each construction
is written once and can be applied to any baseline.
"""
import numpy as np
from scipy import special


class Law:
    moment = None  # set when E[X**r] has a closed form

    def __init__(self, pdf, cdf, sf=None, ppf=None, isf=None, support=(0.0, np.inf), logpdf=None):
        self.support = support
        self._pdf, self._cdf = pdf, cdf
        self._sf, self._ppf, self._isf, self._logpdf = sf, ppf, isf, logpdf

    # ---- evaluation -------------------------------------------------
    def _inside(self, x, fn, below, above):
        x = np.asarray(x, float)
        a, b = self.support
        out = np.where(x <= a, below, above).astype(float)
        m = (x > a) & (x < b)
        if np.any(m):
            out = np.array(out)
            with np.errstate(all="ignore"):
                out[m] = fn(x[m])
        return np.where(np.isnan(x), np.nan, out)

    def pdf(self, x):
        return self._inside(x, self._pdf, 0.0, 0.0)

    def logpdf(self, x):
        if self._logpdf is None:
            with np.errstate(divide="ignore"):
                return np.log(self.pdf(x))
        return self._inside(x, self._logpdf, -np.inf, -np.inf)

    def cdf(self, x):
        return self._inside(x, self._cdf, 0.0, 1.0)

    def sf(self, x):
        if self._sf is None:
            return 1.0 - self.cdf(x)
        return self._inside(x, self._sf, 1.0, 0.0)

    # ---- quantiles --------------------------------------------------
    def ppf(self, q):
        q = np.asarray(q, float)
        with np.errstate(all="ignore"):
            if self._ppf is not None:
                return self._ppf(q)
            return self._solve(q, upper=False)

    def isf(self, p):
        p = np.asarray(p, float)
        with np.errstate(all="ignore"):
            if self._isf is not None:
                return self._isf(p)
            if self._ppf is not None:
                return self._ppf(1.0 - p)
            return self._solve(p, upper=True)

    def _solve(self, q, upper):
        """Vectorised bisection on the cdf (or on the sf for the upper tail)."""
        q = np.atleast_1d(q)
        a, b = self.support
        lo = np.full(q.shape, a if np.isfinite(a) else -1.0)
        hi = np.full(q.shape, b if np.isfinite(b) else 1.0)
        target_cdf = (1 - q) if upper else q

        def too_low(x):  # True where x is left of the quantile
            return (self.sf(x) > q) if upper else (self.cdf(x) < q)

        if not np.isfinite(b):
            for _ in range(1100):
                m = too_low(hi)
                if not m.any():
                    break
                hi = np.where(m, np.abs(hi) * 2 + 1, hi)
        if not np.isfinite(a):
            for _ in range(1100):
                m = ~too_low(lo)
                if not m.any():
                    break
                lo = np.where(m, -(np.abs(lo) * 2 + 1), lo)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            # geometric mid-point resolves very small positive quantiles
            g = (lo >= 0) & (hi > 4 * np.maximum(lo, 1e-300))
            mid = np.where(g, np.sqrt(np.maximum(lo, 1e-300) * hi), mid)
            m = too_low(mid)
            lo, hi = np.where(m, mid, lo), np.where(m, hi, mid)
            if np.all(hi - lo <= 4e-16 * np.abs(hi) + 1e-300):
                break
        out = 0.5 * (lo + hi)
        out = np.where(target_cdf <= 0, a, out)
        return np.where(target_cdf >= 1, b, out)


def gamma_mixture(theta, shapes, weights):
    """Finite mixture of Gamma(shape_i, rate=theta)."""
    k = np.asarray(shapes, float)[:, None]
    w = np.asarray(weights, float)[:, None]

    def comp_logpdf(x):
        return k * np.log(theta) + (k - 1) * np.log(x) - theta * x - special.gammaln(k)

    def logpdf(x):
        with np.errstate(divide="ignore"):
            return special.logsumexp(comp_logpdf(x.ravel()), b=w, axis=0).reshape(x.shape)

    def cdf(x):
        return (w * special.gammainc(k, theta * x.ravel())).sum(0).reshape(x.shape)

    def sf(x):
        return (w * special.gammaincc(k, theta * x.ravel())).sum(0).reshape(x.shape)

    law = Law(lambda x: np.exp(logpdf(x)), cdf, sf, logpdf=logpdf)
    law.theta, law.shapes, law.weights = theta, k.ravel(), w.ravel()

    def moment(r):  # E[X**r], r real; infinite when r <= -smallest shape
        ks, ws = k.ravel(), w.ravel()
        if np.any(ks[ws > 0] + r <= 0):
            return np.inf
        return float(sum(wi * np.exp(special.gammaln(ki + r) - special.gammaln(ki)) for ki, wi in zip(ks, ws) if wi > 0)
                     / theta ** r)
    law.moment = moment
    return law


# ---------------------------------------------------------------- transforms
def power(base, c):
    """Y = X**(1/c)."""
    out = Law(lambda y: c * y ** (c - 1) * base.pdf(y ** c),
               lambda y: base.cdf(y ** c), lambda y: base.sf(y ** c),
               ppf=lambda q: base.ppf(q) ** (1 / c), isf=lambda p: base.isf(p) ** (1 / c))
    if base.moment is not None:
        out.moment = lambda r: base.moment(r / c)
    return out


def inverse(base, c=1.0):
    """Y = X**(-1/c); c = 1 is the inverse distribution."""
    out = Law(lambda y: c * y ** (-c - 1) * base.pdf(y ** -c),
               lambda y: base.sf(y ** -c), lambda y: base.cdf(y ** -c),
               ppf=lambda q: base.isf(q) ** (-1 / c), isf=lambda p: base.ppf(p) ** (-1 / c))
    if base.moment is not None:
        out.moment = lambda r: base.moment(-r / c)
    return out


def neg_exp(base):
    """Y = exp(-X), on (0, 1)."""
    return Law(lambda y: base.pdf(-np.log(y)) / y,
               lambda y: base.sf(-np.log(y)), lambda y: base.cdf(-np.log(y)),
               ppf=lambda q: np.exp(-base.isf(q)), isf=lambda p: np.exp(-base.ppf(p)),
               support=(0.0, 1.0))


def odds_unit(base):
    """Y = X / (1 + X), on (0, 1)."""
    def inv(x):
        return np.where(np.isinf(x), 1.0, x / (1 + x))
    return Law(lambda y: base.pdf(y / (1 - y)) / (1 - y) ** 2,
               lambda y: base.cdf(y / (1 - y)), lambda y: base.sf(y / (1 - y)),
               ppf=lambda q: inv(base.ppf(q)), isf=lambda p: inv(base.isf(p)),
               support=(0.0, 1.0))


# ---------------------------------------------------------------- generators
def distort(base, H, h, Hinv, Hbar=None, Hbarinv=None):
    """F_new = H(F). Hbar(s) = 1 - H(1 - s) gives an accurate upper tail."""
    def pdf(y):
        d = base.pdf(y)
        return np.where(d > 0, h(base.cdf(y), base.sf(y)) * d, 0.0)
    return Law(pdf, lambda y: H(base.cdf(y), base.sf(y)),
               None if Hbar is None else (lambda y: Hbar(base.cdf(y), base.sf(y))),
               ppf=lambda q: base.ppf(Hinv(q)),
               isf=None if Hbarinv is None else (lambda p: base.isf(Hbarinv(p))),
               support=base.support)


def exponentiated(base, a):
    return distort(base, lambda F, S: F ** a, lambda F, S: a * F ** (a - 1),
                   lambda q: q ** (1 / a),
                   lambda F, S: -np.expm1(a * np.log1p(-S)),
                   lambda p: -np.expm1(np.log1p(-p) / a))


def exponentiated_generalized(base, a, b):
    """F = (1 - S**a)**b."""
    return distort(base, lambda F, S: (-np.expm1(a * np.log(S))) ** b,
                   lambda F, S: a * b * S ** (a - 1) * (-np.expm1(a * np.log(S))) ** (b - 1),
                   lambda q: -np.expm1(np.log1p(-q ** (1 / b)) / a))


def marshall_olkin(base, a):
    return distort(base, lambda F, S: F / (F + a * S), lambda F, S: a / (F + a * S) ** 2,
                   lambda q: a * q / (1 - q + a * q),
                   lambda F, S: a * S / (F + a * S),
                   lambda p: p / (a * (1 - p) + p))


def half_logistic(base, lam):
    """Type I half-logistic-G: F = (1 - S**lam) / (1 + S**lam)."""
    return distort(base, lambda F, S: -np.expm1(lam * np.log(S)) / (1 + S ** lam),
                   lambda F, S: 2 * lam * S ** (lam - 1) / (1 + S ** lam) ** 2,
                   lambda q: -np.expm1(np.log((1 - q) / (1 + q)) / lam),
                   lambda F, S: 2 * S ** lam / (1 + S ** lam),
                   lambda p: (p / (2 - p)) ** (1 / lam))


def transmuted(base, lam):
    def inv(q):
        return 2 * q / (1 + lam + np.sqrt((1 + lam) ** 2 - 4 * lam * q))
    return distort(base, lambda F, S: F * (1 + lam * S), lambda F, S: 1 + lam - 2 * lam * F, inv,
                   lambda F, S: S * (1 - lam * F),
                   lambda p: 2 * p / (1 - lam + np.sqrt((1 - lam) ** 2 + 4 * lam * p)))


def alpha_power(base, a):
    """F = (a**F - 1) / (a - 1); a = 1 returns the baseline."""
    la = np.log(a)
    if abs(la) < 1e-8:
        return base
    return distort(base, lambda F, S: np.expm1(F * la) / np.expm1(la),
                   lambda F, S: la * np.exp(F * la) / np.expm1(la),
                   lambda q: np.log1p(q * np.expm1(la)) / la)


def odd_log_logistic(base, a):
    return distort(base, lambda F, S: F ** a / (F ** a + S ** a),
                   lambda F, S: a * (F * S) ** (a - 1) / (F ** a + S ** a) ** 2,
                   lambda q: q ** (1 / a) / (q ** (1 / a) + (1 - q) ** (1 / a)),
                   lambda F, S: S ** a / (F ** a + S ** a),
                   lambda p: p ** (1 / a) / (p ** (1 / a) + (1 - p) ** (1 / a)))


def truncated(base, lower, upper):
    Fl, Fu = float(base.cdf(lower)), float(base.cdf(upper))
    Sl, Su = float(base.sf(lower)), float(base.sf(upper))
    Z = Fu - Fl if Fl < 0.5 else Sl - Su
    a = max(lower, base.support[0])
    b = min(upper, base.support[1])
    return Law(lambda y: base.pdf(y) / Z,
               lambda y: (base.cdf(y) - Fl) / Z, lambda y: (base.sf(y) - Su) / Z,
               ppf=lambda q: base.ppf(Fl + q * Z), isf=lambda p: base.isf(Su + p * Z),
               support=(a, b))


def compound_geometric(base, p, kind="min"):
    """Min or max of N i.i.d. baseline values, P(N=n) = (1-p) p**(n-1)."""
    if kind == "min":
        return marshall_olkin(base, 1 - p)
    return marshall_olkin(base, 1 / (1 - p))


def compound_poisson(base, lam, kind="min"):
    """Min or max of N i.i.d. baseline values, N zero-truncated Poisson(lam)."""
    Z = np.expm1(lam)
    if kind == "max":
        return distort(base, lambda F, S: np.expm1(lam * F) / Z,
                       lambda F, S: lam * np.exp(lam * F) / Z,
                       lambda q: np.log1p(q * Z) / lam)
    return distort(base, lambda F, S: 1 - np.expm1(lam * S) / Z,
                   lambda F, S: lam * np.exp(lam * S) / Z,
                   lambda q: 1 - np.log1p((1 - q) * Z) / lam,
                   lambda F, S: np.expm1(lam * S) / Z,
                   lambda p: np.log1p(p * Z) / lam)


def through(outer, inner_value, inner_deriv, inner_inverse, support):
    """F(x) = outer.cdf(V(x)) for an increasing V: the T-X construction."""
    def pdf(x):
        v = inner_value(x)
        d = outer.pdf(v)
        return np.where(d > 0, d * inner_deriv(x), 0.0)
    return Law(pdf, lambda x: outer.cdf(inner_value(x)), lambda x: outer.sf(inner_value(x)),
               ppf=lambda q: inner_inverse(outer.ppf(q), False),
               isf=lambda p: inner_inverse(outer.isf(p), True), support=support)


def xg_g(outer, baseline):
    """XG-G (Cordeiro et al.): V = -log(1 - G(x)); baseline is a frozen scipy law."""
    def value(x):
        return -baseline.logsf(x)

    def deriv(x):
        return np.exp(baseline.logpdf(x) - baseline.logsf(x))

    def inv(v, upper):
        # G = 1 - exp(-v)
        return np.where(v < np.log(2), baseline.ppf(-np.expm1(-v)), baseline.isf(np.exp(-v)))
    return through(outer, value, deriv, inv, baseline.support())


def odds_xg_g(outer, baseline):
    """Odds XG-G (Maiti & Pramanik): V = G / (1 - G)."""
    def value(x):
        return baseline.cdf(x) / baseline.sf(x)

    def deriv(x):
        return baseline.pdf(x) / baseline.sf(x) ** 2

    def inv(v, upper):
        return np.where(v < 1, baseline.ppf(v / (1 + v)), baseline.isf(1 / (1 + v)))
    return through(outer, value, deriv, inv, baseline.support())


def additive(law1, law2):
    """Competing risks: S = S1 * S2."""
    def pdf(x):
        return law1.pdf(x) * law2.sf(x) + law2.pdf(x) * law1.sf(x)
    return Law(pdf, lambda x: law1.cdf(x) + law1.sf(x) * law2.cdf(x), lambda x: law1.sf(x) * law2.sf(x))


def numeric(pdf_unnormalised, support=(0.0, np.inf), scale=1.0, cells=400):
    """Law from an unnormalised density: Gauss-Legendre cells plus interpolation-free lookup.

    Only half-lines [0, inf) are needed here. The mass beyond 60*scale is negligible
    for the exponential-type tails this is used with.
    """
    a = support[0]
    edges = a + 60 * scale * np.linspace(0, 1, cells + 1) ** 2
    nodes, weights = np.polynomial.legendre.leggauss(12)

    def area(lo, hi):
        half = (hi - lo)[..., None] / 2
        return (pdf_unnormalised(lo[..., None] + half * (nodes + 1)) * weights * half).sum(-1)
    cum = np.concatenate([[0.0], np.cumsum(area(edges[:-1], edges[1:]))])
    Z = cum[-1]
    tail = np.concatenate([np.cumsum(area(edges[:-1], edges[1:])[::-1])[::-1], [0.0]])

    def cdf(x):
        t = np.minimum(x, edges[-1])
        i = np.clip(np.searchsorted(edges, t, side="right") - 1, 0, cells - 1)
        return np.minimum((cum[i] + area(edges[i], t)) / Z, 1.0)

    def sf(x):
        t = np.minimum(x, edges[-1])
        i = np.clip(np.searchsorted(edges, t, side="right") - 1, 0, cells - 1)
        return np.maximum((tail[i + 1] + area(t, edges[i + 1])) / Z, 0.0)
    return Law(lambda x: pdf_unnormalised(x) / Z, cdf, sf, support=support)
