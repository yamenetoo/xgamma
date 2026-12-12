"""All continuous members of the Xgamma family."""
import numpy as np
from scipy import special, stats

from . import law as L
from .base import Param, lq_valid, register, theta

TWO_PI = 2 * np.pi


# ------------------------------------------------------------ core laws
def ext_law(th, shape, mix):
    w = th / (th + mix)
    return L.gamma_mixture(th, [shape, shape + 2], [w, 1 - w])


def xg_law(th):
    return ext_law(th, 1.0, 1.0)


def xg2_law(th, alpha):
    return ext_law(th, 1.0, alpha)


def weighted_law(th, r):
    return ext_law(th, r + 1, (r + 1) * (r + 2) / 2)


def alpha_from_quasi(eta, th):
    """Quasi xgamma (eta, theta) -> alpha of the two-parameter law."""
    return th / eta


def alpha_from_new_extended(b, th):
    return b / th


def alpha_(start=1.0):
    return Param("alpha", start=start, closed=True)


def pos(name, start=1.0):
    return Param(name, start=start)


def add(name, params, build, group, status="definition", note="", source=""):
    globals()[name] = register(name, params, build, group, status, note, source)


XG2018 = "10.2991/jsta.2018.17.4.9"
add("xgamma", [theta()], xg_law, "core", "checked", source="10.22237/jmasm/1462077420")
add("xgamma_ext", [theta(), pos("shape"), Param("mix", start=1.0, closed=True)], ext_law, "core", "checked",
    "3-parameter master law", "arXiv:1909.01103")
add("xgamma2", [theta(), alpha_()], xg2_law, "core", "checked",
    "also quasi and new-extended xgamma (see alpha_from_*)", XG2018)
add("xgamma_weighted", [theta(), Param("r", start=1.0, closed=True)], weighted_law, "core", "checked",
    "weight x**r")
add("xgamma_lengthbiased", [theta()], lambda t: weighted_law(t, 1.0), "core", "checked")
add("xgamma_areabiased", [theta()], lambda t: weighted_law(t, 2.0), "core", "checked")

# ------------------------------------------------------------ transforms
add("xgamma_power", [theta(), pos("power")], lambda t, c: L.power(xg_law(t), c), "transform")
add("xgamma2_power", [theta(), alpha_(), pos("power")], lambda t, a, c: L.power(xg2_law(t, a), c),
    "transform", note="power quasi xgamma", source="10.1016/j.heliyon.2025.e41976")
add("xgamma_inverse", [theta()], lambda t: L.inverse(xg_law(t)), "transform", "checked",
    source="10.1007/s40745-019-00211-w")
add("xgamma_geninverse", [theta(), pos("power")], lambda t, c: L.inverse(xg_law(t), c), "transform")
add("xgamma_log", [theta()], lambda t: L.neg_exp(xg_law(t)), "unit", "checked", "Y=exp(-X)")
add("xgamma2_log", [theta(), alpha_()], lambda t, a: L.neg_exp(xg2_law(t, a)), "unit",
    source="10.1155/jom/2556529")
add("xgamma_unit", [theta()], lambda t: L.odds_unit(xg_law(t)), "unit", "checked",
    "Y=X/(1+X); equals odds XG-uniform", "10.53560/ppasa(59-1)636")

# ------------------------------------------------------------ generators on xgamma
add("xgamma_exponentiated", [theta(), pos("expo")], lambda t, a: L.exponentiated(xg_law(t), a), "generator", "checked")
add("xgamma_expgeneralized", [theta(), pos("a"), pos("b")],
    lambda t, a, b: L.exponentiated_generalized(xg_law(t), a, b), "generator")
add("xgamma_mo", [theta(), pos("tilt")], lambda t, a: L.marshall_olkin(xg_law(t), a), "generator")
add("xgamma_halflogistic", [theta(), pos("lam")], lambda t, a: L.half_logistic(xg_law(t), a), "generator",
    "assumed", "type I half-logistic-G")
add("xgamma_halflogistic_mo", [theta(), pos("lam"), pos("tilt")],
    lambda t, a, b: L.half_logistic(L.marshall_olkin(xg_law(t), b), a), "generator", "assumed")
add("xgamma_transmuted", [theta(), Param("lam", -1, 1, 0.0, closed=True)],
    lambda t, a: L.transmuted(xg_law(t), a), "generator")
add("xgamma_inverse_transmuted", [theta(), Param("lam", -1, 1, 0.0, closed=True)],
    lambda t, a: L.transmuted(L.inverse(xg_law(t)), a), "generator")
add("xgamma_alphapower", [theta(), pos("a", 1.5)], lambda t, a: L.alpha_power(xg_law(t), a), "generator")
add("xgamma_oddloglogistic", [theta(), pos("a")], lambda t, a: L.odd_log_logistic(xg_law(t), a), "generator")
add("xgamma_truncated",
    [theta(), Param("lower", -1e-300, np.inf, 0.0, fixed=True), Param("upper", 0, np.inf, 1e300, closed=True, fixed=True)],
    lambda t, lo, hi: L.truncated(xg_law(t), lo, hi), "generator", note="lower and upper are fixed when fitting")


def equilibrium_law(th):
    base = xg_law(th)
    k, w = base.shapes, base.weights
    mu = float((w * k).sum() / th)

    def cdf(x):
        partial = sum(wi * ki / th * special.gammainc(ki + 1, th * x) for ki, wi in zip(k, w))
        return (x * base.sf(x) + partial) / mu

    def sf(x):
        upper = sum(wi * ki / th * special.gammaincc(ki + 1, th * x) for ki, wi in zip(k, w))
        return np.maximum(upper - x * base.sf(x), 0) / mu
    return L.Law(lambda x: base.sf(x) / mu, cdf, sf)


add("xgamma_equilibrium", [theta()], equilibrium_law, "derived", note="density S(x)/mean",
    source="10.66721/99jshb97")


def double_weighted_law(th, c):
    base = xg_law(th)
    return L.numeric(lambda x: x * base.pdf(x) * base.cdf(c * x), scale=3 / th)


add("xgamma_doubleweighted", [theta(), pos("c")], double_weighted_law, "derived", "assumed",
    "density proportional to x f(x) F(cx)", "10.2478/bile-2026-0005")


def sum_law(th, n):
    n = int(round(n))
    w = th / (th + 1)
    j = np.arange(n + 1)
    return L.gamma_mixture(th, n + 2 * j, stats.binom.pmf(j, n, 1 - w))


add("xgamma_sum", [theta(), Param("n", 0, np.inf, 2, fixed=True)], sum_law, "derived",
    note="sum of n i.i.d. xgamma (exact gamma mixture)")


def ratio_law(t1, t2):
    """Z = X/Y for independent xgamma(t1), xgamma(t2): mixture of scaled beta-prime."""
    parts = []
    for k1, w1 in ((1, t1 / (1 + t1)), (3, 1 / (1 + t1))):
        for k2, w2 in ((1, t2 / (1 + t2)), (3, 1 / (1 + t2))):
            parts.append((w1 * w2, stats.betaprime(k1, k2, scale=t2 / t1)))
    return L.Law(lambda z: sum(w * d.pdf(z) for w, d in parts), lambda z: sum(w * d.cdf(z) for w, d in parts),
                 lambda z: sum(w * d.sf(z) for w, d in parts))


add("xgamma_ratio", [theta(), Param("theta2", start=1.0)], ratio_law, "derived", note="X/Y",
    source="arXiv:2402.14377")


def wrapped_law(th):
    """Xgamma wrapped on the circle [0, 2*pi): closed geometric sums."""
    r = np.exp(-TWO_PI * th)
    s0 = 1 / (1 - r)
    s1 = r / (1 - r) ** 2
    s2 = r * (1 + r) / (1 - r) ** 3

    def pdf(x):
        quad = x * x * s0 + 2 * TWO_PI * x * s1 + TWO_PI ** 2 * s2
        return th ** 2 / (1 + th) * np.exp(-th * x) * (s0 + th / 2 * quad)

    base = xg_law(th)

    def cdf(x):
        total, k = 0.0, 0
        while True:
            term = base.sf(TWO_PI * k + 0 * x) - base.sf(x + TWO_PI * k)
            total = total + term
            k += 1
            if base.sf(np.asarray(TWO_PI * k)) < 1e-17 or k > 100000:
                return total
    return L.Law(pdf, cdf, support=(0.0, TWO_PI))


add("xgamma_wrapped", [theta()], wrapped_law, "circular", note="angles in [0, 2*pi)", source="arXiv:1903.00177")


# ------------------------------------------------------------ compounds and competing risks
def _compound(kind, how):
    fn = L.compound_geometric if how == "geom" else L.compound_poisson
    return lambda t, a, p: fn(xg2_law(t, a), p, kind)


for kind in ("min", "max"):
    add(f"xgamma2_geometric_{kind}", [theta(), alpha_(), Param("p", 0, 1, 0.5)], _compound(kind, "geom"),
        "compound", "assumed", f"{kind} of a geometric number of terms", "10.2298/fil1916291s")
    add(f"xgamma2_zpoisson_{kind}", [theta(), alpha_(), pos("lam")], _compound(kind, "pois"),
        "compound", "assumed", f"{kind} of a zero-truncated Poisson number of terms")

add("xgamma_additive_burr12", [theta(), pos("c", 2.0), pos("k"), pos("s")],
    lambda t, c, k, s: L.additive(xg_law(t), L.Law(
        lambda x: stats.burr12.pdf(x, c, k, scale=s), lambda x: stats.burr12.cdf(x, c, k, scale=s),
        lambda x: stats.burr12.sf(x, c, k, scale=s))),
    "competing risks", "definition", "S = S_xgamma * S_BurrXII", "10.3390/sym16060659")


def lq_parts(th, lam):
    """Shapes and weights (rate theta) of the Lindley-quasi xgamma law; a weight can be negative."""
    d = (lam + th) ** 2
    return np.array([1.0, 2.0, 3.0]), np.array([((lam + th) * lam + th * (th - 1)) / d,
                                                lam * (th - 1) / d, 1 / (lam + th)])


def lq_law(th, lam, r=0.0):
    k, w = lq_parts(th, lam)
    if r:
        w = w * np.exp(special.gammaln(k + r) - special.gammaln(k))
        w, k = w / w.sum(), k + r
    return L.gamma_mixture(th, k, w)


add("xgamma_lindleyquasi", [theta(), Param("lam", start=1.0)], lq_law, "mixture", "assumed",
    "formula read by machine extraction from the Poisson paper (eq. 2)", "10.55810/2313-0083.1088")
add("xgamma_lindleyquasi_weighted", [theta(), Param("lam", start=1.0), Param("r", start=1.0, closed=True)], lq_law,
    "mixture", "assumed", "generalised Lindley-quasi taken as weight x**r", "10.2478/jamsi-2021-0001")
xgamma_lindleyquasi.valid = xgamma_lindleyquasi_weighted.valid = lq_valid


# ------------------------------------------------------------ XG-G and odds XG-G members
def lindley_frozen(lam):
    return _Frozen(L.gamma_mixture(lam, [1, 2], [lam / (1 + lam), 1 / (1 + lam)]))


class _Frozen:
    """Give a Law the small part of the frozen-scipy interface the generators use."""

    def __init__(self, law):
        self.l = law
        self.pdf, self.logpdf, self.cdf, self.sf, self.ppf, self.isf = (
            law.pdf, law.logpdf, law.cdf, law.sf, law.ppf, law.isf)

    def logsf(self, x):
        return np.log(self.l.sf(x))

    def support(self):
        return self.l.support


MEMBERS = {
    "exponential": ([pos("rate")], lambda r: stats.expon(scale=1 / r)),
    "weibull": ([pos("k"), pos("s")], lambda k, s: stats.weibull_min(k, scale=s)),
    "lindley": ([pos("lam")], lindley_frozen),
    "burr12": ([pos("c", 2.0), pos("k"), pos("s")], lambda c, k, s: stats.burr12(c, k, scale=s)),
    "normal": ([Param("mu", -np.inf, np.inf, 0.0), pos("sigma")], lambda m, s: stats.norm(m, s)),
    "lomax": ([pos("k", 2.0), pos("s")], lambda k, s: stats.lomax(k, scale=s)),
    "frechet": ([pos("k", 2.0), pos("s")], lambda k, s: stats.invweibull(k, scale=s)),
}


def _member(gen, make):
    return lambda t, *p: gen(xg_law(t), make(*p))


for base_name, (pars, make) in MEMBERS.items():
    note = {"exponential": "identical to xgamma2(theta*rate, alpha=rate)",
            "weibull": "identical to power xgamma2", "frechet": "also called inverse Weibull"}.get(base_name, "")
    add(f"xg_{base_name}", [theta()] + pars, _member(L.xg_g, make), "XG-G", "definition", note)
for base_name in ("exponential", "weibull", "burr12", "normal", "lindley", "lomax", "frechet"):
    pars, make = MEMBERS[base_name]
    add(f"oxg_{base_name}", [theta()] + pars, _member(L.odds_xg_g, make), "Odds XG-G", "definition")

add("xg_weibull_truncated", [theta(), pos("k"), pos("s"), Param("upper", start=1e3, fixed=True)],
    lambda t, k, s, u: L.truncated(L.xg_g(xg_law(t), stats.weibull_min(k, scale=s)), 0.0, u), "XG-G",
    "definition", "right-truncated XG-G member", "10.1063/5.0161683")
