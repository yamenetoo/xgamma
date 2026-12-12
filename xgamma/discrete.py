"""Count distributions, as scipy.stats.rv_discrete."""
import numpy as np
from scipy import stats

from .base import REGISTRY, Param, lq_valid
from .distributions import ext_law, lq_parts, xg2_law, xg_law
from . import law as L


class Pmf:
    def __init__(self, pmf, cdf, sf):
        self.pmf, self.cdf, self.sf = pmf, cdf, sf


def nb_mixture(th, shapes, weights):
    """Poisson(lambda) with lambda ~ gamma mixture: negative binomial mixture."""
    p = th / (1 + th)
    parts = list(zip(shapes, weights))
    return Pmf(lambda k: sum(w * stats.nbinom.pmf(k, s, p) for s, w in parts),
               lambda k: sum(w * stats.nbinom.cdf(k, s, p) for s, w in parts),
               lambda k: sum(w * stats.nbinom.sf(k, s, p) for s, w in parts))


def discretised(law):
    """Survival discretisation: P(K = k) = S(k) - S(k+1)."""
    return Pmf(lambda k: law.sf(k) - law.sf(k + 1.0), lambda k: 1 - law.sf(k + 1.0), lambda k: law.sf(k + 1.0))


def density_discrete(th):
    """P(K = k) proportional to the xgamma density at k (closed normaliser)."""
    r = np.exp(-th)
    total = 1 / (1 - r) + th / 2 * r * (1 + r) / (1 - r) ** 3

    def pmf(k):
        return (1 + th * k * k / 2) * np.exp(-th * k) / total

    def sf(k):  # sum over j >= n, n = k + 1
        n = k + 1.0
        s0 = 1 / (1 - r)
        s1 = r / (1 - r) ** 2
        s2 = r * (1 + r) / (1 - r) ** 3
        return np.exp(-th * n) * (s0 + th / 2 * (n * n * s0 + 2 * n * s1 + s2)) / total
    return Pmf(pmf, lambda k: 1 - sf(k), sf)


class PmfDistribution(stats.rv_discrete):
    valid = None
    def __init__(self, name=None, params=None, build=None, **kw):
        self.params_info, self.build = params, build
        self._init_kw = dict(params=params, build=build)
        kw.setdefault("shapes", ", ".join(p.name for p in params))
        kw.setdefault("a", 0)
        super().__init__(name=name, **kw)

    def _updated_ctor_param(self):
        d = super()._updated_ctor_param()
        d.update(self._init_kw)
        return d

    def _argcheck(self, *args):
        ok = True
        for p, v in zip(self.params_info, args):
            ok = ok & p.ok(np.asarray(v, float))
        if self.valid is not None:
            ok = ok & self.valid(*[np.asarray(a, float) for a in args])
        return ok

    def law(self, *args):
        return self.build(*[float(a) for a in args])

    def _apply(self, method, k, args):
        arr = np.broadcast_arrays(np.asarray(k, float), *[np.asarray(a, float) for a in args])
        k, pars = arr[0], arr[1:]
        res = np.full(k.size, np.nan)
        if k.size:
            table = np.stack([p.ravel() for p in pars], axis=1)
            uniq, inv = np.unique(table, axis=0, return_inverse=True)
            inv = inv.reshape(-1)
            for i, row in enumerate(uniq):
                m = inv == i
                res[m] = getattr(self.law(*row), method)(k.ravel()[m])
        return res.reshape(k.shape)

    def _pmf(self, k, *a):
        return self._apply("pmf", k, a)

    def _cdf(self, k, *a):
        return self._apply("cdf", np.floor(k), a)

    def _sf(self, k, *a):
        return self._apply("sf", np.floor(k), a)

    def fit_data(self, data, **kw):
        from .fit import fit
        return fit(self, data, **kw)


def add(name, params, build, status="definition", note="", source=""):
    d = PmfDistribution(name, params, build)
    d.group, d.status, d.note, d.source, d.is_discrete = "discrete", status, note, source, True
    REGISTRY[name] = d
    globals()[name] = d


def th_(start=1.0):
    return Param("theta", start=start)


al = Param("alpha", start=1.0, closed=True)


def _xg2_weights(t, a):
    w = t / (t + a)
    return [w, 1 - w]


def _poisson_xg2(t, a):
    return nb_mixture(t, [1, 3], _xg2_weights(t, a))


def _zip(t, a, pz):
    base = _poisson_xg2(t, a)
    return Pmf(lambda k: (1 - pz) * base.pmf(k) + pz * (k == 0), lambda k: pz + (1 - pz) * base.cdf(k),
               lambda k: (1 - pz) * base.sf(k))


def _two_sum(t):
    w = t / (t + 1)
    return nb_mixture(t, [2, 4, 6], [w * w, 2 * w * (1 - w), (1 - w) ** 2])


add("xgamma_poisson", [th_(), al], _poisson_xg2, "checked", "Poisson mixed by xgamma2", "10.3233/mas-200484")
add("xgamma_poisson_zi", [th_(), al, Param("pzero", 0, 1, 0.2, closed=True)], _zip, "definition",
    "zero-inflated", "10.1007/s11227-026-08763-4")
add("xgamma_poisson_twosum", [th_()], _two_sum, "definition", "Poisson mixed by a sum of two xgamma",
    "10.21608/cjmss.2026.447998.1337")
add("xgamma_discrete1", [th_()], lambda t: discretised(xg_law(t)), "definition", "survival discretisation")
add("xgamma_discrete2", [th_()], density_discrete, "definition", "pmf proportional to the density")
add("xgamma2_discrete", [th_(), al], lambda t, a: discretised(xg2_law(t, a)), "definition", "discrete quasi",
    "10.1007/s11009-019-09731-7")
add("xgamma2_power_discrete", [th_(), al, Param("power")], lambda t, a, c: discretised(L.power(xg2_law(t, a), c)),
    "definition", "discrete power quasi", "10.1155/2024/1913285")
add("xgamma_ext_discrete", [th_(), Param("shape"), Param("mix", closed=True)],
    lambda t, s, m: discretised(ext_law(t, s, m)), "assumed", "survival discretisation of the master law",
    "10.3934/math.2025277")


def _poisson_lq(t, lam):
    return nb_mixture(t, *lq_parts(t, lam))


add("xgamma_poisson_lindleyquasi", [th_(), Param("lam")], _poisson_lq, "assumed",
    "Poisson mixed by the Lindley-quasi xgamma", "10.55810/2313-0083.1088")
xgamma_poisson_lindleyquasi.valid = lq_valid
