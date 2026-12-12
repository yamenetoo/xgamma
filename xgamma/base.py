"""Turn a Law builder into a scipy.stats distribution, with metadata."""
import warnings

import numpy as np
from scipy import integrate, stats

REGISTRY = {}


class Param:
    """name, open/closed domain used both for checking and for fitting."""

    def __init__(self, name, lo=0.0, hi=np.inf, start=1.0, closed=False, fixed=False):
        self.name, self.lo, self.hi, self.start, self.closed, self.fixed = name, lo, hi, start, closed, fixed

    def ok(self, v):
        if self.closed:
            return (v >= self.lo) & (v <= self.hi)
        return (v > self.lo) & (v < self.hi)


def theta(start=1.0):
    return Param("theta", start=start)


def lq_valid(th, lam, *rest):
    """Where the Lindley-quasi xgamma density is non-negative (needed when theta < 1)."""
    A = (lam + th) * th ** 2 / 2
    B = th * (th - 1) * lam
    C = (lam + th) * lam + th * (th - 1)
    return (C >= 0) & ((B >= 0) | (B ** 2 <= 4 * A * C))


class LawDistribution(stats.rv_continuous):
    valid = None
    def __init__(self, name, params, build, **kw):
        self.params_info, self.build = params, build
        self._init_kw = dict(params=params, build=build)
        kw.setdefault("shapes", ", ".join(p.name for p in params))
        kw.setdefault("a", -np.inf)
        kw.setdefault("b", np.inf)
        super().__init__(name=name, **kw)

    def _updated_ctor_param(self):
        d = super()._updated_ctor_param()
        d.update(self._init_kw)
        return d

    def law(self, *args):
        return self.build(*[float(a) for a in args])

    def _argcheck(self, *args):
        ok = True
        for p, v in zip(self.params_info, args):
            ok = ok & p.ok(np.asarray(v, float))
        if self.valid is not None:
            ok = ok & self.valid(*[np.asarray(a, float) for a in args])
        if self.name.endswith("truncated"):
            ok = ok & (np.asarray(args[-2]) < np.asarray(args[-1]))
        return ok

    def _get_support(self, *args):
        arr = np.broadcast_arrays(*[np.asarray(a, float) for a in args])
        lo, hi = np.empty(arr[0].shape), np.empty(arr[0].shape)
        for idx in np.ndindex(arr[0].shape):
            vals = [a[idx] for a in arr]
            if np.all(self._argcheck(*vals)):
                lo[idx], hi[idx] = self.law(*vals).support
            else:
                lo[idx], hi[idx] = np.nan, np.nan
        return lo[()], hi[()]

    def _apply(self, method, x, args):
        arr = np.broadcast_arrays(np.asarray(x, float), *[np.asarray(a, float) for a in args])
        x, pars = arr[0], arr[1:]
        out = np.full(x.shape, np.nan)
        if x.size == 0:
            return out
        table = np.stack([p.ravel() for p in pars], axis=1)
        uniq, inv = np.unique(table, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        flat, res = x.ravel(), out.ravel()
        for i, row in enumerate(uniq):
            m = inv == i
            res[m] = np.asarray(getattr(self.law(*row), method)(flat[m]), float).reshape(-1)
        return res.reshape(x.shape)

    def _pdf(self, x, *a):
        return self._apply("pdf", x, a)

    def _logpdf(self, x, *a):
        return self._apply("logpdf", x, a)

    def _cdf(self, x, *a):
        return self._apply("cdf", x, a)

    def _sf(self, x, *a):
        return self._apply("sf", x, a)

    def _ppf(self, q, *a):
        return self._apply("ppf", q, a)

    def _isf(self, q, *a):
        return self._apply("isf", q, a)

    def _munp(self, n, *args):
        arr = np.broadcast_arrays(*[np.asarray(a, float) for a in args])
        out = np.empty(arr[0].shape)
        for idx in np.ndindex(arr[0].shape):
            out[idx] = self._moment_of(self.law(*[a[idx] for a in arr]), float(n))
        return out[()]

    @staticmethod
    def _moment_of(law, n):
        if law.moment is not None:
            return law.moment(n)
        cuts = [float(v) for v in law.ppf(np.array([0.01, 0.5, 0.99, 0.99999]))]
        edges = [law.support[0]] + cuts + [law.support[1]]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return sum(integrate.quad(lambda t: float(t ** n * law.pdf(t)), u, v, limit=200)[0]
                       for u, v in zip(edges[:-1], edges[1:]) if v > u)

    def fit_data(self, data, **kw):
        from .fit import fit
        return fit(self, data, **kw)


def register(name, params, build, group, status, note="", source="", discrete=False, cls=LawDistribution):
    """status: 'checked' formula confirmed against the source paper;
    'definition' built from the standard definition, paper formulas not compared;
    'assumed' the source construction is unread or ambiguous."""
    dist = cls(name, params, build)
    dist.group, dist.status, dist.note, dist.source, dist.is_discrete = group, status, note, source, discrete
    REGISTRY[name] = dist
    return dist
