"""Estimation (MLE, moments, LSE, WLSE, CvM, AD, MPS) and goodness of fit."""
import warnings

import numpy as np
from scipy import optimize

METHODS = ("mle", "mom", "lse", "wlse", "cvm", "ad", "mps")


def _to_free(p, v):
    if np.isfinite(p.lo) and np.isfinite(p.hi):
        u = np.clip((v - p.lo) / (p.hi - p.lo), 1e-6, 1 - 1e-6)
        return np.log(u / (1 - u))
    if np.isfinite(p.lo):
        return np.log(max(v - p.lo, 1e-8))
    return v


def _from_free(p, z):
    if np.isfinite(p.lo) and np.isfinite(p.hi):
        return p.lo + (p.hi - p.lo) / (1 + np.exp(-np.clip(z, -30, 30)))
    if np.isfinite(p.lo):
        return p.lo + np.exp(np.clip(z, -30, 30))
    return z


class FitResult:
    def __init__(self, dist, params, method, stderr, loglik, n, data, converged, warnings_):
        self.dist, self.params, self.method, self.stderr = dist, params, method, stderr
        self.loglik, self.n, self.data, self.converged, self.warnings = loglik, n, data, converged, warnings_
        k = len(stderr)
        self.aic = 2 * k - 2 * loglik
        self.aicc = self.aic + (2 * k * (k + 1) / (n - k - 1) if n - k - 1 > 0 else np.inf)
        self.bic = k * np.log(n) - 2 * loglik

    def frozen(self):
        return self.dist(*self.params.values())

    def gof(self, bootstrap=0, seed=None):
        """KS, CvM, AD for complete continuous data; optional parametric bootstrap p-values."""
        if self.dist.is_discrete or self.data is None:
            raise ValueError("gof statistics need complete continuous data")
        stat = _edf_stats(self.frozen().cdf(np.sort(self.data)))
        if bootstrap:
            rng = np.random.default_rng(seed)
            hits = {key: 1 for key in stat}
            for _ in range(bootstrap):
                sample = self.frozen().rvs(size=self.n, random_state=rng)
                r = fit(self.dist, sample, method=self.method, fixed=self._fixed, start=self.params, se=False)
                s = _edf_stats(r.frozen().cdf(np.sort(sample)))
                for key in stat:
                    hits[key] += s[key] >= stat[key]
            stat.update({"p_" + key: hits[key] / (bootstrap + 1) for key in list(stat)})
        return stat

    def summary(self):
        rows = [f"{self.dist.name}  method={self.method}  n={self.n}  logL={self.loglik:.4f}  "
                f"AIC={self.aic:.4f}  BIC={self.bic:.4f}"]
        for name, val in self.params.items():
            se = self.stderr.get(name)
            rows.append(f"  {name:8s} {val:.6g}" + ("" if se is None else f"  (se {se:.3g})"))
        rows += ["  warning: " + w for w in self.warnings]
        return "\n".join(rows)

    __repr__ = summary


def _edf_stats(u):
    n = len(u)
    u = np.clip(u, 1e-15, 1 - 1e-15)
    i = np.arange(1, n + 1)
    return {"KS": float(max((i / n - u).max(), (u - (i - 1) / n).max())),
            "CvM": float(1 / (12 * n) + ((u - (2 * i - 1) / (2 * n)) ** 2).sum()),
            "AD": float(-n - ((2 * i - 1) * (np.log(u) + np.log1p(-u[::-1]))).sum() / n)}


def fit(dist, data=None, method="mle", right=None, left=None, interval=None, fixed=None, start=None, se=True):
    """Fit a family distribution.

    right / left : boolean masks marking right / left censored entries of data.
    interval     : (lower, upper) arrays of interval-censored observations.
    fixed        : dict of parameters held fixed.
    """
    method = method.lower()
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    x = np.empty(0) if data is None else np.asarray(data, float)
    rc = np.zeros(x.size, bool) if right is None else np.asarray(right, bool)
    lc = np.zeros(x.size, bool) if left is None else np.asarray(left, bool)
    iv = None if interval is None else (np.asarray(interval[0], float), np.asarray(interval[1], float))
    censored = rc.any() or lc.any() or iv is not None
    if censored and method != "mle":
        raise ValueError("censored data are supported by method='mle' only")
    if dist.is_discrete and method not in ("mle", "mom"):
        raise ValueError("discrete distributions support 'mle' and 'mom'")
    fixed = dict(fixed or {})
    info = dist.params_info
    for p in info:
        if p.fixed and p.name not in fixed:
            fixed[p.name] = (start or {}).get(p.name, p.start)
    free = [p for p in info if p.name not in fixed]
    n = x.size + (0 if iv is None else iv[0].size)
    if n == 0:
        raise ValueError("no data")
    exact = x[~(rc | lc)]
    sx = np.sort(x)
    logf = dist.logpmf if dist.is_discrete else dist.logpdf

    def full(z):
        vals = dict(fixed)
        vals.update({p.name: _from_free(p, zi) for p, zi in zip(free, z)})
        return [vals[p.name] for p in info]

    def loglik(args):
        total = logf(exact, *args).sum()
        if rc.any():
            total += dist.logsf(x[rc], *args).sum()
        if lc.any():
            total += dist.logcdf(x[lc], *args).sum()
        if iv is not None:
            lo, hi = iv
            total += np.log(np.maximum(dist.sf(lo, *args) - dist.sf(hi, *args), 1e-300)).sum()
        return total

    def objective(z):
        args = full(z)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if method == "mle":
                v = -loglik(args)
            elif method == "mom":
                v = 0.0
                for r in range(1, len(free) + 1):
                    emp = np.mean(sx ** r)
                    v += ((dist.moment(r, *args) - emp) / (abs(emp) + 1e-12)) ** 2
            else:
                u = dist.cdf(sx, *args)
                i = np.arange(1, n + 1)
                if method == "lse":
                    v = ((u - i / (n + 1)) ** 2).sum()
                elif method == "wlse":
                    wt = (n + 1) ** 2 * (n + 2) / (i * (n - i + 1))
                    v = (wt * (u - i / (n + 1)) ** 2).sum()
                elif method == "cvm":
                    v = _edf_stats(u)["CvM"]
                elif method == "ad":
                    v = _edf_stats(u)["AD"]
                else:  # mps
                    d = np.diff(np.concatenate([[0], u, [1]]))
                    ties = d <= 0
                    if ties.any():
                        dens = dist.pdf(np.concatenate([sx, sx[-1:]]), *args)
                        d = np.where(ties, np.maximum(dens, 1e-300), d)
                    v = -np.log(d).sum()
        return float(v) if np.isfinite(v) else 1e12

    notes = []
    if free:
        z0 = np.array([_to_free(p, (start or {}).get(p.name, p.start)) for p in free])
        starts = [z0] if start else [z0, z0 + 1.0, z0 - 1.0]
        if not start and exact.size and exact.mean() > 0 and free[0].name == "theta":
            z1 = z0.copy()
            z1[0] = np.log(1.5 / exact.mean())
            starts.append(z1)
        best = None
        for s in starts:
            res = optimize.minimize(objective, s, method="Nelder-Mead",
                                    options=dict(xatol=1e-8, fatol=1e-10, maxiter=400 * len(free)))
            if best is None or res.fun < best.fun:
                best = res
        res = optimize.minimize(objective, best.x, method="Nelder-Mead",
                                options=dict(xatol=1e-9, fatol=1e-11, maxiter=600 * len(free)))
        zhat, converged = res.x, bool(res.success)
    else:
        zhat, converged = np.empty(0), True
    args = full(zhat)
    params = {p.name: float(v) for p, v in zip(info, args)}
    ll = float(loglik(args))
    if not converged:
        notes.append("optimiser did not converge")
    for p in free:
        v = params[p.name]
        if (np.isfinite(p.lo) and v - p.lo < 1e-4) or (np.isfinite(p.hi) and p.hi - v < 1e-4) or v > 1e6:
            notes.append(f"{p.name} is on the boundary of its domain")
    stderr = {p.name: None for p in free}
    if se and method == "mle" and free:
        stderr, ok = _stderr(lambda a: -loglik(a), params, free, info)
        if not ok:
            notes.append("information matrix is near singular: weak identifiability")
    res = FitResult(dist, params, method, stderr, ll, n, None if censored else x, converged, notes)
    res._fixed = fixed
    return res


def _stderr(nll, params, free, info):
    base = np.array([params[p.name] for p in free])
    h = 1e-4 * np.maximum(np.abs(base), 0.1)
    k = len(base)

    def f(v):
        vals = dict(params)
        vals.update({p.name: vi for p, vi in zip(free, v)})
        return nll([vals[p.name] for p in info])

    H = np.empty((k, k))
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for i in range(k):
            for j in range(i, k):
                ei, ej = np.eye(k)[i] * h[i], np.eye(k)[j] * h[j]
                H[i, j] = H[j, i] = (f(base + ei + ej) - f(base + ei - ej) - f(base - ei + ej)
                                     + f(base - ei - ej)) / (4 * h[i] * h[j])
    if not np.all(np.isfinite(H)):
        return {p.name: None for p in free}, False
    d = np.sqrt(np.abs(np.diag(H)))
    if np.any(d == 0) or np.linalg.cond(H / np.outer(d, d)) > 1e8 or np.any(np.linalg.eigvalsh(H) <= 0):
        return {p.name: None for p in free}, False
    cov = np.linalg.inv(H)
    return {p.name: float(np.sqrt(cov[i, i])) for i, p in enumerate(free)}, True


def compare(data, dists, **kw):
    """Fit several family members to the same data; best AIC first."""
    results = [fit(d, data, **kw) for d in dists]
    return sorted(results, key=lambda r: r.aic)
