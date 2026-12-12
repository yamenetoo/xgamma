"""xgamma: the Xgamma distribution and its generalisations."""
import numpy as np

from . import law
from .base import REGISTRY, LawDistribution, Param, register
from .distributions import *  # noqa: F401,F403
from .distributions import alpha_from_new_extended, alpha_from_quasi, xg_law
from .discrete import *  # noqa: F401,F403
from .fit import compare, fit

globals().update(REGISTRY)

__version__ = "0.1.0"
__author__ = "M. Yamen AL-Mohamad"


def catalogue():
    """List every distribution with its parameters and verification status."""
    return [dict(name=n, parameters=[p.name for p in d.params_info], group=d.group, status=d.status,
                 note=d.note, source=d.source) for n, d in REGISTRY.items()]


def xg_g(baseline, theta):
    """XG-G law for any frozen scipy continuous baseline."""
    return law.xg_g(xg_law(theta), baseline)


def odds_xg_g(baseline, theta):
    return law.odds_xg_g(xg_law(theta), baseline)


def bivariate_pdf(x, y, theta1, theta2, rho):
    """FGM-copula bivariate xgamma, -1 <= rho <= 1."""
    a, b = xg_law(theta1), xg_law(theta2)
    return a.pdf(x) * b.pdf(y) * (1 + rho * (1 - 2 * a.cdf(x)) * (1 - 2 * b.cdf(y)))


def bivariate_cdf(x, y, theta1, theta2, rho):
    a, b = xg_law(theta1), xg_law(theta2)
    u, v = a.cdf(x), b.cdf(y)
    return u * v * (1 + rho * (1 - u) * (1 - v))


def bivariate_rvs(size, theta1, theta2, rho, random_state=None):
    rng = np.random.default_rng(random_state)
    u, t = rng.random(size), rng.random(size)
    a = rho * (1 - 2 * u)
    v = 2 * t / (1 + a + np.sqrt((1 + a) ** 2 - 4 * a * t))
    return xg_law(theta1).ppf(u), xg_law(theta2).ppf(v)
