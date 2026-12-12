# Generators

A generator turns a baseline law \(G\) into a new law.

## Generators on an Xgamma baseline

| Construction | New distribution function | Name |
|---|---|---|
| exponentiated | \(F^a\) | `xgamma_exponentiated` |
| exponentiated generalised | \((1-S^a)^b\) | `xgamma_expgeneralized` |
| Marshall-Olkin | \(F/(F+aS)\) | `xgamma_mo` |
| half-logistic | \((1-S^\lambda)/(1+S^\lambda)\) | `xgamma_halflogistic` |
| transmuted | \((1+\lambda)F-\lambda F^2\) | `xgamma_transmuted` |
| alpha power | \((a^F-1)/(a-1)\) | `xgamma_alphapower` |
| odd log-logistic | \(F^a/(F^a+S^a)\) | `xgamma_oddloglogistic` |
| truncation | \((F-F(L))/(F(U)-F(L))\) | `xgamma_truncated` |

## Xgamma as a generator

**XG-G** feeds the cumulative hazard of the baseline into the Xgamma distribution function:

\[
F(x)=F_{XG}\big(-\log(1-G(x));\theta\big).
\]

**Odds XG-G** feeds the odds:

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)};\theta\right).
\]

Ready members are listed under [XG-G families](reference/families.md). For **any** frozen SciPy law:

```python
import scipy.stats as st

law = xg.xg_g(st.gamma(2.0), theta=1.2)
law.pdf(1.0)      # 0.239254
law.cdf(1.0)      # 0.170897
law.ppf(0.5)      # 2.451533

other = xg.odds_xg_g(st.beta(2, 3), theta=0.8)
```

These objects offer `pdf`, `cdf`, `sf`, `ppf`; to sample, pass uniform numbers to `ppf`.

## Bivariate Xgamma

A Farlie-Gumbel-Morgenstern copula joins two Xgamma margins, with \(-1\le\rho\le1\):

```python
xg.bivariate_pdf(x, y, theta1, theta2, rho)
xg.bivariate_cdf(x, y, theta1, theta2, rho)
x, y = xg.bivariate_rvs(1000, 1.0, 2.0, 0.5, random_state=3)
```

The FGM family can express only weak dependence.
