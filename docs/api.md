# API

## Distribution objects

Continuous laws are `scipy.stats.rv_continuous` subclasses; count laws are `rv_discrete` subclasses.

| Method | Continuous | Counts |
|---|---|---|
| density or mass | `pdf`, `logpdf` | `pmf`, `logpmf` |
| distribution | `cdf`, `logcdf`, `sf`, `logsf` | same |
| quantiles | `ppf`, `isf`, `interval` | same |
| sampling | `rvs(..., size, random_state)` | same |
| summaries | `mean`, `var`, `std`, `moment`, `median` | same |
| fitting | `fit_data` | `fit_data` |

Use `fit_data` rather than SciPy's `fit`: it knows the parameter domains and keeps location and scale fixed.

Each object also carries `group`, `status`, `note`, `source` and `params_info`.

## Functions

| Function | Purpose |
|---|---|
| `fit(dist, data, method, right, left, interval, fixed, start, se)` | estimate parameters |
| `compare(data, dists, **kw)` | fit several laws, sorted by AIC |
| `catalogue()` | list every law with parameters and status |
| `xg_g(baseline, theta)` | XG-G law for a frozen SciPy baseline |
| `odds_xg_g(baseline, theta)` | odds XG-G law |
| `bivariate_pdf`, `bivariate_cdf`, `bivariate_rvs` | FGM bivariate Xgamma |
| `alpha_from_quasi(eta, theta)` | convert the quasi xgamma parameter |
| `alpha_from_new_extended(b, theta)` | convert the new extended parameter |

## FitResult

| Attribute | Content |
|---|---|
| `params`, `stderr` | dictionaries by parameter name |
| `loglik`, `aic`, `aicc`, `bic`, `n` | fit summaries |
| `method`, `converged`, `warnings` | diagnostics |
| `frozen()` | the fitted distribution |
| `gof(bootstrap=0, seed=None)` | KS, CvM, AD |
| `summary()` | readable report |

## Signatures

```python
xg.fit(dist, data=None, method='mle', right=None, left=None, interval=None, fixed=None, start=None, se=True)
xg.compare(data, dists, **kw)
xg.catalogue()
xg.xg_g(baseline, theta)
xg.odds_xg_g(baseline, theta)
xg.bivariate_pdf(x, y, theta1, theta2, rho)
xg.bivariate_cdf(x, y, theta1, theta2, rho)
xg.bivariate_rvs(size, theta1, theta2, rho, random_state=None)
xg.alpha_from_quasi(eta, th)
xg.alpha_from_new_extended(b, th)
```
