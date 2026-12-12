# Estimation and goodness of fit

## Fitting

```python
result = xg.xgamma2.fit_data(data)              # same as xg.fit(xg.xgamma2, data)
result.params      # dict of estimates
result.stderr      # standard errors (MLE only)
result.loglik, result.aic, result.aicc, result.bic
result.warnings    # boundary estimates, weak identifiability
result.summary()
```

## Methods

Let \(x_{(1)}\le\dots\le x_{(n)}\) be the ordered sample and \(u_i=F(x_{(i)})\).

| `method` | Criterion that is minimised |
|---|---|
| `mle` | \(-\sum\log f(x_i)\) |
| `mom` | squared relative distance between model and sample moments |
| `lse` | \(\sum (u_i-\frac{i}{n+1})^2\) |
| `wlse` | the same, weighted by \(\frac{(n+1)^2(n+2)}{i(n-i+1)}\) |
| `cvm` | Cramér-von Mises statistic |
| `ad` | Anderson-Darling statistic |
| `mps` | \(-\sum\log\) of the spacings \(u_i-u_{i-1}\) |

Count distributions accept `mle` and `mom`.

## Fixing parameters and starting values

```python
xg.fit(xg.xgamma2, data, fixed={"alpha": 1.0})
xg.fit(xg.xgamma2, data, start={"theta": 2.0, "alpha": 0.5})
```

`lower`, `upper` (truncation) and `n` (number of summands) are treated as known; give them in `fixed`.

## Censored data

Censoring is supported by maximum likelihood.

```python
xg.fit(xg.xgamma, time, right=is_right_censored)     # boolean mask
xg.fit(xg.xgamma, time, left=is_left_censored)
xg.fit(xg.xgamma, interval=(lower, upper))           # interval censored
```

The likelihood is \(\prod f(x_i)\prod S(c_j)\prod F(l_k)\prod [F(b_m)-F(a_m)]\).

In a simulation with 500 Xgamma(1) lifetimes, 139 of them right censored, the estimate was 1.041
(standard error 0.038).

## Goodness of fit

```python
result.gof()                          # KS, CvM, AD
result.gof(bootstrap=200, seed=1)     # adds p_KS, p_CvM, p_AD
```

The p-values use a **parametric bootstrap**: parameters are re-estimated in every replicate. Tables for a
fully specified law do not apply when parameters were estimated from the same data. These statistics need
complete continuous data.

## Comparing models

```python
for r in xg.compare(data, [xg.xgamma, xg.xgamma2, xg.xg_weibull]):
    print(r.dist.name, r.aic, r.bic)
```

Results are sorted by AIC. Compare only models fitted to the same data on the same scale. A lower AIC says
a model is better than the others tried, not that it is adequate; check `gof` as well.
