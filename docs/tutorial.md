# Tutorial: a proportion data set

We model 20 monthly capacity proportions of the Shasta reservoir, a data set used in the unit Xgamma
literature.

## 1. Load the data

```python
import numpy as np
import xgamma as xg

data = np.array([0.338936, 0.431915, 0.759932, 0.724626, 0.757583, 0.811556, 0.785339,
                 0.783660, 0.815627, 0.847413, 0.768007, 0.843485, 0.787408, 0.849868,
                 0.695970, 0.842316, 0.828689, 0.580194, 0.430681, 0.742563])
```

All values lie in (0, 1), so we use unit-interval laws.

## 2. Fit

```python
r = xg.xgamma_unit.fit_data(data)
print(r)
```

```text
xgamma_unit  method=mle  n=20  logL=14.0239  AIC=-26.0478  BIC=-25.0520
  theta    0.68098  (se 0.0985)
```

## 3. Compare

```python
xg.compare(data, [xg.xgamma_unit, xg.xgamma_log, xg.xgamma2_log])
```

| Model | log-likelihood | AIC | BIC |
|---|---|---|---|
| `xgamma_unit` | 14.024 | -26.048 | -25.052 |
| `xgamma_log` | 7.178 | -12.355 | -11.359 |
| `xgamma2_log` | 7.810 | -11.620 | -9.628 |

The two-parameter log model reports that `alpha` is on the boundary of its domain: it has collapsed, and
its second parameter should not be interpreted.

## 4. Check the best model

```python
r.gof(bootstrap=200, seed=1)
```

| Statistic | Value | Bootstrap p-value |
|---|---|---|
| Kolmogorov-Smirnov | 0.247 | 0.040 |
| Cramér-von Mises | 0.305 | 0.015 |
| Anderson-Darling | 1.622 | 0.030 |

**All three p-values are below 0.05.** The best model by AIC is still rejected for these data. Choosing by
information criteria alone would have hidden this.

## 5. Sensitivity to the method

| `method` | `mle` | `mom` | `lse` | `wlse` | `cvm` | `ad` | `mps` |
|---|---|---|---|---|---|---|---|
| estimate of \(\theta\) | 0.681 | 0.507 | 0.596 | 0.634 | 0.599 | 0.607 | 0.664 |

Large differences between methods are another sign that the model does not describe the data well.
