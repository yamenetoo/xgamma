# Getting started

## Installation

```bash
pip install xgamma
```

Requirements: Python 3.10 or later, NumPy 1.23 or later, SciPy 1.11 or later. To run the tests install
`xgamma[test]`; to build this documentation install `xgamma[docs]`.

Until the first release is on PyPI, install from the source folder with `pip install .`

## First steps

Every distribution works like a `scipy.stats` distribution. The first argument is the point, the rest are
the parameters.

```python
import xgamma as xg

xg.xgamma.pdf(1.0, 1.5)    # 0.351430
xg.xgamma.cdf(1.0, 1.5)    # 0.542583
xg.xgamma.ppf(0.5, 1.5)    # 0.883356  (the median)
xg.xgamma.mean(1.5)        # 1.2
xg.xgamma.var(1.5)         # 1.226667
xg.xgamma.rvs(1.5, size=5, random_state=1)
```

## Arrays and frozen distributions

Points and parameters broadcast like NumPy arrays. Calling a distribution with its parameters "freezes" it.

```python
xg.xgamma.cdf(1.0, [0.5, 1.0, 2.0])   # three values of theta
d = xg.xgamma2(1.5, 2.0)              # theta = 1.5, alpha = 2
d.mean(), d.sf(3.0), d.interval(0.9)
```

## Invalid parameters

As in SciPy, a parameter outside its domain gives `nan`:

```python
xg.xgamma.pdf(1.0, -1)     # nan
```

## Finding a distribution

```python
for item in xg.catalogue():
    print(item["name"], item["parameters"], item["group"], item["status"])
```

## Parameter names

| Name | Meaning |
|---|---|
| `theta` | rate parameter, present in every law |
| `alpha` | extra mixing parameter of the two-parameter law |
| `shape`, `mix` | gamma shape and mixing weight of the master law |
| `r` | order of the weight \(x^r\) |
| `power` | power transform exponent |
| `tilt`, `lam`, `a`, `b`, `expo` | generator parameters |

Other published parameterisations map onto `xgamma2`:

```python
alpha = xg.alpha_from_quasi(eta, theta)          # quasi xgamma
alpha = xg.alpha_from_new_extended(b, theta)     # new extended xgamma
```
