# Core distributions

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## Xgamma { #xgamma }

`xg.xgamma`

The one-parameter parent of the family: an Exp(θ) and Gamma(3, θ) mixture. Use it first for positive lifetimes.

**Construction:**

\[
f(x)=\frac{\theta^2}{1+\theta}\left(1+\frac{\theta x^2}{2}\right)e^{-\theta x}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source
- **Source:** [10.22237/jmasm/1462077420](https://doi.org/10.22237/jmasm/1462077420)

**Usage:**

```python
import xgamma as xg

xg.xgamma.pdf(0.5, theta=1.3)   # 0.445924
xg.xgamma.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.429128 |
| median | 1.0825 |
| Q3 (75%) | 2.09085 |
| density at the median | 0.3169 |
| mean | 1.43813 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Extended xgamma (master law) { #xgamma_ext }

`xg.xgamma_ext`

Three parameters: shape α, rate θ and mixing weight β (`mix`). The other core laws are special cases.

**Construction:**

\[
f=w\,\mathrm{Ga}(\alpha,\theta)+(1-w)\,\mathrm{Ga}(\alpha+2,\theta),\quad w=\frac{\theta}{\theta+\beta}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `shape` | gamma shape | 2.2 |
| `mix` | mixing weight β | 0.9 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source
- **Source:** [arXiv:1909.01103](https://arxiv.org/abs/1909.01103)
- **Package note:** 3-parameter master law

**Usage:**

```python
import xgamma as xg

xg.xgamma_ext.pdf(0.5, theta=1.3, shape=2.2, mix=0.9)   # 0.226071
xg.xgamma_ext.rvs(theta=1.3, shape=2.2, mix=0.9, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.16459 |
| median | 2.00771 |
| Q3 (75%) | 3.1475 |
| density at the median | 0.270712 |
| mean | 2.32168 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_ext.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Two-parameter xgamma { #xgamma2 }

`xg.xgamma2`

Adds a mixing parameter. The quasi and new-extended xgamma are the same law in other parameters.

**Construction:**

\[
f=w\,\mathrm{Ga}(\alpha,\theta)+(1-w)\,\mathrm{Ga}(\alpha+2,\theta),\quad \text{shape}=1,\ w=\frac{\theta}{\theta+\alpha}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source
- **Source:** [10.2991/jsta.2018.17.4.9](https://doi.org/10.2991/jsta.2018.17.4.9)
- **Package note:** also quasi and new-extended xgamma (see alpha_from_*)

**Usage:**

```python
import xgamma as xg

xg.xgamma2.pdf(0.5, theta=1.3, alpha=1.7)   # 0.375327
xg.xgamma2.rvs(theta=1.3, alpha=1.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.572546 |
| median | 1.33557 |
| Q3 (75%) | 2.36764 |
| density at the median | 0.294872 |
| mean | 1.64103 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Weighted xgamma { #xgamma_weighted }

`xg.xgamma_weighted`

Size-biased sampling with weight x^r, for data where large values are more likely to be recorded.

**Construction:**

\[
f_r(x)\propto x^r f(x)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `r` | order of the weight | 1.5 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source
- **Package note:** weight x**r

**Usage:**

```python
import xgamma as xg

xg.xgamma_weighted.pdf(0.5, theta=1.3, r=1.5)   # 0.0712453
xg.xgamma_weighted.rvs(theta=1.3, r=1.5, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.87618 |
| median | 2.85926 |
| Q3 (75%) | 4.06567 |
| density at the median | 0.246374 |
| mean | 3.10912 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_weighted.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Length-biased xgamma { #xgamma_lengthbiased }

`xg.xgamma_lengthbiased`

The weighted law with r = 1.

**Construction:**

\[
f_1(x)\propto x f(x)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source

**Usage:**

```python
import xgamma as xg

xg.xgamma_lengthbiased.pdf(0.5, theta=1.3)   # 0.155036
xg.xgamma_lengthbiased.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.42917 |
| median | 2.35281 |
| Q3 (75%) | 3.50417 |
| density at the median | 0.259526 |
| mean | 2.61181 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_lengthbiased.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Area-biased xgamma { #xgamma_areabiased }

`xg.xgamma_areabiased`

The weighted law with r = 2.

**Construction:**

\[
f_2(x)\propto x^2 f(x)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source

**Usage:**

```python
import xgamma as xg

xg.xgamma_areabiased.pdf(0.5, theta=1.3)   # 0.0296799
xg.xgamma_areabiased.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 2.28795 |
| median | 3.32469 |
| Q3 (75%) | 4.58513 |
| density at the median | 0.234892 |
| mean | 3.57218 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_areabiased.png)

*Density and hazard for three values of θ; other parameters at the example values.*
