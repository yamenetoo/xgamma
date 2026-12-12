# Transforms and unit-interval laws

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## Power xgamma { #xgamma_power }

`xg.xgamma_power`

A power transform that changes the shape of the hazard and the weight of the tail.

**Construction:**

\[
Y=X^{1/c},\quad F_Y(y)=F(y^{c})
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `power` | power exponent | 1.8 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_power.pdf(0.5, theta=1.3, power=1.8)   # 0.551
xg.xgamma_power.rvs(theta=1.3, power=1.8, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.625002 |
| median | 1.04503 |
| Q3 (75%) | 1.50646 |
| density at the median | 0.590877 |
| mean | 1.09875 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_power.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Power two-parameter xgamma { #xgamma2_power }

`xg.xgamma2_power`

Power transform of the two-parameter law (power quasi xgamma).

**Construction:**

\[
Y=X_2^{1/c}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `power` | power exponent | 1.8 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1016/j.heliyon.2025.e41976](https://doi.org/10.1016/j.heliyon.2025.e41976)
- **Package note:** power quasi xgamma

**Usage:**

```python
import xgamma as xg

xg.xgamma2_power.pdf(0.5, theta=1.3, alpha=1.7, power=1.8)   # 0.437478
xg.xgamma2_power.rvs(theta=1.3, alpha=1.7, power=1.8, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.733585 |
| median | 1.1744 |
| Q3 (75%) | 1.61418 |
| density at the median | 0.603613 |
| mean | 1.19887 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_power.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Inverse xgamma { #xgamma_inverse }

`xg.xgamma_inverse`

A heavy-tailed law; its mean does not exist.

**Construction:**

\[
Y=1/X,\quad F_Y(y)=S(1/y)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source
- **Source:** [10.1007/s40745-019-00211-w](https://doi.org/10.1007/s40745-019-00211-w)

**Usage:**

```python
import xgamma as xg

xg.xgamma_inverse.pdf(0.5, theta=1.3)   # 0.785879
xg.xgamma_inverse.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.478275 |
| median | 0.923784 |
| Q3 (75%) | 2.33031 |
| density at the median | 0.371349 |
| mean | does not exist (infinite) |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_inverse.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Generalised inverse xgamma { #xgamma_geninverse }

`xg.xgamma_geninverse`

Inverse law with a power parameter; the moment of order m exists only for m < c.

**Construction:**

\[
Y=X^{-1/c},\quad F_Y(y)=S(y^{-c})
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `power` | power exponent | 1.8 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_geninverse.pdf(0.5, theta=1.3, power=1.8)   # 0.884751
xg.xgamma_geninverse.rvs(theta=1.3, power=1.8, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.663809 |
| median | 0.956913 |
| Q3 (75%) | 1.59999 |
| density at the median | 0.645286 |
| mean | 1.62494 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_geninverse.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Log-xgamma { #xgamma_log }

`xg.xgamma_log`

A law on (0, 1) for proportions and rates.

**Construction:**

\[
Y=e^{-X},\quad F_Y(y)=S(-\ln y)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ 1)\)
- **Status:** checked against a source
- **Package note:** Y=exp(-X)

**Usage:**

```python
import xgamma as xg

xg.xgamma_log.pdf(0.5, theta=1.3)   # 0.783215
xg.xgamma_log.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.123582 |
| median | 0.338746 |
| Q3 (75%) | 0.651077 |
| density at the median | 0.93551 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_log.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Two-parameter log-xgamma { #xgamma2_log }

`xg.xgamma2_log`

The (0, 1) version of the two-parameter law.

**Construction:**

\[
Y=e^{-X_2}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |

- **Support:** \((0,\ 1)\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1155/jom/2556529](https://doi.org/10.1155/jom/2556529)

**Usage:**

```python
import xgamma as xg

xg.xgamma2_log.pdf(0.5, theta=1.3, alpha=1.7)   # 0.700492
xg.xgamma2_log.rvs(theta=1.3, alpha=1.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.0937015 |
| median | 0.263008 |
| Q3 (75%) | 0.564087 |
| density at the median | 1.12115 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_log.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Unit xgamma { #xgamma_unit }

`xg.xgamma_unit`

A one-parameter law on (0, 1). It equals the odds XG-G member with a uniform baseline.

**Construction:**

\[
Y=\frac{X}{1+X},\quad F_Y(y)=F\!\left(\frac{y}{1-y}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ 1)\)
- **Status:** checked against a source
- **Source:** [10.53560/ppasa(59-1)636](https://doi.org/10.53560/ppasa%2859-1%29636)
- **Package note:** Y=X/(1+X); equals odds XG-uniform

**Usage:**

```python
import xgamma as xg

xg.xgamma_unit.pdf(0.5, theta=1.3)   # 1.32166
xg.xgamma_unit.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.300273 |
| median | 0.519809 |
| Q3 (75%) | 0.676464 |
| density at the median | 1.37434 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_unit.png)

*Density and hazard for three values of θ; other parameters at the example values.*
