# Generated distributions

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## Exponentiated xgamma { #xgamma_exponentiated }

`xg.xgamma_exponentiated`

The law of the maximum when a is a whole number.

**Construction:**

\[
G=F^{a}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `expo` | exponent | 2.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** checked against a source

**Usage:**

```python
import xgamma as xg

xg.xgamma_exponentiated.pdf(0.5, theta=1.3, expo=2.3)   # 0.198269
xg.xgamma_exponentiated.rvs(theta=1.3, expo=2.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.23763 |
| median | 2.03699 |
| Q3 (75%) | 3.03905 |
| density at the median | 0.298914 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_exponentiated.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Exponentiated generalised xgamma { #xgamma_expgeneralized }

`xg.xgamma_expgeneralized`

Two shape parameters act on the two tails.

**Construction:**

\[
G=(1-S^{a})^{b}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `a` | shape a | 1.6 |
| `b` | shape b | 1.4 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_expgeneralized.pdf(0.5, theta=1.3, a=1.6, b=1.4)   # 0.574104
xg.xgamma_expgeneralized.rvs(theta=1.3, a=1.6, b=1.4, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.433236 |
| median | 0.914462 |
| Q3 (75%) | 1.62555 |
| density at the median | 0.446156 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_expgeneralized.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Marshall-Olkin xgamma { #xgamma_mo }

`xg.xgamma_mo`

Adds a tilt parameter t (`tilt`).

**Construction:**

\[
G=\frac{F}{F+tS}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `tilt` | tilt | 0.6 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_mo.pdf(0.5, theta=1.3, tilt=0.6)   # 0.526316
xg.xgamma_mo.rvs(theta=1.3, tilt=0.6, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.264366 |
| median | 0.723884 |
| Q3 (75%) | 1.59293 |
| density at the median | 0.410012 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_mo.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Half-logistic xgamma { #xgamma_halflogistic }

`xg.xgamma_halflogistic`

Type I half-logistic generator.

**Construction:**

\[
G=\frac{1-S^{\lambda}}{1+S^{\lambda}}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Package note:** type I half-logistic-G

**Usage:**

```python
import xgamma as xg

xg.xgamma_halflogistic.pdf(0.5, theta=1.3, lam=0.7)   # 0.214605
xg.xgamma_halflogistic.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.14003 |
| median | 2.33224 |
| Q3 (75%) | 3.7716 |
| density at the median | 0.202665 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_halflogistic.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Half-logistic Marshall-Olkin xgamma { #xgamma_halflogistic_mo }

`xg.xgamma_halflogistic_mo`

Two generators in sequence.

**Construction:**

\[
G=\mathrm{HL}_{\lambda}(\mathrm{MO}_{t}(F))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |
| `tilt` | tilt | 0.6 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing

**Usage:**

```python
import xgamma as xg

xg.xgamma_halflogistic_mo.pdf(0.5, theta=1.3, lam=0.7, tilt=0.6)   # 0.295758
xg.xgamma_halflogistic_mo.rvs(theta=1.3, lam=0.7, tilt=0.6, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.7687 |
| median | 1.81984 |
| Q3 (75%) | 3.23755 |
| density at the median | 0.213376 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_halflogistic_mo.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Transmuted xgamma { #xgamma_transmuted }

`xg.xgamma_transmuted`

A quadratic rank transmutation.

**Construction:**

\[
G=(1+\lambda)F-\lambda F^{2},\ |\lambda|\le1
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_transmuted.pdf(0.5, theta=1.3, lam=0.7)   # 0.581726
xg.xgamma_transmuted.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.247205 |
| median | 0.641174 |
| Q3 (75%) | 1.35011 |
| density at the median | 0.493864 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_transmuted.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Transmuted inverse xgamma { #xgamma_inverse_transmuted }

`xg.xgamma_inverse_transmuted`

The transmutation applied to the inverse law.

**Construction:**

\[
G=(1+\lambda)F_{inv}-\lambda F_{inv}^{2}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_inverse_transmuted.pdf(0.5, theta=1.3, lam=0.7)   # 1.04181
xg.xgamma_inverse_transmuted.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.372161 |
| median | 0.604595 |
| Q3 (75%) | 1.18098 |
| density at the median | 0.793906 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_inverse_transmuted.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Alpha power xgamma { #xgamma_alphapower }

`xg.xgamma_alphapower`

a = 1 gives the baseline.

**Construction:**

\[
G=\frac{a^{F}-1}{a-1}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `a` | shape a | 1.6 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_alphapower.pdf(0.5, theta=1.3, a=1.6)   # 0.398904
xg.xgamma_alphapower.rvs(theta=1.3, a=1.6, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.533813 |
| median | 1.27515 |
| Q3 (75%) | 2.32426 |
| density at the median | 0.293318 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_alphapower.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odd log-logistic xgamma { #xgamma_oddloglogistic }

`xg.xgamma_oddloglogistic`

Can produce bimodal densities for small a.

**Construction:**

\[
G=\frac{F^{a}}{F^{a}+S^{a}}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `a` | shape a | 1.6 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xgamma_oddloglogistic.pdf(0.5, theta=1.3, a=1.6)   # 0.527834
xg.xgamma_oddloglogistic.rvs(theta=1.3, a=1.6, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.622487 |
| median | 1.0825 |
| Q3 (75%) | 1.68627 |
| density at the median | 0.50704 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_oddloglogistic.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Truncated xgamma { #xgamma_truncated }

`xg.xgamma_truncated`

Restricted to (L, U). The limits are known constants when fitting.

**Construction:**

\[
G=\frac{F-F(L)}{F(U)-F(L)}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lower` | lower limit | 0.3 |
| `upper` | upper limit | 4.0 |

- **Support:** \((0.3,\ 4)\ (L,U)\)
- **Status:** built from the definition, paper not compared
- **Package note:** lower and upper are fixed when fitting

**Usage:**

```python
import xgamma as xg

xg.xgamma_truncated.pdf(1.0, theta=1.3, lower=0.3, upper=4.0)   # 0.432575
xg.xgamma_truncated.rvs(theta=1.3, lower=0.3, upper=4.0, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.728336 |
| median | 1.30822 |
| Q3 (75%) | 2.1378 |
| density at the median | 0.370975 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_truncated.png)

*Density and hazard for three values of θ; other parameters at the example values.*
