# XG-G and odds XG-G families

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## XG-exponential { #xg_exponential }

`xg.xg_exponential`

XG-G member with a exponential baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `rate` | baseline rate | 0.9 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Package note:** identical to xgamma2(theta*rate, alpha=rate)

**Usage:**

```python
import xgamma as xg

xg.xg_exponential.pdf(0.5, theta=1.3, rate=0.9)   # 0.416909
xg.xg_exponential.rvs(theta=1.3, rate=0.9, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.476809 |
| median | 1.20278 |
| Q3 (75%) | 2.32317 |
| density at the median | 0.28521 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_exponential.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-Weibull { #xg_weibull }

`xg.xg_weibull`

XG-G member with a Weibull baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Package note:** identical to power xgamma2

**Usage:**

```python
import xgamma as xg

xg.xg_weibull.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.434485
xg.xg_weibull.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.729551 |
| median | 1.25729 |
| Q3 (75%) | 1.85185 |
| density at the median | 0.463839 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_weibull.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-Lindley { #xg_lindley }

`xg.xg_lindley`

XG-G member with a Lindley baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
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

xg.xg_lindley.pdf(0.5, theta=1.3, lam=0.7)   # 0.216871
xg.xg_lindley.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.17796 |
| median | 2.5807 |
| Q3 (75%) | 4.48056 |
| density at the median | 0.158567 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_lindley.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-Burr XII { #xg_burr12 }

`xg.xg_burr12`

XG-G member with a Burr XII baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `c` | shape c | 2.1 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xg_burr12.pdf(0.5, theta=1.3, c=2.1, k=1.7, s=1.2)   # 0.540825
xg.xg_burr12.rvs(theta=1.3, c=2.1, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.662424 |
| median | 1.13544 |
| Q3 (75%) | 1.82822 |
| density at the median | 0.469296 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_burr12.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-normal { #xg_normal }

`xg.xg_normal`

XG-G member with a normal baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `mu` | baseline mean | 0.4 |
| `sigma` | baseline standard deviation | 1.1 |

- **Support:** \((-\infty,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xg_normal.pdf(0.5, theta=1.3, mu=0.4, sigma=1.1)   # 0.291626
xg.xg_normal.rvs(theta=1.3, mu=0.4, sigma=1.1, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | -0.0270513 |
| median | 0.857476 |
| Q3 (75%) | 1.67299 |
| density at the median | 0.311177 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_normal.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-Lomax { #xg_lomax }

`xg.xg_lomax`

XG-G member with a Lomax baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.xg_lomax.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.417848
xg.xg_lomax.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.344577 |
| median | 1.06843 |
| Q3 (75%) | 2.90511 |
| density at the median | 0.23749 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_lomax.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## XG-Fréchet { #xg_frechet }

`xg.xg_frechet`

XG-G member with a Fréchet baseline.

**Construction:**

\[
F(x)=F_{XG}(-\log(1-G(x)))
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Package note:** also called inverse Weibull

**Usage:**

```python
import xgamma as xg

xg.xg_frechet.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.131446
xg.xg_frechet.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.16416 |
| median | 2.01703 |
| Q3 (75%) | 3.95058 |
| density at the median | 0.215652 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_frechet.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-exponential { #oxg_exponential }

`xg.oxg_exponential`

Odds XG-G member with a exponential baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `rate` | baseline rate | 0.9 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_exponential.pdf(0.5, theta=1.3, rate=0.9)   # 0.599428
xg.oxg_exponential.rvs(theta=1.3, rate=0.9, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.396738 |
| median | 0.815079 |
| Q3 (75%) | 1.25383 |
| density at the median | 0.593952 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_exponential.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-Weibull { #oxg_weibull }

`xg.oxg_weibull`

Odds XG-G member with a Weibull baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_weibull.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.529751
xg.oxg_weibull.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.654773 |
| median | 1.00007 |
| Q3 (75%) | 1.2884 |
| density at the median | 0.822944 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_weibull.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-Burr XII { #oxg_burr12 }

`xg.oxg_burr12`

Odds XG-G member with a Burr XII baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `c` | shape c | 2.1 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_burr12.pdf(0.5, theta=1.3, c=2.1, k=1.7, s=1.2)   # 0.672408
xg.oxg_burr12.rvs(theta=1.3, c=2.1, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.600571 |
| median | 0.894521 |
| Q3 (75%) | 1.16642 |
| density at the median | 0.923086 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_burr12.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-normal { #oxg_normal }

`xg.oxg_normal`

Odds XG-G member with a normal baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `mu` | baseline mean | 0.4 |
| `sigma` | baseline standard deviation | 1.1 |

- **Support:** \((-\infty,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_normal.pdf(0.5, theta=1.3, mu=0.4, sigma=1.1)   # 0.512952
xg.oxg_normal.rvs(theta=1.3, mu=0.4, sigma=1.1, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | -0.175978 |
| median | 0.454641 |
| Q3 (75%) | 0.903618 |
| density at the median | 0.497824 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_normal.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-Lindley { #oxg_lindley }

`xg.oxg_lindley`

Odds XG-G member with a Lindley baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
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

xg.oxg_lindley.pdf(0.5, theta=1.3, lam=0.7)   # 0.25137
xg.oxg_lindley.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.00466 |
| median | 1.86047 |
| Q3 (75%) | 2.67219 |
| density at the median | 0.308094 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_lindley.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-Lomax { #oxg_lomax }

`xg.oxg_lomax`

Odds XG-G member with a Lomax baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_lomax.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.661905
xg.oxg_lomax.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.28047 |
| median | 0.647501 |
| Q3 (75%) | 1.13057 |
| density at the median | 0.607257 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_lomax.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Odds XG-Fréchet { #oxg_frechet }

`xg.oxg_frechet`

Odds XG-G member with a Fréchet baseline.

**Construction:**

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared

**Usage:**

```python
import xgamma as xg

xg.oxg_frechet.pdf(0.5, theta=1.3, k=1.7, s=1.2)   # 0.13302
xg.oxg_frechet.rvs(theta=1.3, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.07635 |
| median | 1.5401 |
| Q3 (75%) | 2.08525 |
| density at the median | 0.515953 |

![Density and hazard for three values of θ; other parameters at the example values](../img/oxg_frechet.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Right-truncated XG-Weibull { #xg_weibull_truncated }

`xg.xg_weibull_truncated`

For studies that cannot observe beyond U.

**Construction:**

\[
G(x)=F(x)/F(U),\quad x<U
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |
| `upper` | upper limit | 4.0 |

- **Support:** \((0,\ 4)\ (L,U)\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1063/5.0161683](https://doi.org/10.1063/5.0161683)
- **Package note:** right-truncated XG-G member

**Usage:**

```python
import xgamma as xg

xg.xg_weibull_truncated.pdf(1.0, theta=1.3, k=1.7, s=1.2, upper=4.0)   # 0.477123
xg.xg_weibull_truncated.rvs(theta=1.3, k=1.7, s=1.2, upper=4.0, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.728933 |
| median | 1.25603 |
| Q3 (75%) | 1.84941 |
| density at the median | 0.464483 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xg_weibull_truncated.png)

*Density and hazard for three values of θ; other parameters at the example values.*
