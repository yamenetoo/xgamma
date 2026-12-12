# Derived, compound and other laws

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## Equilibrium xgamma { #xgamma_equilibrium }

`xg.xgamma_equilibrium`

The stationary law of the residual life in a renewal process.

**Construction:**

\[
g(x)=S(x)/E[X]
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.66721/99jshb97](https://doi.org/10.66721/99jshb97)
- **Package note:** density S(x)/mean

**Usage:**

```python
import xgamma as xg

xg.xgamma_equilibrium.pdf(0.5, theta=1.3)   # 0.498933
xg.xgamma_equilibrium.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.413242 |
| median | 0.975275 |
| Q3 (75%) | 1.85942 |
| density at the median | 0.371955 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_equilibrium.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Double weighted xgamma { #xgamma_doubleweighted }

`xg.xgamma_doubleweighted`

A doubly weighted density, computed by numerical quadrature.

**Construction:**

\[
g(x)\propto x f(x)F(cx)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `c` | shape c | 2.1 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Source:** [10.2478/bile-2026-0005](https://doi.org/10.2478/bile-2026-0005)
- **Package note:** density proportional to x f(x) F(cx)

**Usage:**

```python
import xgamma as xg

xg.xgamma_doubleweighted.pdf(0.5, theta=1.3, c=2.1)   # 0.0843749
xg.xgamma_doubleweighted.rvs(theta=1.3, c=2.1, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.66939 |
| median | 2.54506 |
| Q3 (75%) | 3.65818 |
| density at the median | 0.27155 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_doubleweighted.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Sum of xgamma variables { #xgamma_sum }

`xg.xgamma_sum`

An exact gamma mixture; for total time of n independent stages.

**Construction:**

\[
Z=X_1+\dots+X_n
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `n` | number of summands | 3 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Package note:** sum of n i.i.d. xgamma (exact gamma mixture)

**Usage:**

```python
import xgamma as xg

xg.xgamma_sum.pdf(0.5, theta=1.3, n=3)   # 0.028014
xg.xgamma_sum.rvs(theta=1.3, n=3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 2.64323 |
| median | 3.99495 |
| Q3 (75%) | 5.63573 |
| density at the median | 0.179603 |
| mean | 4.31438 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_sum.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Ratio of xgamma variables { #xgamma_ratio }

`xg.xgamma_ratio`

For independent X and Y with rates θ and θ₂.

**Construction:**

\[
Z=X/Y
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `theta2` | rate of the denominator | 0.8 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Source:** [arXiv:2402.14377](https://arxiv.org/abs/2402.14377)
- **Package note:** X/Y

**Usage:**

```python
import xgamma as xg

xg.xgamma_ratio.pdf(0.5, theta=1.3, theta2=0.8)   # 0.542982
xg.xgamma_ratio.rvs(theta=1.3, theta2=0.8, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.182879 |
| median | 0.521023 |
| Q3 (75%) | 1.43727 |
| density at the median | 0.522255 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_ratio.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Wrapped xgamma { #xgamma_wrapped }

`xg.xgamma_wrapped`

A circular law for angles in [0, 2π).

**Construction:**

\[
g(\phi)=\sum_{k\ge0}f(\phi+2\pi k)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \((0,\ 2\pi)\)
- **Status:** built from the definition, paper not compared
- **Source:** [arXiv:1903.00177](https://arxiv.org/abs/1903.00177)
- **Package note:** angles in [0, 2*pi)

**Usage:**

```python
import xgamma as xg

xg.xgamma_wrapped.pdf(0.5, theta=1.3)   # 0.449289
xg.xgamma_wrapped.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.425046 |
| median | 1.07104 |
| Q3 (75%) | 2.06527 |
| density at the median | 0.320602 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_wrapped.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Geometric compound (min) { #xgamma2_geometric_min }

`xg.xgamma2_geometric_min`

The minimum of a geometric number of two-parameter variables.

**Construction:**

\[
Z=\min(X_1,\dots,X_N),\ P(N=n)=(1-p)p^{n-1}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `p` | geometric probability | 0.4 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Source:** [10.2298/fil1916291s](https://doi.org/10.2298/fil1916291s)
- **Package note:** min of a geometric number of terms

**Usage:**

```python
import xgamma as xg

xg.xgamma2_geometric_min.pdf(0.5, theta=1.3, alpha=1.7, p=0.4)   # 0.474005
xg.xgamma2_geometric_min.rvs(theta=1.3, alpha=1.7, p=0.4, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.354717 |
| median | 0.934913 |
| Q3 (75%) | 1.86679 |
| density at the median | 0.350353 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_geometric_min.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Poisson compound (min) { #xgamma2_zpoisson_min }

`xg.xgamma2_zpoisson_min`

The minimum of a zero-truncated Poisson number of variables.

**Construction:**

\[
Z=\min(X_1,\dots,X_N),\ N\sim\text{zero-truncated Poisson}(\lambda)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Package note:** min of a zero-truncated Poisson number of terms

**Usage:**

```python
import xgamma as xg

xg.xgamma2_zpoisson_min.pdf(0.5, theta=1.3, alpha=1.7, lam=0.7)   # 0.446412
xg.xgamma2_zpoisson_min.rvs(theta=1.3, alpha=1.7, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.418891 |
| median | 1.05617 |
| Q3 (75%) | 2.01443 |
| density at the median | 0.331535 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_zpoisson_min.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Geometric compound (max) { #xgamma2_geometric_max }

`xg.xgamma2_geometric_max`

The maximum of a geometric number of two-parameter variables.

**Construction:**

\[
Z=\max(X_1,\dots,X_N),\ P(N=n)=(1-p)p^{n-1}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `p` | geometric probability | 0.4 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Source:** [10.2298/fil1916291s](https://doi.org/10.2298/fil1916291s)
- **Package note:** max of a geometric number of terms

**Usage:**

```python
import xgamma as xg

xg.xgamma2_geometric_max.pdf(0.5, theta=1.3, alpha=1.7, p=0.4)   # 0.271507
xg.xgamma2_geometric_max.rvs(theta=1.3, alpha=1.7, p=0.4, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.880912 |
| median | 1.79398 |
| Q3 (75%) | 2.88854 |
| density at the median | 0.2658 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_geometric_max.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Poisson compound (max) { #xgamma2_zpoisson_max }

`xg.xgamma2_zpoisson_max`

The maximum of a zero-truncated Poisson number of variables.

**Construction:**

\[
Z=\max(X_1,\dots,X_N),\ N\sim\text{zero-truncated Poisson}(\lambda)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Package note:** max of a zero-truncated Poisson number of terms

**Usage:**

```python
import xgamma as xg

xg.xgamma2_zpoisson_max.pdf(0.5, theta=1.3, alpha=1.7, lam=0.7)   # 0.302986
xg.xgamma2_zpoisson_max.rvs(theta=1.3, alpha=1.7, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.778806 |
| median | 1.64149 |
| Q3 (75%) | 2.71032 |
| density at the median | 0.275964 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma2_zpoisson_max.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Additive xgamma and Burr XII { #xgamma_additive_burr12 }

`xg.xgamma_additive_burr12`

Two competing failure causes: the hazards add.

**Construction:**

\[
S(x)=S_{XG}(x)\,S_{Burr}(x)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `c` | shape c | 2.1 |
| `k` | baseline shape | 1.7 |
| `s` | baseline scale | 1.2 |

- **Support:** \((0,\ \infty)\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.3390/sym16060659](https://doi.org/10.3390/sym16060659)
- **Package note:** S = S_xgamma * S_BurrXII

**Usage:**

```python
import xgamma as xg

xg.xgamma_additive_burr12.pdf(0.5, theta=1.3, c=2.1, k=1.7, s=1.2)   # 0.89399
xg.xgamma_additive_burr12.rvs(theta=1.3, c=2.1, k=1.7, s=1.2, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.293726 |
| median | 0.566819 |
| Q3 (75%) | 0.932632 |
| density at the median | 0.848814 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_additive_burr12.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Lindley-quasi xgamma { #xgamma_lindleyquasi }

`xg.xgamma_lindleyquasi`

Accepted only where the expression is non-negative.

**Construction:**

\[
f(x)=\frac{\theta e^{-\theta x}}{(\lambda+\theta)^2}\left[(\lambda+\theta)\left(\lambda+\frac{\theta^2x^2}{2}\right)+\theta(\theta-1)(1+\lambda x)\right]
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Source:** [10.55810/2313-0083.1088](https://doi.org/10.55810/2313-0083.1088)
- **Package note:** formula read by machine extraction from the Poisson paper (eq. 2)

**Usage:**

```python
import xgamma as xg

xg.xgamma_lindleyquasi.pdf(0.5, theta=1.3, lam=0.7)   # 0.398543
xg.xgamma_lindleyquasi.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 0.537112 |
| median | 1.26212 |
| Q3 (75%) | 2.27728 |
| density at the median | 0.304058 |
| mean | 1.57885 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_lindleyquasi.png)

*Density and hazard for three values of θ; other parameters at the example values.*

## Weighted Lindley-quasi xgamma { #xgamma_lindleyquasi_weighted }

`xg.xgamma_lindleyquasi_weighted`

The Lindley-quasi law with weight x^r.

**Construction:**

\[
g(x)\propto x^{r}f_{LQ}(x)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |
| `r` | order of the weight | 1.5 |

- **Support:** \((0,\ \infty)\)
- **Status:** assumed: verify before citing
- **Source:** [10.2478/jamsi-2021-0001](https://doi.org/10.2478/jamsi-2021-0001)
- **Package note:** generalised Lindley-quasi taken as weight x**r

**Usage:**

```python
import xgamma as xg

xg.xgamma_lindleyquasi_weighted.pdf(0.5, theta=1.3, lam=0.7, r=1.5)   # 0.056796
xg.xgamma_lindleyquasi_weighted.rvs(theta=1.3, lam=0.7, r=1.5, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| Q1 (25%) | 1.95691 |
| median | 2.92793 |
| Q3 (75%) | 4.12324 |
| density at the median | 0.249156 |
| mean | 3.17616 |

![Density and hazard for three values of θ; other parameters at the example values](../img/xgamma_lindleyquasi_weighted.png)

*Density and hazard for three values of θ; other parameters at the example values.*
