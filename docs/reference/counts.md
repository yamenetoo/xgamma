# Count distributions

Notation: \(F\), \(f\), \(S\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).

## Poisson-xgamma { #xgamma_poisson }

`xg.xgamma_poisson`

A Poisson mixture for overdispersed counts; a negative binomial mixture in closed form.

**Construction:**

\[
N\mid\Lambda\sim\mathrm{Poisson}(\Lambda),\ \Lambda\sim\text{xgamma}_2
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** checked against a source
- **Source:** [10.3233/mas-200484](https://doi.org/10.3233/mas-200484)
- **Package note:** Poisson mixed by xgamma2

**Usage:**

```python
import xgamma as xg

xg.xgamma_poisson.pmf(2, theta=1.3, alpha=1.7)   # 0.162357
xg.xgamma_poisson.rvs(theta=1.3, alpha=1.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.347251 |
| Q1 (25%) | 0 |
| median | 1 |
| Q3 (75%) | 3 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_poisson.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Zero-inflated Poisson-xgamma { #xgamma_poisson_zi }

`xg.xgamma_poisson_zi`

For data with more zeros than the mixture allows.

**Construction:**

\[
P(0)=\pi+(1-\pi)p_0,\quad P(k)=(1-\pi)p_k
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `pzero` | extra probability of zero | 0.25 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1007/s11227-026-08763-4](https://doi.org/10.1007/s11227-026-08763-4)
- **Package note:** zero-inflated

**Usage:**

```python
import xgamma as xg

xg.xgamma_poisson_zi.pmf(2, theta=1.3, alpha=1.7, pzero=0.25)   # 0.121768
xg.xgamma_poisson_zi.rvs(theta=1.3, alpha=1.7, pzero=0.25, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.510438 |
| Q1 (25%) | 0 |
| median | 0 |
| Q3 (75%) | 2 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_poisson_zi.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Poisson two-sum xgamma { #xgamma_poisson_twosum }

`xg.xgamma_poisson_twosum`

The Poisson rate is a sum of two xgamma variables.

**Construction:**

\[
\Lambda=X_1+X_2
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.21608/cjmss.2026.447998.1337](https://doi.org/10.21608/cjmss.2026.447998.1337)
- **Package note:** Poisson mixed by a sum of two xgamma

**Usage:**

```python
import xgamma as xg

xg.xgamma_poisson_twosum.pmf(2, theta=1.3)   # 0.177173
xg.xgamma_poisson_twosum.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.158388 |
| Q1 (25%) | 1 |
| median | 2 |
| Q3 (75%) | 4 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_poisson_twosum.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Discrete xgamma I { #xgamma_discrete1 }

`xg.xgamma_discrete1`

Survival discretisation: the integer part of a lifetime.

**Construction:**

\[
P(k)=S(k)-S(k+1)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Package note:** survival discretisation

**Usage:**

```python
import xgamma as xg

xg.xgamma_discrete1.pmf(2, theta=1.3)   # 0.145889
xg.xgamma_discrete1.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.473303 |
| Q1 (25%) | 0 |
| median | 1 |
| Q3 (75%) | 2 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_discrete1.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Discrete xgamma II { #xgamma_discrete2 }

`xg.xgamma_discrete2`

Probabilities proportional to the density.

**Construction:**

\[
P(k)=f(k)\big/\sum_{j\ge0}f(j)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Package note:** pmf proportional to the density

**Usage:**

```python
import xgamma as xg

xg.xgamma_discrete2.pmf(2, theta=1.3)   # 0.136409
xg.xgamma_discrete2.rvs(theta=1.3, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.51016 |
| Q1 (25%) | 0 |
| median | 0 |
| Q3 (75%) | 2 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_discrete2.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Discrete two-parameter xgamma { #xgamma2_discrete }

`xg.xgamma2_discrete`

Discretised two-parameter law (discrete quasi xgamma).

**Construction:**

\[
P(k)=S_2(k)-S_2(k+1)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1007/s11009-019-09731-7](https://doi.org/10.1007/s11009-019-09731-7)
- **Package note:** discrete quasi

**Usage:**

```python
import xgamma as xg

xg.xgamma2_discrete.pmf(2, theta=1.3, alpha=1.7)   # 0.173753
xg.xgamma2_discrete.rvs(theta=1.3, alpha=1.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.396206 |
| Q1 (25%) | 0 |
| median | 1 |
| Q3 (75%) | 2 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma2_discrete.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Discrete power xgamma { #xgamma2_power_discrete }

`xg.xgamma2_power_discrete`

Discretised power law.

**Construction:**

\[
P(k)=S_2(k^{c})-S_2((k+1)^{c})
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `alpha` | mixing parameter | 1.7 |
| `power` | power exponent | 1.8 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** built from the definition, paper not compared
- **Source:** [10.1155/2024/1913285](https://doi.org/10.1155/2024/1913285)
- **Package note:** discrete power quasi

**Usage:**

```python
import xgamma as xg

xg.xgamma2_power_discrete.pmf(2, theta=1.3, alpha=1.7, power=1.8)   # 0.0987366
xg.xgamma2_power_discrete.rvs(theta=1.3, alpha=1.7, power=1.8, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.396206 |
| Q1 (25%) | 0 |
| median | 1 |
| Q3 (75%) | 1 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma2_power_discrete.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Discrete extended xgamma { #xgamma_ext_discrete }

`xg.xgamma_ext_discrete`

Discretised master law.

**Construction:**

\[
P(k)=S_{ext}(k)-S_{ext}(k+1)
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `shape` | gamma shape | 2.2 |
| `mix` | mixing weight β | 0.9 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** assumed: verify before citing
- **Source:** [10.3934/math.2025277](https://doi.org/10.3934/math.2025277)
- **Package note:** survival discretisation of the master law

**Usage:**

```python
import xgamma as xg

xg.xgamma_ext_discrete.pmf(2, theta=1.3, shape=2.2, mix=0.9)   # 0.226462
xg.xgamma_ext_discrete.rvs(theta=1.3, shape=2.2, mix=0.9, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.199475 |
| Q1 (25%) | 1 |
| median | 2 |
| Q3 (75%) | 3 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_ext_discrete.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*

## Poisson Lindley-quasi { #xgamma_poisson_lindleyquasi }

`xg.xgamma_poisson_lindleyquasi`

A Poisson mixture over the Lindley-quasi law.

**Construction:**

\[
\Lambda\sim\text{Lindley-quasi xgamma}
\]

| Parameter | Meaning | Example value |
|---|---|---|
| `theta` | rate | 1.3 |
| `lam` | shape or weight parameter λ | 0.7 |

- **Support:** \(k=0,1,2,\dots\)
- **Status:** assumed: verify before citing
- **Source:** [10.55810/2313-0083.1088](https://doi.org/10.55810/2313-0083.1088)
- **Package note:** Poisson mixed by the Lindley-quasi xgamma

**Usage:**

```python
import xgamma as xg

xg.xgamma_poisson_lindleyquasi.pmf(2, theta=1.3, lam=0.7)   # 0.159728
xg.xgamma_poisson_lindleyquasi.rvs(theta=1.3, lam=0.7, size=100, random_state=1)
```

**Computed values at the example parameters**

| Quantity | Value |
|---|---|
| mass at 0 | 0.359992 |
| Q1 (25%) | 0 |
| median | 1 |
| Q3 (75%) | 2 |

![Probabilities and discrete hazard for three values of θ; other parameters at the example values](../img/xgamma_poisson_lindleyquasi.png)

*Probabilities and discrete hazard for three values of θ; other parameters at the example values.*
