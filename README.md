# xgamma

The **Xgamma distribution and its generalisations**: 59 continuous and count distributions with the
familiar `scipy.stats` interface, fitting for complete and censored data, and goodness-of-fit tools.

**Documentation:** <https://yamenetoo.github.io/xgamma/> ([العربية](https://yamenetoo.github.io/xgamma/ar/) ·
[فارسی](https://yamenetoo.github.io/xgamma/fa/))

## Explore the distributions

![Xgamma distribution illustration](docs/img/xgamma.png)

[Getting started](docs/getting-started.md) · [Estimation guide](docs/estimation.md) · [API reference](docs/api.md) · [R package](r/xgammafam/README.md) · [Citation metadata](CITATION.cff)

This is alpha-stage research software. Consult the verification status below before choosing a distribution for publication or applied analysis.

## Install

    pip install xgamma

Requires Python 3.10+, NumPy 1.23+ and SciPy 1.11+.

## Quick start

```python
import numpy as np
import xgamma as xg

xg.xgamma.pdf(1.0, 1.5)        # 0.35143...
xg.xgamma.ppf(0.5, 1.5)        # median 0.88335...
xg.xgamma.rvs(1.5, size=5, random_state=1)

data = np.array([0.338936, 0.431915, 0.759932, 0.724626, 0.757583, 0.811556, 0.785339,
                 0.783660, 0.815627, 0.847413, 0.768007, 0.843485, 0.787408, 0.849868,
                 0.695970, 0.842316, 0.828689, 0.580194, 0.430681, 0.742563])
result = xg.xgamma_unit.fit_data(data)   # theta = 0.681, AIC = -26.048
result.gof(bootstrap=200, seed=1)        # KS, CvM, AD with bootstrap p-values
xg.compare(data, [xg.xgamma_unit, xg.xgamma_log])
```

## What is inside

| Group | Members |
|---|---|
| Core | xgamma, three-parameter extended (master law), two-parameter, weighted, length- and area-biased |
| Transforms and unit interval | power, inverse, generalised inverse, log-xgamma, unit xgamma |
| Generators | exponentiated, Marshall-Olkin, half-logistic, transmuted, alpha power, odd log-logistic, truncated, ... |
| Families | XG-G and odds XG-G members, and `xg_g(baseline, theta)` for any frozen scipy law |
| Derived | equilibrium, double weighted, sum, ratio, wrapped, competing risks, compounds, mixtures |
| Counts | Poisson mixtures, zero-inflated, discrete versions |

## Verification status

`xg.catalogue()` gives a status for every distribution:

- `checked`: formulas compared with a source that was read, in whole or in part.
- `definition`: built from the standard definition of the construction, not compared with the paper.
- `assumed`: the source was not read or its text was unreliable. Check before citing.

The test suite checks internal consistency (mass, cdf, quantiles, sampling). It does not prove that a
construction matches the paper that named it.

## R package

The same 59 distributions are available in R as `xgammafam`, in [`r/xgammafam`](r/xgammafam) (not yet on CRAN):

[![R-CMD-check](https://github.com/yamenetoo/xgamma/actions/workflows/r-check.yml/badge.svg)](https://github.com/yamenetoo/xgamma/actions/workflows/r-check.yml)

```r
install.packages("remotes")
remotes::install_github("yamenetoo/xgamma", subdir = "r/xgammafam")
```

## العربية

حزمة لتوزيع Xgamma وتعميماته (59 توزيعاً) بواجهة `scipy.stats`، مع التقدير للبيانات الكاملة والمراقبة
واختبارات المطابقة. التوثيق العربي في مجلد `docs/`.

## فارسی

بسته‌ای برای توزیع Xgamma و تعمیم‌های آن (۵۹ توزیع) با رابط `scipy.stats`، همراه با برآورد برای داده‌های
کامل و سانسورشده و آزمون‌های نیکویی برازش. مستندات فارسی در پوشه‌ی `docs/` است.

## Licence and author

GPL-3.0-or-later. M. Yamen AL-Mohamad, Department of Statistics, University of Tabriz.

## Related distribution and inference software

- [Statistical-Repository](https://github.com/yamenetoo/Statistical-Repository) — Distribution families, reliability and bootstrap inference.
- [neural-distribution-transformation](https://github.com/yamenetoo/neural-distribution-transformation) — Monotone neural estimation of quantile maps.
- [fuzzysample](https://github.com/yamenetoo/fuzzysample) — Fuzzy random-number simulation and statistical inference.

If this software helps your research or teaching, consider starring the relevant repository and citing the applicable work.
