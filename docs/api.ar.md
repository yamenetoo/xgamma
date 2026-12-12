# الدوال

## كائنات التوزيعات

التوزيعات المتصلة أصناف فرعية من `scipy.stats.rv_continuous`، وتوزيعات العدّ من `rv_discrete`.

| الوظيفة | المتصلة | العدّ |
|---|---|---|
| الكثافة أو الكتلة | `pdf`، `logpdf` | `pmf`، `logpmf` |
| التوزيع | `cdf`، `logcdf`، `sf`، `logsf` | نفسها |
| الكمّيات | `ppf`، `isf`، `interval` | نفسها |
| التوليد | `rvs(..., size, random_state)` | نفسها |
| الملخصات | `mean`، `var`، `std`، `moment`، `median` | نفسها |
| المطابقة | `fit_data` | `fit_data` |

استعمل `fit_data` لا `fit` الخاصة بـ SciPy: فهي تعرف مجالات المعلمات وتُبقي الموقع والمقياس ثابتين.

ويحمل كل كائن أيضاً `group` و`status` و`note` و`source` و`params_info`.

## الدوال العامة

| الدالة | الغرض |
|---|---|
| `fit(dist, data, method, right, left, interval, fixed, start, se)` | تقدير المعلمات |
| `compare(data, dists, **kw)` | مطابقة عدة توزيعات مرتبة حسب AIC |
| `catalogue()` | سرد كل التوزيعات مع معلماتها وحالتها |
| `xg_g(baseline, theta)` | توزيع XG-G لأساس مجمَّد من SciPy |
| `odds_xg_g(baseline, theta)` | توزيع Odds XG-G |
| `bivariate_pdf`، `bivariate_cdf`، `bivariate_rvs` | Xgamma ثنائي المتغير بدالة FGM |
| `alpha_from_quasi(eta, theta)` | تحويل معلمة quasi xgamma |
| `alpha_from_new_extended(b, theta)` | تحويل معلمة new extended |

## FitResult

| الخاصية | المحتوى |
|---|---|
| `params`، `stderr` | قاموسان بأسماء المعلمات |
| `loglik`، `aic`، `aicc`، `bic`، `n` | ملخصات المطابقة |
| `method`، `converged`، `warnings` | التشخيص |
| `frozen()` | التوزيع المطابَق |
| `gof(bootstrap=0, seed=None)` | KS وCvM وAD |
| `summary()` | تقرير مقروء |

## تواقيع الدوال

```python
xg.fit(dist, data=None, method='mle', right=None, left=None, interval=None, fixed=None, start=None, se=True)
xg.compare(data, dists, **kw)
xg.catalogue()
xg.xg_g(baseline, theta)
xg.odds_xg_g(baseline, theta)
xg.bivariate_pdf(x, y, theta1, theta2, rho)
xg.bivariate_cdf(x, y, theta1, theta2, rho)
xg.bivariate_rvs(size, theta1, theta2, rho, random_state=None)
xg.alpha_from_quasi(eta, th)
xg.alpha_from_new_extended(b, th)
```
