# توابع

## اشیای توزیع

توزیع‌های پیوسته زیررده‌ی `scipy.stats.rv_continuous` و توزیع‌های شمارشی زیررده‌ی `rv_discrete` هستند.

| کار | پیوسته | شمارشی |
|---|---|---|
| چگالی یا جرم | `pdf`، `logpdf` | `pmf`، `logpmf` |
| توزیع | `cdf`، `logcdf`، `sf`، `logsf` | همان |
| چندک‌ها | `ppf`، `isf`، `interval` | همان |
| نمونه‌گیری | `rvs(..., size, random_state)` | همان |
| خلاصه‌ها | `mean`، `var`، `std`، `moment`، `median` | همان |
| برازش | `fit_data` | `fit_data` |

به‌جای `fit` در SciPy از `fit_data` استفاده کنید: دامنه‌ی پارامترها را می‌داند و مکان و مقیاس را ثابت نگه می‌دارد.

هر شیء `group`، `status`، `note`، `source` و `params_info` هم دارد.

## توابع عمومی

| تابع | کاربرد |
|---|---|
| `fit(dist, data, method, right, left, interval, fixed, start, se)` | برآورد پارامترها |
| `compare(data, dists, **kw)` | برازش چند توزیع، مرتب بر اساس AIC |
| `catalogue()` | فهرست همه‌ی توزیع‌ها با پارامتر و وضعیت |
| `xg_g(baseline, theta)` | توزیع XG-G برای پایه‌ی ثابت‌شده‌ی SciPy |
| `odds_xg_g(baseline, theta)` | توزیع Odds XG-G |
| `bivariate_pdf`، `bivariate_cdf`، `bivariate_rvs` | Xgamma دومتغیره با مفصل FGM |
| `alpha_from_quasi(eta, theta)` | تبدیل پارامتر quasi xgamma |
| `alpha_from_new_extended(b, theta)` | تبدیل پارامتر new extended |

## FitResult

| ویژگی | محتوا |
|---|---|
| `params`، `stderr` | دیکشنری بر اساس نام پارامتر |
| `loglik`، `aic`، `aicc`، `bic`، `n` | خلاصه‌ی برازش |
| `method`، `converged`، `warnings` | تشخیص |
| `frozen()` | توزیع برازش‌شده |
| `gof(bootstrap=0, seed=None)` | KS، CvM، AD |
| `summary()` | گزارش خوانا |

## امضای توابع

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
