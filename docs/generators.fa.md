# مولدها

مولد یک توزیع پایه‌ی \(G\) را به توزیعی تازه تبدیل می‌کند.

## مولدها روی پایه‌ی Xgamma

| ساخت | تابع توزیع تازه | نام |
|---|---|---|
| نمایی‌شده | \(F^a\) | `xgamma_exponentiated` |
| نمایی‌شده‌ی تعمیم‌یافته | \((1-S^a)^b\) | `xgamma_expgeneralized` |
| Marshall-Olkin | \(F/(F+aS)\) | `xgamma_mo` |
| نیم‌لجستیک | \((1-S^\lambda)/(1+S^\lambda)\) | `xgamma_halflogistic` |
| تبدیل درجه‌دوم | \((1+\lambda)F-\lambda F^2\) | `xgamma_transmuted` |
| alpha power | \((a^F-1)/(a-1)\) | `xgamma_alphapower` |
| odd log-logistic | \(F^a/(F^a+S^a)\) | `xgamma_oddloglogistic` |
| برش | \((F-F(L))/(F(U)-F(L))\) | `xgamma_truncated` |

## Xgamma به‌عنوان مولد

**XG-G** خطر تجمعی پایه را در تابع توزیع Xgamma می‌گذارد:

\[
F(x)=F_{XG}\big(-\log(1-G(x));\theta\big).
\]

**Odds XG-G** نسبت بخت را می‌گذارد:

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)};\theta\right).
\]

اعضای آماده در [خانواده‌های XG-G](reference/families.md) آمده‌اند. برای **هر** توزیع ثابت‌شده‌ی SciPy:

```python
import scipy.stats as st

law = xg.xg_g(st.gamma(2.0), theta=1.2)
law.pdf(1.0)      # 0.239254
law.cdf(1.0)      # 0.170897
law.ppf(0.5)      # 2.451533

other = xg.odds_xg_g(st.beta(2, 3), theta=0.8)
```

این اشیا `pdf`، `cdf`، `sf` و `ppf` دارند؛ برای نمونه‌گیری عددهای یکنواخت را به `ppf` بدهید.

## Xgamma دومتغیره

مفصل Farlie-Gumbel-Morgenstern دو حاشیه‌ی Xgamma را با \(-1\le\rho\le1\) به هم پیوند می‌دهد:

```python
xg.bivariate_pdf(x, y, theta1, theta2, rho)
xg.bivariate_cdf(x, y, theta1, theta2, rho)
x, y = xg.bivariate_rvs(1000, 1.0, 2.0, 0.5, random_state=3)
```

خانواده‌ی FGM تنها وابستگی ضعیف را بیان می‌کند.
