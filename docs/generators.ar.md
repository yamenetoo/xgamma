# المولِّدات

المولِّد يحوّل توزيع أساس \(G\) إلى توزيع جديد.

## مولِّدات على أساس Xgamma

| البناء | دالة التوزيع الجديدة | الاسم |
|---|---|---|
| الأسّي | \(F^a\) | `xgamma_exponentiated` |
| الأسّي المعمم | \((1-S^a)^b\) | `xgamma_expgeneralized` |
| Marshall-Olkin | \(F/(F+aS)\) | `xgamma_mo` |
| نصف اللوجستي | \((1-S^\lambda)/(1+S^\lambda)\) | `xgamma_halflogistic` |
| المحوَّل تربيعياً | \((1+\lambda)F-\lambda F^2\) | `xgamma_transmuted` |
| alpha power | \((a^F-1)/(a-1)\) | `xgamma_alphapower` |
| odd log-logistic | \(F^a/(F^a+S^a)\) | `xgamma_oddloglogistic` |
| البتر | \((F-F(L))/(F(U)-F(L))\) | `xgamma_truncated` |

## Xgamma بوصفه مولِّداً

**XG-G** يُدخل دالة الخطر التراكمي للأساس في دالة توزيع Xgamma:

\[
F(x)=F_{XG}\big(-\log(1-G(x));\theta\big).
\]

**Odds XG-G** يُدخل نسبة الأرجحية:

\[
F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)};\theta\right).
\]

الأعضاء الجاهزة في [عائلتي XG-G](reference/families.md). ولأي توزيع **مجمَّد** من SciPy:

```python
import scipy.stats as st

law = xg.xg_g(st.gamma(2.0), theta=1.2)
law.pdf(1.0)      # 0.239254
law.cdf(1.0)      # 0.170897
law.ppf(0.5)      # 2.451533

other = xg.odds_xg_g(st.beta(2, 3), theta=0.8)
```

توفّر هذه الكائنات `pdf` و`cdf` و`sf` و`ppf`؛ وللتوليد مرّر أعداداً منتظمة إلى `ppf`.

## Xgamma ثنائي المتغير

تربط دالة Farlie-Gumbel-Morgenstern توزيعين هامشيين من Xgamma، مع \(-1\le\rho\le1\):

```python
xg.bivariate_pdf(x, y, theta1, theta2, rho)
xg.bivariate_cdf(x, y, theta1, theta2, rho)
x, y = xg.bivariate_rvs(1000, 1.0, 2.0, 0.5, random_state=3)
```

عائلة FGM لا تعبّر إلا عن ارتباط ضعيف.
