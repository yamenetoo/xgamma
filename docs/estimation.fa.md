# برآورد و نیکویی برازش

## برازش

```python
result = xg.xgamma2.fit_data(data)              # same as xg.fit(xg.xgamma2, data)
result.params      # dict of estimates
result.stderr      # standard errors (MLE only)
result.loglik, result.aic, result.aicc, result.bic
result.warnings    # boundary estimates, weak identifiability
result.summary()
```

## روش‌ها

\(x_{(1)}\le\dots\le x_{(n)}\) نمونه‌ی مرتب و \(u_i=F(x_{(i)})\) باشد.

| `method` | معیاری که کمینه می‌شود |
|---|---|
| `mle` | \(-\sum\log f(x_i)\) |
| `mom` | مربع فاصله‌ی نسبی گشتاورهای مدل و نمونه |
| `lse` | \(\sum (u_i-\frac{i}{n+1})^2\) |
| `wlse` | همان، با وزن \(\frac{(n+1)^2(n+2)}{i(n-i+1)}\) |
| `cvm` | آماره‌ی Cramér-von Mises |
| `ad` | آماره‌ی Anderson-Darling |
| `mps` | \(-\sum\log\) فاصله‌های \(u_i-u_{i-1}\) |

توزیع‌های شمارشی `mle` و `mom` را می‌پذیرند.

## ثابت نگه داشتن پارامتر و مقدار اولیه

```python
xg.fit(xg.xgamma2, data, fixed={"alpha": 1.0})
xg.fit(xg.xgamma2, data, start={"theta": 2.0, "alpha": 0.5})
```

`lower`، `upper` (برش) و `n` (تعداد جملات) معلوم فرض می‌شوند؛ آن‌ها را در `fixed` بدهید.

## داده‌های سانسورشده

سانسور در روش بیشینه‌ی درست‌نمایی پشتیبانی می‌شود.

```python
xg.fit(xg.xgamma, time, right=is_right_censored)     # boolean mask
xg.fit(xg.xgamma, time, left=is_left_censored)
xg.fit(xg.xgamma, interval=(lower, upper))           # interval censored
```

تابع درست‌نمایی \(\prod f(x_i)\prod S(c_j)\prod F(l_k)\prod [F(b_m)-F(a_m)]\) است.

در شبیه‌سازی ۵۰۰ طول عمر از Xgamma(1) که ۱۳۹ مورد آن از راست سانسور شده بود، برآورد 1.041 شد (خطای معیار 0.038).

## نیکویی برازش

```python
result.gof()                          # KS, CvM, AD
result.gof(bootstrap=200, seed=1)     # adds p_KS, p_CvM, p_AD
```

مقدارهای p با **بوت‌استرپ پارامتری** محاسبه می‌شوند: در هر تکرار پارامترها دوباره برآورد می‌شوند. وقتی پارامترها از همان داده برآورد شده‌اند، جدول‌های توزیعِ کاملاً مشخص کاربرد ندارند. این آماره‌ها به داده‌ی پیوسته و کامل نیاز دارند.

## مقایسه‌ی مدل‌ها

```python
for r in xg.compare(data, [xg.xgamma, xg.xgamma2, xg.xg_weibull]):
    print(r.dist.name, r.aic, r.bic)
```

نتایج بر اساس AIC مرتب می‌شوند. تنها مدل‌هایی را مقایسه کنید که روی همان داده و همان مقیاس برازش شده‌اند. AIC کمتر یعنی مدل از دیگر مدل‌های آزموده‌شده بهتر است، نه این‌که کافی است؛ `gof` را هم بررسی کنید.
