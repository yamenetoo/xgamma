# التقدير وجودة المطابقة

## المطابقة

```python
result = xg.xgamma2.fit_data(data)              # same as xg.fit(xg.xgamma2, data)
result.params      # dict of estimates
result.stderr      # standard errors (MLE only)
result.loglik, result.aic, result.aicc, result.bic
result.warnings    # boundary estimates, weak identifiability
result.summary()
```

## الطرق

لتكن \(x_{(1)}\le\dots\le x_{(n)}\) العينة المرتبة و\(u_i=F(x_{(i)})\).

| `method` | المعيار الذي يُصغَّر |
|---|---|
| `mle` | \(-\sum\log f(x_i)\) |
| `mom` | مربع البعد النسبي بين عزوم النموذج وعزوم العينة |
| `lse` | \(\sum (u_i-\frac{i}{n+1})^2\) |
| `wlse` | نفسه موزوناً بـ \(\frac{(n+1)^2(n+2)}{i(n-i+1)}\) |
| `cvm` | إحصاءة Cramér-von Mises |
| `ad` | إحصاءة Anderson-Darling |
| `mps` | \(-\sum\log\) للفجوات \(u_i-u_{i-1}\) |

توزيعات العدّ تقبل `mle` و`mom`.

## تثبيت المعلمات والقيم الابتدائية

```python
xg.fit(xg.xgamma2, data, fixed={"alpha": 1.0})
xg.fit(xg.xgamma2, data, start={"theta": 2.0, "alpha": 0.5})
```

تُعامل `lower` و`upper` (البتر) و`n` (عدد الحدود) على أنها معلومة؛ أعطها في `fixed`.

## البيانات المراقبة

المراقبة مدعومة في طريقة الإمكانية العظمى.

```python
xg.fit(xg.xgamma, time, right=is_right_censored)     # boolean mask
xg.fit(xg.xgamma, time, left=is_left_censored)
xg.fit(xg.xgamma, interval=(lower, upper))           # interval censored
```

دالة الإمكانية هي \(\prod f(x_i)\prod S(c_j)\prod F(l_k)\prod [F(b_m)-F(a_m)]\).

في محاكاة من 500 عمر من Xgamma(1)، منها 139 مراقبة من اليمين، كان التقدير 1.041 (خطأ معياري 0.038).

## جودة المطابقة

```python
result.gof()                          # KS, CvM, AD
result.gof(bootstrap=200, seed=1)     # adds p_KS, p_CvM, p_AD
```

تُحسب قيم p بطريقة **bootstrap المعلمية**: تُعاد تقديرات المعلمات في كل تكرار. جداول التوزيع المحدد تماماً لا تنطبق حين تُقدَّر المعلمات من البيانات نفسها. وهذه الإحصاءات تحتاج إلى بيانات متصلة كاملة.

## مقارنة النماذج

```python
for r in xg.compare(data, [xg.xgamma, xg.xgamma2, xg.xg_weibull]):
    print(r.dist.name, r.aic, r.bic)
```

النتائج مرتبة حسب AIC. قارن فقط نماذج طُبِّقت على البيانات نفسها وبالمقياس نفسه. انخفاض AIC يعني أن النموذج أفضل من غيره مما جُرِّب، لا أنه كافٍ؛ فافحص `gof` أيضاً.
