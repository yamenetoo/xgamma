# شروع

## نصب

```bash
pip install xgamma
```

نیازمندی‌ها: Python 3.10 یا تازه‌تر، NumPy 1.23 یا تازه‌تر و SciPy 1.11 یا تازه‌تر. برای اجرای آزمون‌ها `xgamma[test]` و برای ساختن این مستندات `xgamma[docs]` را نصب کنید.

تا زمانی که نسخه‌ی نخست روی PyPI منتشر شود، از پوشه‌ی منبع با دستور `pip install .` نصب کنید.

## گام‌های نخست

هر توزیع مانند توزیع‌های `scipy.stats` کار می‌کند: آرگومان اول نقطه است و بقیه پارامترها.

```python
import xgamma as xg

xg.xgamma.pdf(1.0, 1.5)    # 0.351430
xg.xgamma.cdf(1.0, 1.5)    # 0.542583
xg.xgamma.ppf(0.5, 1.5)    # 0.883356  (the median)
xg.xgamma.mean(1.5)        # 1.2
xg.xgamma.var(1.5)         # 1.226667
xg.xgamma.rvs(1.5, size=5, random_state=1)
```

## آرایه‌ها و توزیع‌های ثابت‌شده

نقاط و پارامترها مانند آرایه‌های NumPy پخش می‌شوند. فراخوانی توزیع با پارامترهایش آن را «ثابت» می‌کند.

```python
xg.xgamma.cdf(1.0, [0.5, 1.0, 2.0])   # three values of theta
d = xg.xgamma2(1.5, 2.0)              # theta = 1.5, alpha = 2
d.mean(), d.sf(3.0), d.interval(0.9)
```

## پارامتر نامعتبر

مانند SciPy، پارامتر خارج از دامنه مقدار `nan` می‌دهد:

```python
xg.xgamma.pdf(1.0, -1)     # nan
```

## پیدا کردن توزیع

```python
for item in xg.catalogue():
    print(item["name"], item["parameters"], item["group"], item["status"])
```

## نام پارامترها

| نام | معنی |
|---|---|
| `theta` | پارامتر نرخ، در همه‌ی توزیع‌ها |
| `alpha` | پارامتر آمیختگی اضافی در توزیع دوپارامتری |
| `shape`، `mix` | شکل گاما و وزن آمیختگی در توزیع مادر |
| `r` | مرتبه‌ی وزن \(x^r\) |
| `power` | توان تبدیل توانی |
| `tilt`، `lam`، `a`، `b`، `expo` | پارامترهای مولدها |

پارامتربندی‌های منتشرشده‌ی دیگر به `xgamma2` تبدیل می‌شوند:

```python
alpha = xg.alpha_from_quasi(eta, theta)          # quasi xgamma
alpha = xg.alpha_from_new_extended(b, theta)     # new extended xgamma
```
