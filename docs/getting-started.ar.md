# البدء

## التثبيت

```bash
pip install xgamma
```

المتطلبات: Python 3.10 أو أحدث، وNumPy 1.23 أو أحدث، وSciPy 1.11 أو أحدث. لتشغيل الاختبارات ثبّت `xgamma[test]`، ولبناء هذا التوثيق ثبّت `xgamma[docs]`.

إلى أن يصدر الإصدار الأول على PyPI، ثبّت من مجلد المصدر بالأمر `pip install .`

## الخطوات الأولى

يعمل كل توزيع مثل توزيعات `scipy.stats`: الوسيط الأول هو النقطة، والبقية هي المعلمات.

```python
import xgamma as xg

xg.xgamma.pdf(1.0, 1.5)    # 0.351430
xg.xgamma.cdf(1.0, 1.5)    # 0.542583
xg.xgamma.ppf(0.5, 1.5)    # 0.883356  (the median)
xg.xgamma.mean(1.5)        # 1.2
xg.xgamma.var(1.5)         # 1.226667
xg.xgamma.rvs(1.5, size=5, random_state=1)
```

## المصفوفات والتوزيعات المجمَّدة

تتوافق النقاط والمعلمات كما في مصفوفات NumPy. واستدعاء التوزيع بمعلماته «يجمّده».

```python
xg.xgamma.cdf(1.0, [0.5, 1.0, 2.0])   # three values of theta
d = xg.xgamma2(1.5, 2.0)              # theta = 1.5, alpha = 2
d.mean(), d.sf(3.0), d.interval(0.9)
```

## المعلمات غير الصالحة

كما في SciPy، تعطي المعلمة الخارجة عن مجالها القيمة `nan`:

```python
xg.xgamma.pdf(1.0, -1)     # nan
```

## البحث عن توزيع

```python
for item in xg.catalogue():
    print(item["name"], item["parameters"], item["group"], item["status"])
```

## أسماء المعلمات

| الاسم | المعنى |
|---|---|
| `theta` | معلمة المعدل، موجودة في كل توزيع |
| `alpha` | معلمة الخلط الإضافية في التوزيع ذي المعلمتين |
| `shape`، `mix` | شكل غاما ووزن الخلط في التوزيع الأم |
| `r` | رتبة الوزن \(x^r\) |
| `power` | أس تحويل القوة |
| `tilt`، `lam`، `a`، `b`، `expo` | معلمات المولِّدات |

الصيغ المنشورة الأخرى تُحوَّل إلى `xgamma2`:

```python
alpha = xg.alpha_from_quasi(eta, theta)          # quasi xgamma
alpha = xg.alpha_from_new_extended(b, theta)     # new extended xgamma
```
