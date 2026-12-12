<p align="center" markdown>![xgamma logo](logo/icon.svg){ width="130" }</p>

# xgamma

حزمة بايثون **لتوزيع Xgamma وتعميماته**: ‏59 توزيعاً بواجهة واحدة، هي الواجهة التي تعرفها من `scipy.stats`.

## لماذا هذه الحزمة

توزيع Xgamma توزيع أعمار قُدِّم بديلاً بمعلمة واحدة على نمط توزيع Lindley. ونُشرت له امتدادات كثيرة بأسماء وصيغ معلمات مختلفة. هذه الحزمة:

- تكتبها على **محرّك رياضي واحد** (خلائط منتهية من توزيعات غاما)، فتكون العلاقات بينها دقيقة؛
- تعطي كلاً منها الدوال نفسها: `pdf` و`cdf` و`sf` و`ppf` و`rvs` و`moment` و`fit_data`؛
- تقدّر المعلمات من البيانات **الكاملة والمراقبة** بسبع طرق؛
- تسجّل لكل توزيع **مدى التحقق من صيغته**.

## إلى أين تذهب

| إن أردت | فاقرأ |
|---|---|
| التثبيت ورسم أول منحنى | [البدء](getting-started.md) |
| فهم الرياضيات | [النظرية](theory.md) |
| مطابقة البيانات ومعالجة المراقبة واختبار المطابقة | [التقدير](estimation.md) |
| بناء توزيعات جديدة من أي أساس | [المولِّدات](generators.md) |
| متابعة تحليل كامل | [الدرس التطبيقي](tutorial.md) |
| البحث عن توزيع بعينه | [الأساس](reference/core.md)، [التحويلات](reference/transforms.md)، [المولَّدة](reference/generated.md)، [XG-G](reference/families.md)، [المشتقة](reference/derived.md)، [العدّ](reference/counts.md) |
| معرفة مصدر كل صيغة | [المراجع](references.md) |
| معرفة ما تغيّر | [سجل التغييرات](changelog.md) |

## اختيار التوزيع

| بياناتك | ابدأ بـ | ثم قارن مع |
|---|---|---|
| أعمار موجبة | `xgamma` | `xgamma2`، `xgamma_exponentiated`، `xg_weibull` |
| ذيل أيمن ثقيل | `xgamma_inverse` | `xgamma_geninverse`، `xg_lomax`، `xg_frechet` |
| نسب في (0, 1) | `xgamma_unit` | `xgamma_log`، `xgamma2_log` |
| عدّ بتشتت زائد | `xgamma_poisson` | `xgamma_poisson_zi`، `xgamma_discrete1` |
| زوايا | `xgamma_wrapped` | |
| سببا فشل متنافسان | `xgamma_additive_burr12` | `xgamma2_geometric_min` |

هذا الجدول نقطة بداية لا قاعدة: قارن عدة نماذج وافحص المطابقة.
