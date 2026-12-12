# النظرية

## توزيع Xgamma

لكل \(x>0\) و\(\theta>0\):

\[
f(x;\theta)=\frac{\theta^2}{1+\theta}\left(1+\frac{\theta}{2}x^2\right)e^{-\theta x},\qquad
F(x;\theta)=1-\frac{1+\theta+\theta x+\theta^2x^2/2}{1+\theta}\,e^{-\theta x}.
\]

وهو خليط من توزيع أسّي وتوزيع Gamma(3, \(\theta\)):

\[
f=\frac{\theta}{1+\theta}\,\mathrm{Ga}(x;1,\theta)+\frac{1}{1+\theta}\,\mathrm{Ga}(x;3,\theta).
\]

## التوزيع الأم

تحسب الحزمة العائلة الأساسية من التوزيع ذي المعلمات الثلاث:

\[
f(x)=w\,\mathrm{Ga}(x;\alpha,\theta)+(1-w)\,\mathrm{Ga}(x;\alpha+2,\theta),\qquad w=\frac{\theta}{\theta+\beta}.
\]

| الحالة الخاصة | \(\alpha\) (`shape`) | \(\beta\) (`mix`) |
|---|---|---|
| xgamma | 1 | 1 |
| ذو المعلمتين | 1 | \(a\) |
| الموزون بـ \(x^r\) | \(r+1\) | \((r+1)(r+2)/2\) |

## نتائج صيغة الخليط

**دالة التوزيع.** إذا كانت \(P\) دالة غاما الناقصة المنظَّمة فإن \(F(x)=w\,P(\alpha,\theta x)+(1-w)\,P(\alpha+2,\theta x)\).

**العزوم.**

\[
E[X^r]=\frac{\Gamma(\alpha+r)}{\theta^r\,\Gamma(\alpha)}\left[w+(1-w)\frac{(\alpha+r)(\alpha+r+1)}{\alpha(\alpha+1)}\right].
\]

**المتوسط والتباين.** \(\mu=(\alpha+2(1-w))/\theta\) و\(\sigma^2=(\alpha+2(1-w)+4w(1-w))/\theta^2\).

**الدالة المولدة للعزوم**، لكل \(t<\theta\): \(M(t)=\left(\frac{\theta}{\theta-t}\right)^{\alpha}\left[w+(1-w)\left(\frac{\theta}{\theta-t}\right)^2\right]\).

**التوليد.** اسحب \(B\sim\mathrm{Bernoulli}(1-w)\)، ثم \(X\sim\mathrm{Gamma}(\alpha+2B,\ 1/\theta)\) (الشكل، المقياس).

## مصطلحات تحليل البقاء

| الكمية | الصيغة | الدالة |
|---|---|---|
| البقاء | \(S=1-F\) | `sf` |
| معدل الخطر | \(h=f/S\) | `pdf / sf` |
| الخطر التراكمي | \(H=-\log S\) | `-logsf` |
| الكمّية | \(F^{-1}(q)\) | `ppf` |

## علاقات بين أعضاء العائلة

هذه المطابقات دقيقة وتختبرها الحزمة:

- عضو XG-G ذو الأساس الأسّي بمعدل \(\lambda\) هو التوزيع ذو المعلمتين بمعدل \(\theta\lambda\) و`alpha` \(=\lambda\): أي إن \(\theta\) و\(\lambda\) **لا يمكن تمييزهما**؛
- عضو XG-G ذو أساس Weibull هو قوة للتوزيع ذي المعلمتين، ففيه معلمة زائدة؛
- عضو Odds XG-G ذو الأساس المنتظم هو `xgamma_unit`.

حين يكون النموذج غير قابل للتمييز قد يعظّم `fit_data` الإمكانية، لكن التقديرات المنفردة لا معنى لها؛ انظر إلى التنبيهات.
