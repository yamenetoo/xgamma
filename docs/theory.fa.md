# نظریه

## توزیع Xgamma

برای \(x>0\) و \(\theta>0\):

\[
f(x;\theta)=\frac{\theta^2}{1+\theta}\left(1+\frac{\theta}{2}x^2\right)e^{-\theta x},\qquad
F(x;\theta)=1-\frac{1+\theta+\theta x+\theta^2x^2/2}{1+\theta}\,e^{-\theta x}.
\]

این توزیع آمیخته‌ای از توزیع نمایی و توزیع Gamma(3, \(\theta\)) است:

\[
f=\frac{\theta}{1+\theta}\,\mathrm{Ga}(x;1,\theta)+\frac{1}{1+\theta}\,\mathrm{Ga}(x;3,\theta).
\]

## توزیع مادر

بسته خانواده‌ی پایه را از توزیع سه‌پارامتری زیر محاسبه می‌کند:

\[
f(x)=w\,\mathrm{Ga}(x;\alpha,\theta)+(1-w)\,\mathrm{Ga}(x;\alpha+2,\theta),\qquad w=\frac{\theta}{\theta+\beta}.
\]

| حالت خاص | \(\alpha\) (`shape`) | \(\beta\) (`mix`) |
|---|---|---|
| xgamma | 1 | 1 |
| دوپارامتری | 1 | \(a\) |
| وزنی با \(x^r\) | \(r+1\) | \((r+1)(r+2)/2\) |

## نتایج شکل آمیخته

**تابع توزیع.** اگر \(P\) تابع گامای ناقص منظم باشد، \(F(x)=w\,P(\alpha,\theta x)+(1-w)\,P(\alpha+2,\theta x)\).

**گشتاورها.**

\[
E[X^r]=\frac{\Gamma(\alpha+r)}{\theta^r\,\Gamma(\alpha)}\left[w+(1-w)\frac{(\alpha+r)(\alpha+r+1)}{\alpha(\alpha+1)}\right].
\]

**میانگین و واریانس.** \(\mu=(\alpha+2(1-w))/\theta\) و \(\sigma^2=(\alpha+2(1-w)+4w(1-w))/\theta^2\).

**تابع مولد گشتاور**، برای \(t<\theta\): \(M(t)=\left(\frac{\theta}{\theta-t}\right)^{\alpha}\left[w+(1-w)\left(\frac{\theta}{\theta-t}\right)^2\right]\).

**تولید نمونه.** \(B\sim\mathrm{Bernoulli}(1-w)\) را بکشید و سپس \(X\sim\mathrm{Gamma}(\alpha+2B,\ 1/\theta)\) (شکل، مقیاس).

## واژگان تحلیل بقا

| کمیت | فرمول | تابع |
|---|---|---|
| بقا | \(S=1-F\) | `sf` |
| نرخ خطر | \(h=f/S\) | `pdf / sf` |
| خطر تجمعی | \(H=-\log S\) | `-logsf` |
| چندک | \(F^{-1}(q)\) | `ppf` |

## رابطه‌های میان اعضا

این اتحادها دقیق‌اند و بسته آن‌ها را می‌آزماید:

- عضو XG-G با پایه‌ی نمایی با نرخ \(\lambda\) همان توزیع دوپارامتری با نرخ \(\theta\lambda\) و `alpha` \(=\lambda\) است: پس \(\theta\) و \(\lambda\) **جداگانه شناسایی‌پذیر نیستند**؛
- عضو XG-G با پایه‌ی Weibull توانی از توزیع دوپارامتری است و یک پارامتر زائد دارد؛
- عضو Odds XG-G با پایه‌ی یکنواخت همان `xgamma_unit` است.

وقتی مدل شناسایی‌پذیر نیست، `fit_data` ممکن است درست‌نمایی را بیشینه کند، ولی برآوردهای تکی معنایی ندارند؛ هشدارها را ببینید.
