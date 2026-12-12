"""Generate docs/reference/*.md (en, ar, fa) and docs/img/*.png from the package itself.

Run from the project folder:  python docs/build_reference.py
"""
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import xgamma as xg  # noqa: E402

OUT, IMG = ROOT / "docs" / "reference", ROOT / "docs" / "img"
LANGS = ("en", "ar", "fa")
EXAMPLE = dict(theta=1.3, theta2=0.8, alpha=1.7, shape=2.2, mix=0.9, r=1.5, power=1.8, expo=2.3, a=1.6, b=1.4,
               tilt=0.6, lam=0.7, lower=0.3, upper=4.0, c=2.1, n=3, p=0.4, rate=0.9, k=1.7, s=1.2, mu=0.4,
               sigma=1.1, pzero=0.25)

# name: (title en, ar, fa, formula, description en, ar, fa)
D = {}


def d(name, te, ta, tf, formula, de, da, df):
    D[name] = dict(title=dict(en=te, ar=ta, fa=tf), formula=formula, desc=dict(en=de, ar=da, fa=df))


MIX = r"f=w\,\mathrm{Ga}(\alpha,\theta)+(1-w)\,\mathrm{Ga}(\alpha+2,\theta)"
# ---- core
d("xgamma", "Xgamma", "Xgamma", "Xgamma", r"f(x)=\frac{\theta^2}{1+\theta}\left(1+\frac{\theta x^2}{2}\right)e^{-\theta x}",
  "The one-parameter parent of the family: an Exp(θ) and Gamma(3, θ) mixture. Use it first for positive lifetimes.",
  "أصل العائلة بمعلمة واحدة: خليط من Exp(θ) وGamma(3, θ). ابدأ به للأعمار الموجبة.",
  "عضو یک‌پارامتری و اصلی خانواده: آمیخته‌ی Exp(θ) و Gamma(3, θ). برای طول عمرهای مثبت از آن شروع کنید.")
d("xgamma_ext", "Extended xgamma (master law)", "Extended xgamma (التوزيع الأم)", "Extended xgamma (توزیع مادر)",
  MIX + r",\quad w=\frac{\theta}{\theta+\beta}",
  "Three parameters: shape α, rate θ and mixing weight β (`mix`). The other core laws are special cases.",
  "ثلاث معلمات: الشكل α والمعدل θ ووزن الخلط β (`mix`). وبقية توزيعات الأساس حالات خاصة منه.",
  "سه پارامتر: شکل α، نرخ θ و وزن آمیختگی β (`mix`). دیگر توزیع‌های پایه حالت‌های خاص آن‌اند.")
d("xgamma2", "Two-parameter xgamma", "Xgamma ذو المعلمتين", "Xgamma دوپارامتری", MIX + r",\quad \text{shape}=1,\ w=\frac{\theta}{\theta+\alpha}",
  "Adds a mixing parameter. The quasi and new-extended xgamma are the same law in other parameters.",
  "يضيف معلمة خلط. وتوزيعا quasi وnew extended هما التوزيع نفسه بمعلمات أخرى.",
  "یک پارامتر آمیختگی می‌افزاید. توزیع‌های quasi و new extended همین توزیع با پارامترهای دیگرند.")
W = r"f_r(x)\propto x^r f(x)"
d("xgamma_weighted", "Weighted xgamma", "Xgamma الموزون", "Xgamma وزنی", W,
  "Size-biased sampling with weight x^r, for data where large values are more likely to be recorded.",
  "معاينة متحيزة للحجم بوزن x^r، للبيانات التي تُسجَّل فيها القيم الكبيرة باحتمال أعلى.",
  "نمونه‌گیری اریب به اندازه با وزن x^r، برای داده‌هایی که مقادیر بزرگ با احتمال بیشتری ثبت می‌شوند.")
d("xgamma_lengthbiased", "Length-biased xgamma", "Xgamma المتحيز للطول", "Xgamma اریب به طول", r"f_1(x)\propto x f(x)",
  "The weighted law with r = 1.", "التوزيع الموزون عند r = 1.", "توزیع وزنی با r = 1.")
d("xgamma_areabiased", "Area-biased xgamma", "Xgamma المتحيز للمساحة", "Xgamma اریب به مساحت", r"f_2(x)\propto x^2 f(x)",
  "The weighted law with r = 2.", "التوزيع الموزون عند r = 2.", "توزیع وزنی با r = 2.")
# ---- transforms
d("xgamma_power", "Power xgamma", "Xgamma القوى", "Xgamma توانی", r"Y=X^{1/c},\quad F_Y(y)=F(y^{c})",
  "A power transform that changes the shape of the hazard and the weight of the tail.",
  "تحويل قوة يغيّر شكل معدل الخطر وثقل الذيل.", "تبدیل توانی که شکل نرخ خطر و سنگینی دم را تغییر می‌دهد.")
d("xgamma2_power", "Power two-parameter xgamma", "Xgamma القوى بمعلمتين", "Xgamma توانی دوپارامتری", r"Y=X_2^{1/c}",
  "Power transform of the two-parameter law (power quasi xgamma).",
  "تحويل القوة للتوزيع ذي المعلمتين (power quasi xgamma).", "تبدیل توانی توزیع دوپارامتری (power quasi xgamma).")
d("xgamma_inverse", "Inverse xgamma", "Xgamma المعكوس", "Xgamma وارون", r"Y=1/X,\quad F_Y(y)=S(1/y)",
  "A heavy-tailed law; its mean does not exist.", "توزيع ثقيل الذيل؛ متوسطه غير موجود.", "توزیعی دم‌سنگین؛ میانگین ندارد.")
d("xgamma_geninverse", "Generalised inverse xgamma", "Xgamma المعكوس المعمم", "Xgamma وارون تعمیم‌یافته", r"Y=X^{-1/c},\quad F_Y(y)=S(y^{-c})",
  "Inverse law with a power parameter; the moment of order m exists only for m < c.",
  "المعكوس بمعلمة قوة؛ لا يوجد العزم من الرتبة m إلا إذا m < c.", "وارون با پارامتر توان؛ گشتاور مرتبه‌ی m تنها برای m < c وجود دارد.")
d("xgamma_log", "Log-xgamma", "Log-xgamma", "Log-xgamma", r"Y=e^{-X},\quad F_Y(y)=S(-\ln y)",
  "A law on (0, 1) for proportions and rates.", "توزيع على (0, 1) للنسب والمعدلات.", "توزیعی روی (0, 1) برای نسبت‌ها و نرخ‌ها.")
d("xgamma2_log", "Two-parameter log-xgamma", "Log-xgamma بمعلمتين", "Log-xgamma دوپارامتری", r"Y=e^{-X_2}",
  "The (0, 1) version of the two-parameter law.", "صيغة (0, 1) للتوزيع ذي المعلمتين.", "نسخه‌ی (0, 1) توزیع دوپارامتری.")
d("xgamma_unit", "Unit xgamma", "Unit xgamma", "Unit xgamma", r"Y=\frac{X}{1+X},\quad F_Y(y)=F\!\left(\frac{y}{1-y}\right)",
  "A one-parameter law on (0, 1). It equals the odds XG-G member with a uniform baseline.",
  "توزيع على (0, 1) بمعلمة واحدة، ويساوي عضو Odds XG-G ذا الأساس المنتظم.",
  "توزیعی یک‌پارامتری روی (0, 1) که با عضو Odds XG-G با پایه‌ی یکنواخت برابر است.")
# ---- generators
for name, te, ta, tf, formula, de, da, df in [
    ("xgamma_exponentiated", "Exponentiated", "الأسّي", "نمایی‌شده", r"G=F^{a}", "The law of the maximum when a is a whole number.",
     "قانون القيمة العظمى حين يكون a عدداً صحيحاً.", "توزیع بیشینه وقتی a عددی صحیح باشد."),
    ("xgamma_expgeneralized", "Exponentiated generalised", "الأسّي المعمم", "نمایی‌شده‌ی تعمیم‌یافته", r"G=(1-S^{a})^{b}",
     "Two shape parameters act on the two tails.", "معلمتا شكل تؤثران في الذيلين.", "دو پارامتر شکل بر دو دم اثر می‌گذارند."),
    ("xgamma_mo", "Marshall-Olkin", "Marshall-Olkin", "Marshall-Olkin", r"G=\frac{F}{F+tS}", "Adds a tilt parameter t (`tilt`).",
     "يضيف معلمة إمالة t (`tilt`).", "پارامتر کج‌کنندگی t (`tilt`) می‌افزاید."),
    ("xgamma_halflogistic", "Half-logistic", "نصف اللوجستي", "نیم‌لجستیک", r"G=\frac{1-S^{\lambda}}{1+S^{\lambda}}",
     "Type I half-logistic generator.", "مولِّد نصف لوجستي من النوع الأول.", "مولد نیم‌لجستیک نوع اول."),
    ("xgamma_halflogistic_mo", "Half-logistic Marshall-Olkin", "نصف لوجستي مع Marshall-Olkin", "نیم‌لجستیک Marshall-Olkin",
     r"G=\mathrm{HL}_{\lambda}(\mathrm{MO}_{t}(F))", "Two generators in sequence.", "مولِّدان متتاليان.", "دو مولد پشت سر هم."),
    ("xgamma_transmuted", "Transmuted", "المحوَّل تربيعياً", "تبدیل درجه‌دوم", r"G=(1+\lambda)F-\lambda F^{2},\ |\lambda|\le1",
     "A quadratic rank transmutation.", "تحويل تربيعي للرتبة.", "تبدیل درجه‌دوم رتبه."),
    ("xgamma_inverse_transmuted", "Transmuted inverse", "المعكوس المحوَّل", "وارون تبدیل‌یافته", r"G=(1+\lambda)F_{inv}-\lambda F_{inv}^{2}",
     "The transmutation applied to the inverse law.", "التحويل التربيعي مطبقاً على المعكوس.", "تبدیل درجه‌دوم روی توزیع وارون."),
    ("xgamma_alphapower", "Alpha power", "Alpha power", "Alpha power", r"G=\frac{a^{F}-1}{a-1}", "a = 1 gives the baseline.",
     "عند a = 1 نحصل على الأساس.", "با a = 1 همان توزیع پایه به دست می‌آید."),
    ("xgamma_oddloglogistic", "Odd log-logistic", "Odd log-logistic", "Odd log-logistic", r"G=\frac{F^{a}}{F^{a}+S^{a}}",
     "Can produce bimodal densities for small a.", "قد يعطي كثافة ذات قمتين عند صغر a.", "برای a کوچک می‌تواند چگالی دومدی بدهد."),
    ("xgamma_truncated", "Truncated", "المبتور", "بریده‌شده", r"G=\frac{F-F(L)}{F(U)-F(L)}",
     "Restricted to (L, U). The limits are known constants when fitting.", "مقصور على (L, U)، والحدان معلومان عند المطابقة.",
     "محدود به (L, U)؛ در برازش دو حد معلوم‌اند.")]:
    d(name, te + " xgamma", "Xgamma " + ta, "Xgamma " + tf, formula, de, da, df)
# ---- derived and others
d("xgamma_equilibrium", "Equilibrium xgamma", "Xgamma التوازني", "Xgamma تعادلی", r"g(x)=S(x)/E[X]",
  "The stationary law of the residual life in a renewal process.", "القانون المستقر للعمر المتبقي في عملية تجديد.",
  "توزیع مانای عمر باقی‌مانده در فرایند تجدید.")
d("xgamma_doubleweighted", "Double weighted xgamma", "Xgamma مزدوج الوزن", "Xgamma دووزنی", r"g(x)\propto x f(x)F(cx)",
  "A doubly weighted density, computed by numerical quadrature.", "كثافة بوزن مزدوج تُحسب بالتكامل العددي.",
  "چگالی با وزن دوگانه که با انتگرال‌گیری عددی محاسبه می‌شود.")
d("xgamma_sum", "Sum of xgamma variables", "مجموع متغيرات Xgamma", "مجموع متغیرهای Xgamma", r"Z=X_1+\dots+X_n",
  "An exact gamma mixture; for total time of n independent stages.", "خليط غاما دقيق؛ للزمن الكلي لعدد n من المراحل المستقلة.",
  "آمیخته‌ی دقیق گاما؛ برای زمان کل n مرحله‌ی مستقل.")
d("xgamma_ratio", "Ratio of xgamma variables", "نسبة متغيرين", "نسبت دو متغیر", r"Z=X/Y",
  "For independent X and Y with rates θ and θ₂.", "لمتغيرين مستقلين X وY بمعدلين θ وθ₂.", "برای X و Y مستقل با نرخ‌های θ و θ₂.")
d("xgamma_wrapped", "Wrapped xgamma", "Xgamma الملفوف", "Xgamma پیچیده بر دایره", r"g(\phi)=\sum_{k\ge0}f(\phi+2\pi k)",
  "A circular law for angles in [0, 2π).", "توزيع دائري للزوايا في [0, 2π).", "توزیعی دایره‌ای برای زاویه‌ها در [0, 2π).")
for kind, ke, ka, kf in [("min", "minimum", "الأصغر", "کمینه"), ("max", "maximum", "الأكبر", "بیشینه")]:
    op = r"\min" if kind == "min" else r"\max"
    d(f"xgamma2_geometric_{kind}", f"Geometric compound ({kind})", f"المركّب الهندسي ({ka})", f"مرکب هندسی ({kf})",
      rf"Z={op}(X_1,\dots,X_N),\ P(N=n)=(1-p)p^{{n-1}}", f"The {ke} of a geometric number of two-parameter variables.",
      f"{ka} من عدد هندسي من متغيرات التوزيع ذي المعلمتين.", f"{kf}‌ی تعدادی هندسی از متغیرهای دوپارامتری.")
    d(f"xgamma2_zpoisson_{kind}", f"Poisson compound ({kind})", f"المركّب البواسوني ({ka})", f"مرکب پواسون ({kf})",
      rf"Z={op}(X_1,\dots,X_N),\ N\sim\text{{zero-truncated Poisson}}(\lambda)",
      f"The {ke} of a zero-truncated Poisson number of variables.", f"{ka} من عدد بواسوني مبتور عند الصفر من المتغيرات.",
      f"{kf}‌ی تعدادی پواسون بریده در صفر از متغیرها.")
d("xgamma_additive_burr12", "Additive xgamma and Burr XII", "Xgamma مع Burr XII (جمعي)", "Xgamma و Burr XII جمعی",
  r"S(x)=S_{XG}(x)\,S_{Burr}(x)", "Two competing failure causes: the hazards add.", "سببا فشل متنافسان: تُجمع معدلات الخطر.",
  "دو علت خرابی رقیب: نرخ‌های خطر جمع می‌شوند.")
d("xgamma_lindleyquasi", "Lindley-quasi xgamma", "Lindley-quasi xgamma", "Lindley-quasi xgamma",
  r"f(x)=\frac{\theta e^{-\theta x}}{(\lambda+\theta)^2}\left[(\lambda+\theta)\left(\lambda+\frac{\theta^2x^2}{2}\right)+\theta(\theta-1)(1+\lambda x)\right]",
  "Accepted only where the expression is non-negative.", "لا يُقبل إلا حيث يكون التعبير غير سالب.", "تنها در جایی که عبارت نامنفی است پذیرفته می‌شود.")
d("xgamma_lindleyquasi_weighted", "Weighted Lindley-quasi xgamma", "Lindley-quasi الموزون", "Lindley-quasi وزنی",
  r"g(x)\propto x^{r}f_{LQ}(x)", "The Lindley-quasi law with weight x^r.", "توزيع Lindley-quasi بوزن x^r.", "توزیع Lindley-quasi با وزن x^r.")
# ---- XG-G families
BASE = dict(exponential=("exponential", "أسّي", "نمایی"), weibull=("Weibull",) * 3, lindley=("Lindley",) * 3,
            burr12=("Burr XII",) * 3, normal=("normal", "طبيعي", "نرمال"), lomax=("Lomax",) * 3,
            frechet=("Fréchet",) * 3)
for base, (be, ba, bf) in BASE.items():
    d(f"xg_{base}", f"XG-{be}", f"XG بأساس {ba}", f"XG با پایه‌ی {bf}", r"F(x)=F_{XG}(-\log(1-G(x)))",
      f"XG-G member with a {be} baseline.", f"عضو XG-G بأساس {ba}.", f"عضو XG-G با پایه‌ی {bf}.")
    d(f"oxg_{base}", f"Odds XG-{be}", f"Odds XG بأساس {ba}", f"Odds XG با پایه‌ی {bf}", r"F(x)=F_{XG}\!\left(\frac{G(x)}{1-G(x)}\right)",
      f"Odds XG-G member with a {be} baseline.", f"عضو Odds XG-G بأساس {ba}.", f"عضو Odds XG-G با پایه‌ی {bf}.")
d("xg_weibull_truncated", "Right-truncated XG-Weibull", "XG-Weibull المبتور يميناً", "XG-Weibull بریده از راست",
  r"G(x)=F(x)/F(U),\quad x<U", "For studies that cannot observe beyond U.", "للدراسات التي لا ترصد ما بعد U.",
  "برای مطالعه‌هایی که فراتر از U را مشاهده نمی‌کنند.")
# ---- counts
d("xgamma_poisson", "Poisson-xgamma", "Poisson-xgamma", "Poisson-xgamma", r"N\mid\Lambda\sim\mathrm{Poisson}(\Lambda),\ \Lambda\sim\text{xgamma}_2",
  "A Poisson mixture for overdispersed counts; a negative binomial mixture in closed form.",
  "خليط Poisson للعدّ ذي التشتت الزائد؛ وصيغته المغلقة خليط ذي حدين سالب.",
  "آمیخته‌ی پواسون برای شمارش‌های بیش‌پراکنده؛ در شکل بسته آمیخته‌ی دوجمله‌ای منفی است.")
d("xgamma_poisson_zi", "Zero-inflated Poisson-xgamma", "Poisson-xgamma مضخَّم الصفر", "Poisson-xgamma صفرانباشته",
  r"P(0)=\pi+(1-\pi)p_0,\quad P(k)=(1-\pi)p_k", "For data with more zeros than the mixture allows.",
  "لبيانات فيها أصفار أكثر مما يسمح به الخليط.", "برای داده‌هایی با صفر بیش از آنچه آمیخته اجازه می‌دهد.")
d("xgamma_poisson_twosum", "Poisson two-sum xgamma", "Poisson بمجموع متغيري Xgamma", "Poisson با مجموع دو Xgamma",
  r"\Lambda=X_1+X_2", "The Poisson rate is a sum of two xgamma variables.", "معدل Poisson مجموع متغيرين من Xgamma.",
  "نرخ پواسون مجموع دو متغیر Xgamma است.")
d("xgamma_discrete1", "Discrete xgamma I", "Xgamma المتقطع I", "Xgamma گسسته I", r"P(k)=S(k)-S(k+1)",
  "Survival discretisation: the integer part of a lifetime.", "تقطيع دالة البقاء: الجزء الصحيح من العمر.",
  "گسسته‌سازی تابع بقا: جزء صحیح طول عمر.")
d("xgamma_discrete2", "Discrete xgamma II", "Xgamma المتقطع II", "Xgamma گسسته II", r"P(k)=f(k)\big/\sum_{j\ge0}f(j)",
  "Probabilities proportional to the density.", "احتمالات متناسبة مع الكثافة.", "احتمال‌ها متناسب با چگالی‌اند.")
d("xgamma2_discrete", "Discrete two-parameter xgamma", "المتقطع ذو المعلمتين", "گسسته‌ی دوپارامتری", r"P(k)=S_2(k)-S_2(k+1)",
  "Discretised two-parameter law (discrete quasi xgamma).", "تقطيع التوزيع ذي المعلمتين (discrete quasi).",
  "گسسته‌سازی توزیع دوپارامتری (discrete quasi).")
d("xgamma2_power_discrete", "Discrete power xgamma", "القوى المتقطع", "توانی گسسته", r"P(k)=S_2(k^{c})-S_2((k+1)^{c})",
  "Discretised power law.", "تقطيع توزيع القوى.", "گسسته‌سازی توزیع توانی.")
d("xgamma_ext_discrete", "Discrete extended xgamma", "extended المتقطع", "extended گسسته", r"P(k)=S_{ext}(k)-S_{ext}(k+1)",
  "Discretised master law.", "تقطيع التوزيع الأم.", "گسسته‌سازی توزیع مادر.")
d("xgamma_poisson_lindleyquasi", "Poisson Lindley-quasi", "Poisson Lindley-quasi", "Poisson Lindley-quasi",
  r"\Lambda\sim\text{Lindley-quasi xgamma}", "A Poisson mixture over the Lindley-quasi law.",
  "خليط Poisson فوق توزيع Lindley-quasi.", "آمیخته‌ی پواسون روی توزیع Lindley-quasi.")

PARAM = dict(
    theta=("rate", "المعدل", "نرخ"), theta2=("rate of the denominator", "معدل المقام", "نرخ مخرج"),
    alpha=("mixing parameter", "معلمة الخلط", "پارامتر آمیختگی"), shape=("gamma shape", "شكل غاما", "شکل گاما"),
    mix=("mixing weight β", "وزن الخلط β", "وزن آمیختگی β"), r=("order of the weight", "رتبة الوزن", "مرتبه‌ی وزن"),
    power=("power exponent", "أس القوة", "توان"), expo=("exponent", "الأس", "نما"),
    tilt=("tilt", "الإمالة", "کج‌کنندگی"), lam=("shape or weight parameter λ", "المعلمة λ", "پارامتر λ"),
    a=("shape a", "الشكل a", "شکل a"), b=("shape b", "الشكل b", "شکل b"), lower=("lower limit", "الحد الأدنى", "حد پایین"),
    upper=("upper limit", "الحد الأعلى", "حد بالا"), c=("shape c", "الشكل c", "شکل c"),
    n=("number of summands", "عدد الحدود", "تعداد جملات"), p=("geometric probability", "احتمال التوزيع الهندسي", "احتمال هندسی"),
    rate=("baseline rate", "معدل الأساس", "نرخ پایه"), k=("baseline shape", "شكل الأساس", "شکل پایه"),
    s=("baseline scale", "مقياس الأساس", "مقیاس پایه"), mu=("baseline mean", "متوسط الأساس", "میانگین پایه"),
    sigma=("baseline standard deviation", "انحراف الأساس المعياري", "انحراف معیار پایه"),
    pzero=("extra probability of zero", "احتمال الصفر الإضافي", "احتمال اضافی صفر"))

T = dict(
    en=dict(param="Parameter", meaning="Meaning", example="Example value", support="Support", status="Status",
            source="Source", formula="Construction", quant="Computed values at the example parameters",
            q="Quantity", v="Value", median="median", dens="density at the median", mass="mass at 0",
            mean="mean", inf="does not exist (infinite)", note="Package note", usage="Usage",
            fig="Density and hazard for three values of θ; other parameters at the example values",
            figd="Probabilities and discrete hazard for three values of θ; other parameters at the example values",
            st=dict(checked="checked against a source", definition="built from the definition, paper not compared",
                    assumed="assumed: verify before citing"),
            intro="Notation: \\(F\\), \\(f\\), \\(S\\) are the distribution, density and survival functions of the baseline named in each entry (xgamma unless stated).",
            pages=dict(core="Core distributions", transforms="Transforms and unit-interval laws", generated="Generated distributions",
                       families="XG-G and odds XG-G families", derived="Derived, compound and other laws", counts="Count distributions")),
    ar=dict(param="المعلمة", meaning="المعنى", example="قيمة المثال", support="المجال", status="الحالة", source="المصدر",
            formula="البناء", quant="قيم محسوبة عند معلمات المثال", q="الكمية", v="القيمة", median="الوسيط",
            dens="الكثافة عند الوسيط", mass="الاحتمال عند 0", mean="المتوسط", inf="غير موجود (لانهائي)", note="ملاحظة الحزمة (بالإنجليزية)",
            usage="الاستعمال", fig="الكثافة ومعدل الخطر لثلاث قيم من θ، وبقية المعلمات عند قيم المثال",
            figd="الاحتمالات ومعدل الخطر المتقطع لثلاث قيم من θ، وبقية المعلمات عند قيم المثال",
            st=dict(checked="قورنت بمصدر", definition="بُني من التعريف ولم يُقارن بالورقة", assumed="مفترض: تحقق قبل الاستشهاد"),
            intro="الرموز: \\(F\\) و\\(f\\) و\\(S\\) دوال التوزيع والكثافة والبقاء للأساس المذكور في كل بند (Xgamma ما لم يُذكر غيره).",
            pages=dict(core="توزيعات الأساس", transforms="التحويلات وتوزيعات (0,1)", generated="التوزيعات المولَّدة",
                       families="عائلتا XG-G وOdds XG-G", derived="المشتقة والمركّبة وغيرها", counts="توزيعات العدّ")),
    fa=dict(param="پارامتر", meaning="معنی", example="مقدار مثال", support="دامنه", status="وضعیت", source="منبع",
            formula="ساخت", quant="مقادیر محاسبه‌شده برای پارامترهای مثال", q="کمیت", v="مقدار", median="میانه",
            dens="چگالی در میانه", mass="احتمال در 0", mean="میانگین", inf="وجود ندارد (بی‌نهایت)", note="یادداشت بسته (انگلیسی)",
            usage="کاربرد", fig="چگالی و نرخ خطر برای سه مقدار θ؛ دیگر پارامترها در مقدار مثال",
            figd="احتمال‌ها و نرخ خطر گسسته برای سه مقدار θ؛ دیگر پارامترها در مقدار مثال",
            st=dict(checked="با منبع مقایسه شده", definition="از تعریف ساخته شده و با مقاله مقایسه نشده", assumed="فرض‌شده: پیش از استناد بررسی کنید"),
            intro="نمادها: \\(F\\)، \\(f\\) و \\(S\\) توابع توزیع، چگالی و بقای پایه‌ی هر مورد هستند (Xgamma مگر خلاف آن گفته شود).",
            pages=dict(core="توزیع‌های پایه", transforms="تبدیل‌ها و توزیع‌های (0,1)", generated="توزیع‌های تولیدشده",
                       families="خانواده‌های XG-G و Odds XG-G", derived="مشتق، مرکب و دیگر", counts="توزیع‌های شمارشی")))

PAGE_OF = {"core": "core", "transform": "transforms", "unit": "transforms", "generator": "generated", "XG-G": "families",
           "Odds XG-G": "families", "derived": "derived", "compound": "derived", "competing risks": "derived",
           "mixture": "derived", "circular": "derived", "discrete": "counts"}


def args_of(dist, th=None):
    return [th if (p.name == "theta" and th is not None) else EXAMPLE[p.name] for p in dist.params_info]


def figure(name, dist):
    styles = [("#0072B2", "-", "o"), ("#D55E00", "--", "s"), ("#000000", ":", "^")]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.5), layout="constrained")
    thetas = (0.7, 1.3, 2.5)
    if dist.is_discrete:
        top = int(min(max(dist.ppf(0.95, *args_of(dist, t)) for t in thetas), 15))
        k = np.arange(top + 1)
    else:
        ref = args_of(dist, 1.3)
        lo, hi = dist.ppf([0.002, 0.97], *ref)
        if np.isfinite(dist.law(*ref).support[1]) and dist.law(*ref).support[1] <= 2 * np.pi:
            lo, hi = dist.law(*ref).support
        x = np.linspace(lo, hi, 302)[1:-1]
    for th, (col, ls, mk) in zip(thetas, styles):
        a = args_of(dist, th)
        label = rf"$\theta$ = {th}"
        with np.errstate(all="ignore"):
            if not np.all(dist._argcheck(*a)):
                continue
            if dist.is_discrete:
                p = dist.pmf(k, *a)
                s = dist.sf(k, *a) + p
                ax1.plot(k, p, ls, marker=mk, color=col, ms=3.5, lw=0.8, label=label)
                ax2.plot(k, np.where(s > 1e-9, p / s, np.nan), ls, marker=mk, color=col, ms=3.5, lw=0.8)
            else:
                f, s = dist.pdf(x, *a), dist.sf(x, *a)
                ax1.plot(x, f, ls, color=col, lw=1.4, label=label)
                ax2.plot(x, np.where(s > 1e-6, f / s, np.nan), ls, color=col, lw=1.4)
    xlabel = "k" if dist.is_discrete else "x"
    for ax, ylabel in ((ax1, "probability" if dist.is_discrete else "density"), (ax2, "hazard")):
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.spines[["top", "right"]].set_visible(False)
        ax.margins(0.03)
    # a density with a pole would flatten every other curve
    for ax in (ax1, ax2):
        ys = np.concatenate([np.asarray(line.get_ydata(), float) for line in ax.lines])
        ys = ys[np.isfinite(ys)]
        if ys.size and ys.max() > 40 * np.percentile(ys, 95) > 0:
            ax.set_ylim(-0.02, 10 * np.percentile(ys, 95))
    ax1.legend(frameon=False, fontsize=8)
    fig.savefig(IMG / f"{name}.png", dpi=170)
    plt.close(fig)


def values(name, dist, t):
    a = args_of(dist)
    law = dist.law(*a)
    rows = []
    if dist.is_discrete:
        q25, q50, q75 = dist.ppf([0.25, 0.5, 0.75], *a)
        rows.append((t["mass"], f"{float(dist.pmf(0, *a)):.6g}"))
    else:
        q25, q50, q75 = dist.ppf([0.25, 0.5, 0.75], *a)
    rows += [("Q1 (25%)", f"{q25:.6g}"), (t["median"], f"{q50:.6g}"), ("Q3 (75%)", f"{q75:.6g}")]
    if not dist.is_discrete:
        rows.append((t["dens"], f"{float(dist.pdf(q50, *a)):.6g}"))
        if law.moment is not None:
            m = law.moment(1)
            rows.append((t["mean"], f"{m:.6g}" if np.isfinite(m) else t["inf"]))
    return rows


def support_text(dist):
    if dist.is_discrete:
        return r"\(k=0,1,2,\dots\)"
    lo, hi = dist.law(*args_of(dist)).support

    def fmt(v):
        if np.isinf(v):
            return r"\infty" if v > 0 else r"-\infty"
        if abs(v - 2 * np.pi) < 1e-12:
            return r"2\pi"
        return f"{v:g}"
    note = r"\ (L,U)" if dist.name.endswith("truncated") else ""
    return rf"\(({fmt(lo)},\ {fmt(hi)}){note}\)"


def entry(name, dist, lang, i):
    t, info = T[lang], D[name]
    out = [f"## {info['title'][lang]} {{ #{name} }}", "", f"`xg.{name}`", "", info["desc"][lang], "",
           f"**{t['formula']}:**", "", r"\[", info["formula"], r"\]", "",
           f"| {t['param']} | {t['meaning']} | {t['example']} |", "|---|---|---|"]
    out += [f"| `{p.name}` | {PARAM[p.name][i]} | {EXAMPLE[p.name]} |" for p in dist.params_info]
    out += ["", f"- **{t['support']}:** {support_text(dist)}", f"- **{t['status']}:** {t['st'][dist.status]}"]
    if dist.source:
        src = dist.source
        url = "https://arxiv.org/abs/" + src[6:] if src.startswith("arXiv:") else "https://doi.org/" + src.replace("(", "%28").replace(")", "%29")
        out.append(f"- **{t['source']}:** [{src}]({url})")
    if dist.note:
        out.append(f"- **{t['note']}:** {dist.note}")
    pars = ", ".join(f"{p.name}={EXAMPLE[p.name]}" for p in dist.params_info)
    fn = "pmf" if dist.is_discrete else "pdf"
    point = 2 if dist.is_discrete else (0.5 if not name.endswith("truncated") else 1.0)
    value = float(getattr(dist, fn)(point, *args_of(dist)))
    out += ["", f"**{t['usage']}:**", "", "```python", "import xgamma as xg", "",
            f"xg.{name}.{fn}({point}, {pars})   # {value:.6g}", f"xg.{name}.rvs({pars}, size=100, random_state=1)",
            "```", "", f"**{t['quant']}**", "", f"| {t['q']} | {t['v']} |", "|---|---|"]
    out += [f"| {k} | {v} |" for k, v in values(name, dist, t)]
    # the i18n plugin keeps one copy of shared files at the site root
    out += ["", f"![{t['figd' if dist.is_discrete else 'fig']}](../img/{name}.png)", "",
            f"*{t['figd' if dist.is_discrete else 'fig']}.*", ""]
    return "\n".join(out)


def references():
    """docs/references*.md from the source identifiers stored in the package."""
    head = dict(en=("References", "Sources recorded for the distributions of this package. A source listed here was "
                    "not necessarily read in full; see the status of each distribution.", "Source", "Used for"),
                ar=("المراجع", "المصادر المسجَّلة لتوزيعات الحزمة. ورود المصدر هنا لا يعني أنه قُرئ كاملاً؛ انظر حالة كل توزيع.",
                    "المصدر", "مستعمل في"),
                fa=("منابع", "منابع ثبت‌شده برای توزیع‌های بسته. آمدن یک منبع در این‌جا به معنای خواندن کامل آن نیست؛ وضعیت هر توزیع را ببینید.",
                    "منبع", "کاربرد در"))
    used = {}
    for name, dist in xg.REGISTRY.items():
        if dist.source:
            used.setdefault(dist.source, []).append((name, PAGE_OF[dist.group]))
    for lang, (title, intro, col1, col2) in head.items():
        rows = []
        for src in sorted(used):
            url = "https://arxiv.org/abs/" + src[6:] if src.startswith("arXiv:") else \
                "https://doi.org/" + src.replace("(", "%28").replace(")", "%29")
            links = ", ".join(f"[`{n}`](reference/{page}.md#{n})" for n, page in used[src])
            rows.append(f"| [{src}]({url}) | {links} |")
        text = [f"# {title}", "", intro, "", f"| {col1} | {col2} |", "|---|---|", *rows, ""]
        suffix = "" if lang == "en" else "." + lang
        (ROOT / "docs" / f"references{suffix}.md").write_text("\n".join(text), encoding="utf-8")


def main():
    missing = sorted(set(xg.REGISTRY) - set(D))
    assert not missing, missing
    OUT.mkdir(parents=True, exist_ok=True)
    IMG.mkdir(parents=True, exist_ok=True)
    for name, dist in xg.REGISTRY.items():
        figure(name, dist)
    for i, lang in enumerate(LANGS):
        for page in T[lang]["pages"]:
            names = [n for n, v in xg.REGISTRY.items() if PAGE_OF[v.group] == page]
            text = [f"# {T[lang]['pages'][page]}", "", T[lang]["intro"], ""]
            text += [entry(n, xg.REGISTRY[n], lang, i) for n in names]
            suffix = "" if lang == "en" else "." + lang
            (OUT / f"{page}{suffix}.md").write_text("\n".join(text), encoding="utf-8")
    references()
    print(len(D), "distributions documented in", len(LANGS), "languages")


if __name__ == "__main__":
    main()
