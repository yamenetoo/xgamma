# Theory

## The Xgamma law

For \(x>0\) and \(\theta>0\),

\[
f(x;\theta)=\frac{\theta^2}{1+\theta}\left(1+\frac{\theta}{2}x^2\right)e^{-\theta x},\qquad
F(x;\theta)=1-\frac{1+\theta+\theta x+\theta^2x^2/2}{1+\theta}\,e^{-\theta x}.
\]

It is a mixture of an exponential law and a Gamma(3, \(\theta\)) law:

\[
f=\frac{\theta}{1+\theta}\,\mathrm{Ga}(x;1,\theta)+\frac{1}{1+\theta}\,\mathrm{Ga}(x;3,\theta).
\]

## The master law

The package computes the core family from the three-parameter law

\[
f(x)=w\,\mathrm{Ga}(x;\alpha,\theta)+(1-w)\,\mathrm{Ga}(x;\alpha+2,\theta),\qquad w=\frac{\theta}{\theta+\beta}.
\]

| Special case | \(\alpha\) (`shape`) | \(\beta\) (`mix`) |
|---|---|---|
| xgamma | 1 | 1 |
| two-parameter | 1 | \(a\) |
| weighted by \(x^r\) | \(r+1\) | \((r+1)(r+2)/2\) |

## Consequences of the mixture form

**Distribution function.** With \(P\) the regularised incomplete gamma function,
\(F(x)=w\,P(\alpha,\theta x)+(1-w)\,P(\alpha+2,\theta x)\).

**Moments.**

\[
E[X^r]=\frac{\Gamma(\alpha+r)}{\theta^r\,\Gamma(\alpha)}\left[w+(1-w)\frac{(\alpha+r)(\alpha+r+1)}{\alpha(\alpha+1)}\right].
\]

**Mean and variance.** \(\mu=(\alpha+2(1-w))/\theta\) and \(\sigma^2=(\alpha+2(1-w)+4w(1-w))/\theta^2\).

**Moment generating function**, for \(t<\theta\):
\(M(t)=\left(\frac{\theta}{\theta-t}\right)^{\alpha}\left[w+(1-w)\left(\frac{\theta}{\theta-t}\right)^2\right]\).

**Sampling.** Draw \(B\sim\mathrm{Bernoulli}(1-w)\), then \(X\sim\mathrm{Gamma}(\alpha+2B,\ 1/\theta)\) (shape, scale).

## Survival analysis vocabulary

| Quantity | Formula | Method |
|---|---|---|
| survival | \(S=1-F\) | `sf` |
| hazard | \(h=f/S\) | `pdf / sf` |
| cumulative hazard | \(H=-\log S\) | `-logsf` |
| quantile | \(F^{-1}(q)\) | `ppf` |

## Relations between members

These identities are exact and are tested by the package:

- the XG-G member with an exponential baseline of rate \(\lambda\) is the two-parameter law with rate
  \(\theta\lambda\) and `alpha` \(=\lambda\): \(\theta\) and \(\lambda\) are **not separately identifiable**;
- the XG-G member with a Weibull baseline is a power two-parameter law, so it has one redundant parameter;
- the odds XG-G member with a uniform baseline is `xgamma_unit`.

When a model is not identifiable, `fit_data` can still maximise the likelihood, but the individual
estimates mean nothing; look at the warnings.
