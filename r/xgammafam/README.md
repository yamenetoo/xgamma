# xgammafam

The **xgamma distribution and its generalisations** in R: 59 distributions, each with
`d`, `p`, `q`, `r`, `h` and `s` functions, plus fitting, model comparison and goodness of fit.
The Python counterpart is [xgamma](https://pypi.org/project/xgamma/).

## Installation

```r
# from GitHub
remotes::install_github("yamenetoo/xgamma", subdir = "r/xgammafam")

# or from a source archive
install.packages("xgammafam_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick start

```r
library(xgammafam)

dxgamma(1, theta = 1.5)                         # density
qxgamma2(c(0.25, 0.5, 0.75), 1.5, alpha = 2)    # quantiles
set.seed(1)
y <- rxgamma(200, theta = 1.5)                  # random values

fit <- xg_fit(y, "xgamma")                      # mle, mom, lse, wlse, cvm, ad, mps
confint(fit)
plot(fit)
xg_compare(y, c("xgamma", "xgamma2", "xg_weibull"))
xg_gof(fit, B = 199)                            # bootstrap p-values
xg_catalogue()                                  # every distribution and its parameters
```

Vignettes are provided in English, Arabic and Persian:
`browseVignettes("xgammafam")`.

## Verification status

`xg_catalogue()$status` says how far each formula was verified:

- **checked**: compared with a source that was read;
- **definition**: built from the standard definition of the construction, not compared with the paper;
- **assumed**: the source was not read or its text was unreliable; check before citing.

The tests verify that each distribution is internally consistent and that R agrees with the
Python package. They do not prove that a construction matches the paper that named it.

## Licence

GPL (>= 3). Author: M. Yamen AL-Mohamad, Department of Statistics, University of Tabriz.
