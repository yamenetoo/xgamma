# FAQ and reliability

## How reliable is each formula?

Every distribution has a `status`:

| Status | Meaning |
|---|---|
| `checked` | formulas compared with a source that was read, in whole or in part |
| `definition` | built from the standard definition of the construction; not compared with the paper |
| `assumed` | the source was not read, or its text was unreliable |

The test suite checks that densities integrate to one, that `cdf` and `ppf` invert each other and that
samples follow the law. It cannot show that a law is the one a particular paper meant. **Before citing a
result, compare the formula with the original source.**

## Known points of care

- **Discrete xgamma I and II** are built on the standard Xgamma density. One paper states a different base
  density; check it.
- **Lindley-quasi laws** were read by automatic text extraction. The printed formula can be negative for
  some parameters, so the package accepts only the region where it is a density.
- **XG-Weibull, XG-Frechet and similar** are members of the XG-G generator; papers may use the same names
  for other constructions.
- Some published results contain errors. For example, the general moment formula of the unit Xgamma paper
  does not agree with numerical integration; the package computes from the density.

## Why does my fit give a warning about identifiability?

Either the data carry little information about one parameter, or the model has a redundant parameter.
Fix one with `fixed=`, or use the simpler model.

## Why is a moment infinite?

Inverse laws have heavy tails: the mean of `xgamma_inverse` does not exist.

## How do I cite the package?

Use the `CITATION.cff` file in the source distribution, and cite the original paper of the distribution you use.

## Licence

GPL-3.0-or-later.
