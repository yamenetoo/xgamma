<p align="center" markdown>![xgamma logo](logo/icon.svg){ width="130" }</p>

# xgamma

A Python package for the **Xgamma distribution and its generalisations**: 59 distributions behind one
interface, the one you already know from `scipy.stats`.

## Why this package

The Xgamma law is a lifetime distribution introduced as a one-parameter alternative in the style of the
Lindley law. Many extensions have been published under different names and parameterisations. This package

- writes them on **one mathematical engine** (finite gamma mixtures), so that relations between them are exact;
- gives each the same methods: `pdf`, `cdf`, `sf`, `ppf`, `rvs`, `moment`, `fit_data`;
- fits **complete and censored** data by seven methods;
- records, for every distribution, **how far its formula has been verified**.

## Where to go

| If you want to | Read |
|---|---|
| install and draw your first curve | [Getting started](getting-started.md) |
| understand the mathematics | [Theory](theory.md) |
| fit data, handle censoring, test the fit | [Estimation](estimation.md) |
| build new distributions from any baseline | [Generators](generators.md) |
| follow a full analysis | [Tutorial](tutorial.md) |
| look up one distribution | [Core](reference/core.md), [Transforms](reference/transforms.md), [Generated](reference/generated.md), [XG-G](reference/families.md), [Derived](reference/derived.md), [Counts](reference/counts.md) |
| see where each formula comes from | [References](references.md) |
| see what changed | [Changelog](changelog.md) |

## Choosing a distribution

| Your data | Start with | Then compare with |
|---|---|---|
| positive lifetimes | `xgamma` | `xgamma2`, `xgamma_exponentiated`, `xg_weibull` |
| heavy right tail | `xgamma_inverse` | `xgamma_geninverse`, `xg_lomax`, `xg_frechet` |
| proportions in (0, 1) | `xgamma_unit` | `xgamma_log`, `xgamma2_log` |
| counts, overdispersed | `xgamma_poisson` | `xgamma_poisson_zi`, `xgamma_discrete1` |
| angles | `xgamma_wrapped` | |
| two competing failure causes | `xgamma_additive_burr12` | `xgamma2_geometric_min` |

This table is a starting point, not a rule: compare several models and check the fit.
