<!-- badges: start -->

[![R-CMD-check](https://github.com/PaulRegular/tinyAM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/PaulRegular/tinyAM/actions/workflows/R-CMD-check.yaml) [![Codecov test coverage](https://codecov.io/gh/PaulRegular/tinyAM/graph/badge.svg)](https://app.codecov.io/gh/PaulRegular/tinyAM)

<!-- badges: end -->

# tinyAM

tinyAM is an R package for fitting age-structured stock assessments and exploring how model assumptions affect estimates and predictions.

## Getting started

Install tinyAM from GitHub.

```r
# install.packages("pak")
pak::pak("PaulRegular/tinyAM")
```

A tinyAM analysis has three steps ([workflow diagram](https://paulregular.github.io/tinyAM/analysis/manuscript/tinyam-workflow.svg)). See also the [cheatsheet](https://paulregular.github.io/tinyAM/cheatsheet/tinyAM_cheatsheet.pdf).

1. **Set up data.** For every year and age, supply catch numbers by fleet, stock weight and maturity. Survey indices can be sparse. For catch-only fits, supply an empty `index` table with the required columns. [Data inputs diagram](https://paulregular.github.io/tinyAM/analysis/manuscript/tinyam-data-inputs.svg) · [`make_tam_data()` help](https://paulregular.github.io/tinyAM/reference/make_tam_data.html)
2. **Fit models.** Explore assumptions about recruitment, mortality, selectivity or observation error. [Model specification diagram](https://paulregular.github.io/tinyAM/analysis/manuscript/tinyam-specification.svg) · [`fit_tam()` help](https://paulregular.github.io/tinyAM/reference/fit_tam.html)
3. **Compare fits.** Open the interactive dashboard to compare diagnostics and population estimates. [`vis_tam()` help](https://paulregular.github.io/tinyAM/reference/vis_tam.html) · [Sample Northern cod dashboard](https://paulregular.github.io/tinyAM/cheatsheet/)

## Worked example with Northern cod

This example uses `cod_obs`, the Northern cod dataset included with tinyAM.

Start with a model inspired by statistical catch-at-age (SCAA) assessments. This example applies deterministic cohort survival and holds natural mortality fixed. Use `update()` to fit two alternatives inspired by the state-space assessment model (SAM) and the Northern Cod Assessment Model (NCAM). The SAM example adds cohort survival deviations. The NCAM example lets natural mortality vary by age group and year.

<!-- northern-cod-example:start -->
```r
library(tinyAM)

scaa <- fit_tam(
  cod_obs, years = 1983:2025, ages = 2:14,
  N_settings = list(process = "off", init = "exp"),
  R_settings = list(process = "off", mu_form = ~ factor(year)),
  F_settings = list(process = "off", mu_form = ~ factor(year) + factor(age)),
  M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
  catch_settings = list(sd_form = ~ 1),
  index_settings = list(sd_form = ~ 1, q_form = ~ mono(q_block))
)

sam <- update(
  scaa,
  N_settings = list(process = "iid", init = "latent"),
  R_settings = list(process = "rw", init = "latent", mu_form = NULL),
  F_settings = list(process = "cor_rw", mu_form = NULL)
)

ncam <- update(
  scaa,
  R_settings = list(process = "rw", mu_form = NULL),
  F_settings = list(process = "cor_ar1", mu_form = ~ 1),
  M_settings = list(process = "cor_ar1", age_breaks = c(2, 5, 8, 14))
)
```
<!-- northern-cod-example:end -->

The interactive dashboard shows how the assumptions affect survey fits and spawning stock biomass.

```r
vis_tam(scaa, sam, ncam)
```

Explore the [Northern cod dashboard](https://paulregular.github.io/tinyAM/cheatsheet/) to see the three fits side by side. See the [cheatsheet](https://paulregular.github.io/tinyAM/cheatsheet/tinyAM_cheatsheet.pdf) and [comparison guide](https://paulregular.github.io/tinyAM/articles/compare-assessments.html) for more detail on how to fit and compare the models.
