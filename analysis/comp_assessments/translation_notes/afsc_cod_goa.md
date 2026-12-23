# Gulf of Alaska Pacific cod: official-assessment source review: tinyAM translation notes

Transferred from the [SAIO source review](https://github.com/PaulRegular/saio/blob/4b347a10b95e8d1f9b3d34156bf58ed63c82f775/source_reviews/afsc_cod_goa.md) during the repository cleanup. These are previously recorded settings, caveats and diagnostics, not new fitting results. The registered stock script defines the current model; check its curated or preliminary tier before using these notes.

Official assessment evidence is maintained in [SAIO](https://github.com/PaulRegular/saio/blob/main/data-raw/source_reviews/afsc_cod_goa.md).

## Expanded-library review

### Current tinyAM candidate translation and fit

The translation fits 2007–2025. It pools conditional age samples through 2024
separately for each fishery and the bottom-trawl survey. Each fishery's annual
length composition and age–length key determine its catch proportions at age.
The three fisheries are combined after converting biomass catches to numbers.

Model 24.0 uses different length grids for conditional ages and marginal
length compositions. In the [January SS3 files](https://github.com/afsc-assessments/goapcod/blob/e632807e4947686c16caf99b864bfe8466f8dbca/docs/2025_Assessment/January_Model/model_files/M24.0_SS3_files.zip),
the conditional label 64.5 selects population bin 64, centred at 64 cm.
The marginal bin starting at 64.5 cm has a nominal midpoint of 67 cm
(`CompReport.sso`, lines 4–11, 679 and 1338–1347). We approximate this
convention by interpolating the pooled age probabilities to the centres of
the 5 cm marginal bins. Beyond the sampled range we carry the nearest key
forward or backward. Matching raw labels must cover at least 95% of each
length composition. SAIO retains the original labels.

Only the age-sampled NMFS bottom-trawl survey is translated. Its aggregate index
is allocated across ages with the pooled age–length key. A constant column
(`index_scale = 1`) retains the common estimated multiplier on the supplied
annual survey log SDs. Month-7 observations use an
approximate year fraction of 0.5. The longline survey is not fitted because
age-composition coverage required by this translation is unavailable.

The January Model 24.0 control sets the first growth parameter at age 1.5
and the second at asymptotic length. Earlier translations interpreted Table
2.6 as January lengths at ages 1 and 10. This overstated body weights.
SAIO now provides SS3 weights generated from the saved production parameters.

Each fleet's biomass is divided by its own mean weight at age, weighted by
its reconstructed annual number proportions. Fleet numbers are then combined.
The pooled catch weight at each age is the fleet biomass sum divided by the
fleet count sum. The survey is already in thousands of fish. Its age
allocation and timing are unchanged.

The comparison uses January N at ages 1–10+ and age-1 numbers in the same
calendar year as recruitment. Published age-0 recruitment remains separate.
Mean F is weighted by each model's January N after summing SS3 fishing rates
across fleets at each age. It differs from the published sum of apical F.
M is fixed at the reported rounded estimates, including the 2014–2016 block.

For female SSB, use SS3 January weight and an effective maturity equal to
maturity times fecundity divided by weight. This preserves the source's
integration over length. Apply a female fraction of 0.5. Age 0 contributes
zero spawning weight. Official N and these coefficients recover published
female SSB within one tonne. Retain native biomass, SSB and recruitment with
their published uncertainty separately from the common-age estimates.

#### Current specification

```r
N_settings     = list(process = "off", init = "exp")
# Default tinyAM recruitment RW retained (not source BH recruitment)
F_settings     = list(process = "cor_rw", mu_form = NULL)
M_settings     = list(process = "off", mu_form = NULL,
                      mu_supplied = ~ M_assumption)
catch_settings = list(sd_form = ~ 1)
index_settings = list(
  q_form = ~ logistic(age),
  sd_form = ~ 0 + index_scale,
  sd_supplied = ~ relative_sd
)
```

Annual changes in log F are correlated across ages. As in Model 24.0,
bottom-trawl catchability is constant over the comparison years. tinyAM
estimates its own level and logistic age curve. The pooled fishery and
reconstructed age observations approximate the separate fleet and conditional
age-at-length likelihoods in SS3.

The default-start fit with the December 23 SAIO data converged (objective
224.225, maximum absolute gradient 0.00091, positive-definite Hessian).
Aligning the length bins and removing annual drift in trawl catchability
reduced the median absolute percentage difference in mean F from 84.4% to
22.5%. The corresponding differences were 16.5% for SSB, 23.7% for age-1
recruitment and 13.5% for abundance. Recruitment remained smoother than the
SS3 estimates, particularly around the 2013 peak.

The GOA translation retains exponential older-age initialization because the
previous free-initial-state configuration was numerically unreliable.

#### Historical comparison from the preceding F-IID candidate

The previously documented `F_settings = list(process = "iid", mu_form = ~ factor(age))`
candidate reported optimizer code 0, relative convergence 4, objective 274.38,
maximum absolute gradient 0.000411, positive-definite Hessian, 25 fixed and 208
random effects. Its approximate 2007–2025 aggregate SSB comparison reported
mean absolute difference 24,893 t (32.10%), terminal difference +7.73%, and
trend correlation 0.945. Those results belong to that earlier fit and should
**not** be used to describe the new `cor_rw` F / logistic-plus-year-RW q model.

### Historical annual-key sensitivity

A separate earlier fit used annual age–length keys for fisheries where age
samples were available and pooled keys for missing years and bins, while keeping
the survey key pooled. It converged (optimizer code 0, maximum absolute
gradient 0.000137, positive-definite Hessian; objective 303.51). Its approximate
SSB comparison had a 16.37% median and 23.22% mean absolute percent difference,
a +3.97% terminal difference, and 0.928 trend correlation. These results are
for that annual-key sensitivity and the preceding F-IID/q-block specification;
they are not fit results for the current pooled-key, correlated-F, logistic-age
and year-RW q candidate.

## Additional inherited translation context

Preserved from the [SAIO review at `e723863`](https://github.com/PaulRegular/saio/blob/e723863b83e12b2f9ca7142eb147d1ae082bdb98/source_reviews/afsc_cod_goa.md) during the 2026-11-03 content separation. These passages describe earlier analysis choices or checks; they were not refitted or revalidated as current recipes. Use the registered stock script and `translations.csv` for current settings and status.

The translation uses a pooled age-length key and does not preserve the native conditional-composition likelihood.
