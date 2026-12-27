# Translating an official assessment into tinyAM

A packaged recipe aims to reproduce one official assessment as closely as
the recovered data and tinyAM allow. A study can edit that specification to
apply the same processes across stocks. Keep those study choices separate
from the recipe. See the [vignette](../../vignettes/translate-assessments.Rmd)
for both approaches and the [study workflow](README.md) for the paper.

## Select and document the source

1. Identify the official run, stock boundary and assessment year. Use the
   same `assessment_id` for observations, assumptions and outputs. SAIO's
   `is_current` flag can identify an earlier detailed assessment when recent
   advice lacks the inputs needed for a fit.
2. Read the [SAIO source review](https://github.com/PaulRegular/saio/tree/main/data-raw/source_reviews)
   and the cited reports. Check the years and ages with actual observations,
   fleets, surveys, units, biological schedules and terminal groups. Confirm
   which likelihood terms and parameters were active in the official run.
3. Recover missing source information from the original files when possible.
   Follow the [SAIO protocol](https://github.com/PaulRegular/saio/blob/main/PROTOCOL.md)
   and [table definitions](https://github.com/PaulRegular/saio/blob/main/DATABASE_STRUCTURE.md)
   for corrections. Validate changes in SAIO and select the revised release
   explicitly. Keep the previous release with the earlier fits.
4. Distinguish gaps in the source from unsupported model assumptions.
   For instance, an assessment that estimates natural mortality may have
   no fixed mortality input. A fitted state, reconstructed residual or
   estimated catchability cannot substitute for a missing observation.

The [observation audit](R/observation_readiness.R) summarizes input coverage.
The [assumption audit](R/audit_assumptions.R) classifies source features as
supported, partially supported, unsupported or unchecked. Neither decides
how to fit an assessment. Record the reason for any restricted years,
ages or surveys and check that a meaningful comparison remains possible.

## Register a recipe

Register each ID once in the [registry](../../inst/translations/registry.csv).
Start in the preliminary tier. The package author, P. Regular, reviews the
source mapping, model and comparisons before promotion to curated.
A review covers both viable translations and documented reasons to stop.

- Save `<assessment_id>.R` and `<assessment_id>.md` together under
  `inst/translations/<authority>/`. See the Northern cod
  [recipe](../../inst/translations/dfo/dfo_cod_2j3kl_2025.R) and
  [note](../../inst/translations/dfo/dfo_cod_2j3kl_2025.md).
- Define `translate(source)` to return named `fit_tam()` arguments, including
  `data`. Use the [package observation helpers](../../R/translation-helpers.R)
  for shared conversions. Show the choices of years, ages, surveys,
  processes, formulas and initialization in the recipe. Record the terminal
  plus-group convention in the registry.
- Define `comparison(source, spec)` only for stock-specific reporting needs.
  Return named [comparison settings](../../R/reference.R). Work on a copy
  when changing the representation of official outputs. Keep the original
  values and identify every derived series.
- Start the note with a level-three heading. Describe the retained model,
  major departures from the source and their consequences. The study adds
  links from SAIO. Keep the rationale for current decisions in this note.
  Record earlier trials and superseded settings in Git history.
- If a fit cannot be justified, set `blocked = TRUE` and provide the note
  alone. Explain the reason in the first paragraph and what would resolve
  it. Some migrated notes preserve the diagnostic stage of an earlier
  check. Retain that information when editing historical cases.

## Prepare observations

Use the finest authoritative observations available. Match the source
likelihood's grouping where possible. Avoid fitting both detailed and
pooled versions of the same data. For each transformation, record the
source rows, units, formula, weights, grouping and any approximation.

In the translated data, numbers are usually in thousands of fish and
individual weights in kg. Their product is in tonnes. Convert the values
explicitly before fitting. A unit label alone does not change the values.
Retain original scales and source annotations in the provenance.

| Table | Biological and statistical choices |
|---|---|
| `catch` | Supply one `year`, `age` and `obs` row per grid cell and fleet. Use `fleet` for separate catch processes. Retain unsampled cells as `NA`. |
| `index` | Keep the original `survey` and spatial coverage. Supply `year`, `age`, `obs` and `samp_time`. Surveys can have sparse coverage. |
| `weight` | Supply complete stock weights at age. Distinguish catch weights by `type` and fleet when available. |
| `maturity` | Supply complete proportions in [0, 1]. Retain the sex convention and documented spawning fraction in `spawn_time`. |
| `pop_covariates` | Provide year and age keys for recruitment, survival and natural mortality predictors. Recruitment uses the youngest modeled age. |

Catch and fishing mortality predictors belong in `catch`. Survey
catchability and error predictors belong in `index`. Keep genuinely
sampled zeros distinct from missing values. The default lognormal
likelihood excludes both. Zero-capable families can use observed zeros.

### Reconstruct numbers at age

Prefer directly reported numbers. When converting totals and compositions,
first match a single year, fleet or survey and the other source dimensions.
Use the full source composition before restricting ages. Reject missing or
duplicate totals and overlapping reconstructions. Retain the reported
proportions without silently renormalizing them.

Let $C$ and $B$ be total numbers and biomass, $p^N_a$ and $p^B_a$ the
respective age proportions and $w_a$ mean weight at age. With compatible
units, these equations apply to catch or survey numbers.

| Total | Proportions | Numbers at age |
|---|---|---|
| Numbers | Numbers | $C p^N_a$ |
| Biomass | Biomass | $B p^B_a / w_a$ |
| Biomass | Numbers | $B p^N_a / \sum_j p^N_j w_j$ |
| Numbers | Biomass | $C (p^B_a / w_a) / \sum_j (p^B_j / w_j)$ |

Age-specific estimates derived from a shared total are dependent. Explain
the consequences of using a numbers-at-age likelihood in place of the
source total and composition likelihoods.

**Fisheries.** Translate each catch stream separately with its own
catch weights. Sum compatible removals by year and age only when justified.
Check whether landings and discards both represent removals. When pooling
fleets, document the loss of fleet-specific fishing mortality, selectivity
and error structures.

For dashboard display only, `catch_reporting` can supply `annual_tonnes` or a
weight table (kg per fish) and annual `totals` (yield in kg). The latter
allows predicted all-age catch biomass in tonnes to be compared with a
reported total when ages were sampled incompletely. Supply catch weights
to the model when estimating yield and production. Dashboard adjustments
leave the saved fit and its uncertainty unchanged.

**Surveys.** Consider each official survey separately. Retain effort
denominators for count rates and preserve native scale for relative
indices. Catchability for a count rate then has inverse-effort units.
A value of one indicates numerical agreement only for comparable units,
age groups, timing and area. Document unsupported larval or spawning
component indices and any exclusions.

Use the source survey weights when available. Document any substitution
of associated or stock weights. The converter uses a matching survey
series when present and otherwise falls back to the selected biological
series. Use `index_weight_source = "stock"` only for a justified override.
For stock biology the default is the unlabeled weight series or a single
available series. Use `weight_survey` to resolve ambiguity.

Map `sampling_time` to `samp_time` as a fraction of the year in [0, 1].
Check framework documents and survey reports for missing timing. Record
seasonal midpoints as approximations and set them explicitly through
`sampling_times`.

### Biology and plus groups

Use annual weights and maturity where the source does. Repeat a constant
age vector only when that assumption is supported. Avoid silent
interpolation, mixing sexes or changing the period to fill gaps. Preserve
biological ages above the terminal model age where possible. tinyAM can
use hidden older ages to compute effective terminal-group biology.
Use the explicit terminal row for population covariates.

A survey value for ages 12+ cannot be split into ages 12–15 or paired
with age 12 alone. Match it with a prediction over the full group, choose
a documented compatible grouping or exclude it. Reporting groups and model
plus groups can differ. For example, `comparison_age_groups = list(N =
list("10+" = 10:15))` compares a reported 10+ group with a sum over ages
10–15. Mappings must cover distinct ages completely.

## Choose the model

Check the source equations, constraints, prior information and parameter
sharing. Identical process names can conceal different assumptions. The
[model settings](../../R/prep.R) describe available formulas, initial
states and observation families.

- **Recruitment.** `R_settings` controls log abundance at the youngest
  modeled age. Check the first state, process and mean separately.
  A random walk differs from independent or AR(1) deviations around a
  constant or stock–recruitment curve. For `bh(ssb)` and `ricker(ssb)`,
  check parent age lag, spawning time, fixed parameters and whether the
  source uses a bias correction. The curves describe median recruitment.
  Early recruits without modeled parent SSB need boundary states.
- **Survival.** `N_settings` controls older-cohort deviations. Check
  first-year abundances independently of recruitment. `latent` integrates
  the initial log states without an initial density. `mono` requires
  non-increasing abundance with age, and `capped` bounds each older age
  by initial recruitment. Consider the source treatment of the plus group.
- **Fishing mortality.** Match fleet structure, state sharing, selectivity
  and temporal changes. A mean age curve constrains the mean profile.
  A shared temporal mean with independent residuals differs from
  `cor_rw`, which correlates annual changes across ages within a fleet.
  Sharing correlation parameters across fleets keeps their innovations
  independent.
- **Natural mortality.** Check whether M is fixed, estimated or time
  varying. A supplied surface goes in `pop_covariates$M_assumption` and
  can enter via `mu_supplied = ~ M_assumption`. Record a chosen baseline
  separately from source inputs. Starting values do not impose priors.
  Check the first increment year, anchoring and precision of any
  time-varying mean or deviation process.
- **Observations.** Match catch and survey error groups, relative SDs
  and within-year age correlations. Check survey catchability (q)
  sharing, link, age and year effects, and any power relationship.
  Preserve supplied SDs via `sd_supplied` where applicable. Survey-age
  blocks, shared latent states and error correlations have different
  implications. Keep observation SDs separate from process variation.

For N, F and M, `off` omits the residual process. A structured mean can
still vary. The options `iid`, `rw` and `ar1` describe independent years,
a random walk and a stationary autoregression. The `cor_` prefix adds
AR(1) correlation across ordered age states. Compare innovation SDs with
the appropriate source scale, especially for stationary processes.
Check state blocks, covariates and available information before adding
variation to both a mean and its residual process.

## Evaluate a translation

Run `check_tam_data()` and `prepare_tam()` with the proposed settings
before fitting. Inspect years, ages, supplied M, covariates and parameter
sharing. Fit with `fit_translation()` and review `check_tam()`. Record
optimization status, maximum gradient, Hessian, uncertainty, residuals,
warnings and failures. A numerical pass alone gives no assurance of
biological plausibility.

Start with the package defaults. For sensitivity checks, change one
assumption at a time and retain the same observations, period, ages and
comparison definitions. Keep documented warm starts separate from inputs
or fixed parameters. Retain all attempts locally and preserve substantive
trial code and results in Git before retiring it. Keep the baseline when
evidence is mixed. Compare scale and trend separately. Avoid selecting
a model by raw objective differences across different likelihoods.

## Compare with the official run

Use `make_tam_ref(id, database = db)` for the default grid or
`make_tam_ref(fit, database = db)` for an edited fit. The reporting
reference stores the original series in `attr(reference, "native_pop")`.
Leave unavailable predictions and uncertainty missing. Use
`compare_estimates(fit, reference)` to pair estimates again for each fit.
Inspect the status, definition and reason alongside the estimates.

Match units, historical years, ages, timing, fishery, sex and region.
Exclude projections. Keep the official values separate from common
definitions calculated for comparison.

- **Recruitment** uses abundance at the first modeled age in the same
  calendar year when reported recruitment is missing or at another age.
  Never shift years to follow a cohort.
- **Abundance** requires every age in the selected range. Only sum
  additive quantities across complete groups.
- **Mean mortality** requires matching ages and abundance weights.
  For the reference use official numbers at age. Retain a single source
  rate already defined for a matching group. Use `weight_groups = TRUE`
  only for abundance-weighted groups that partition the selected ages.
  A fixed source M checks the input, while a translation's chosen
  baseline cannot stand in for an official estimate.
- **Biomass and spawning stock biomass** use matching reported age
  contributions when available. Recalculations from official numbers
  with shared translated weights and maturity must be labelled. The
  default is start-of-year spawning. Within-year survival to spawning
  also needs official F and M. The recalculation can differ from the
  published SSB.

Flag proxies as `approximate`. Use `non_equivalent` for incompatible
definitions and `unavailable` for missing estimates. Report these
reasons even when a metric has no pairs. Preserve any source interval
and confidence level. Convert known natural-scale uncertainty with its
estimate. Leave log-scale SEs unchanged. Individual SEs alone cannot
supply uncertainty for sums or weighted means without covariances.

Prefer numerical tables to readings from figures. A `figure_derived`
flag applies if a source point was digitized, independently of its
comparison status. Digitized limits alone do not trigger the flag.
Precision of digitization is separate from estimation uncertainty.

The signed percentage difference is $100(\mathrm{fit}-\mathrm{reference})/
\mathrm{reference}$. Zero references contribute to counts and absolute
differences only. Annual trend correlations use paired years. For
age-specific estimates, average the defined within-age correlations
across years. Constant series have undefined correlation. Review the
time series and terminal differences alongside the medians. The
official estimates have uncertainty and often share observations with
the translation.
