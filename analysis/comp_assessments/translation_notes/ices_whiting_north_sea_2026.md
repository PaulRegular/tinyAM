# North Sea whiting source review: tinyAM translation notes

The [curated recipe](../../../inst/translations/ices/ices_whiting_north_sea_2026.R) defines the current model. The expanded-library review below records earlier work transferred from [SAIO](https://github.com/PaulRegular/saio/blob/4b347a10b95e8d1f9b3d34156bf58ed63c82f775/source_reviews/ices_whiting_north_sea_2026.md).

Official assessment evidence is maintained in [SAIO](https://github.com/PaulRegular/saio/blob/main/data-raw/source_reviews/ices_whiting_north_sea.md).

## Current translation (2026-12-18)

Fit ages 0–6+ with the default tinyAM starting values. Both IBTS surveys
report ages 6 and older together. Stock weights, maturity and supplied M
are identical at ages 6, 7 and 8+. Retain all source ages in the input so
tinyAM sums catches across those ages. This preserves annual catch numbers
but no longer estimates separate fishing mortalities at the three oldest ages.

The 6+ fit passed all numerical checks. Over 1978–2026, the median
absolute percentage difference in SSB from the common reference rose
from 8.0% with the previous 8+ fit to 11.1%. The corresponding differences
for recruitment and total numbers fell from 15.1% to 13.5% and from
13.1% to 12.1%. The age grouping follows the surveys.

## Earlier 8+ sensitivity check (2026-12-18)

This check used tinyAM `294138a0` and SAIO `saio-2026-11-16-curation`.
The model integrates older initial abundances (`init = "latent"`).
The surveys report ages 6+ together, but the previous translation assigned those
observations to age 6. Ages 7 and 8+ therefore had no direct survey
observations in this model.

Both the default start and the automatic retry with zero log catchability
produced a non-finite gradient. Fishing mortality at age 7 rose sharply,
leaving very few survivors to enter the plus group. At the failed solution,
multiplying abundance at age 8+ by ten and dividing fishing mortality at
that age by ten across all years left the joint negative log-likelihood
unchanged to numerical precision. The random-effects Hessian became
effectively singular. The same change at the converged solution increased
the joint negative log-likelihood by 131.

In a separate trial we withheld the official estimates and supplied only
`start_par = list(log_q = make_par(dat)$log_q - log(10))`, where `dat`
is the prepared model. All numerical checks passed. The optimized marginal
negative log-likelihood differed from the fit using assessment starts by
less than 2 × 10⁻⁸, and annual SSB differed by less than 0.001%.
The factor of ten was a sensitivity test only.

## Historical expanded-library review (8+)

### tinyAM translation revision (2026-10-14)

The translation was revised to better approximate the official SAM process structure.

The previous configuration used random-walk cohort-survival deviations and independent fishing-mortality random walks. The revised configuration uses:

- `N_settings = list(process = "iid", init = "exp")`
- `F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 2:5)`
- `M_settings = list(process = "off", mu_supplied = ~M_assumption)`
- `catch_settings = list(sd_form = ~1)`
- `index_settings` with survey-by-age catchability, survey-specific baseline SDs, supplied relative SD factors, and no filling of missing observations.

The recruitment process remains a random walk under the default tinyAM recruitment settings, separate from the `N_settings` process. The `iid` N process describes independent deviations from expected cohort survival rather than a random walk in survival deviations.

The `latent` setting integrates older initial abundances without an initial
density. First-year recruitment remains an estimated fixed effect.

The F process now uses `cor_rw`, allowing AR(1) correlation across ages in annual log-F increments. This represents an important component of the official SAM fishing-mortality process that was absent from the earlier independent-RW translation.

The revised F process uses one shared increment SD. It is therefore a closer approximation to the source process but is not necessarily identical to the official model's complete variance specification.

Catch-at-age observation errors remain independent and use one shared lognormal SD, rather than the source's age-specific observation variance groups.

Survey observations retain their native timings and survey-by-age catchability groups. The revised model estimates separate baseline observation SDs for Q1 and Q3, modified by the relative SD factors recovered from the official SAM input. Unlike SAM, tinyAM does not model AR(1) correlation among survey residuals at adjacent ages.

The numerical M observations through 2022 are supplied directly. The final available M values are held fixed for 2023–2026 to provide the complete mortality surface required by the translation. Unlike SAM, tinyAM does not estimate a mortality GMRF.

An earlier attempt to estimate M in tinyAM resulted in non-finite optimizer gradients and was not retained. The fixed-M extension is a translation-only assumption and does not modify the official assessment database.

Official N and F estimates initialize the tinyAM population and fishing-mortality states. Initial survey catchability coefficients are derived from the observed indices and official N, F, and M estimates at the survey sampling times. These are starting values only, not constraints on the fitted states.

The revised process settings substantially change the translated model relative to the earlier baseline. Agreement and convergence statistics should be interpreted for the new configuration rather than carried forward from the previous translation.

## Initial-state approximation

The translation uses `init = "latent"`: older first-year log-abundances are
integrated without an initial density. First-year recruitment remains an
estimated fixed effect, so this is not complete SAM initial-state equivalence.

## Initial-state approximation

The revised translation remains a proof-of-concept approximation of the official model. Numerical convergence and improved agreement do not establish equivalence of the underlying likelihoods or assessment uncertainty.

## Additional inherited translation context

Preserved from the [SAIO review at `e723863`](https://github.com/PaulRegular/saio/blob/e723863b83e12b2f9ca7142eb147d1ae082bdb98/source_reviews/ices_whiting_north_sea_2026.md) during the 2026-11-03 content separation. These passages describe earlier analysis choices or checks; they were not refitted or revalidated as current recipes. Use the registered stock script and `translations.csv` for current settings and status.

**Survival process:** The official model uses random-walk survival deviations with age-specific variance sharing. The translation instead assumes IID cohort-survival deviations with one shared SD.

**Fishing-mortality process:** Both models now permit correlated annual F increments across ages, but their process covariance and variance-sharing configurations need not be identical.

**Natural mortality:** The official model estimates M through a GMRF. The translation uses fixed numerical M, including a constant extension of the 2022 values into 2023–2026.

**Survey plus groups:** Both IBTS surveys report age 6 as a 6+ group, whereas the population model has an 8+ terminal group. The current translation treats these observations at age 6 rather than explicitly predicting the sum of survey-vulnerable abundance over ages 6–8+. This remains an observation-definition approximation that should be resolved or tested separately.

**Initial abundance:** Older initial ages now use latent states without an
initial density. The estimated fixed r0 anchor still differs from SAM.

These differences are documented limitations of an illustrative translation, not corrections to the official SAM assessment.
