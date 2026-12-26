# Northern cod (2J3KL) source review: tinyAM translation notes

These notes extend the [original SAIO review](https://github.com/PaulRegular/saio/blob/4b347a10b95e8d1f9b3d34156bf58ed63c82f775/source_reviews/dfo_cod_2j3kl.md)
with checks against the 2025 NCAM inputs and fits to SAIO release
`saio-2026-12-23-digitization`. The [recipe](../../../inst/translations/dfo/dfo_cod_2j3kl_2025.R)
defines the current comparison and optional survey sensitivities.

Official assessment evidence is maintained in [SAIO](https://github.com/PaulRegular/saio/blob/main/data-raw/source_reviews/dfo_cod_2j3kl.md).

## Expanded-library review

### Smith Sound translation

The production report supplies biomass (Table 11) and sampled counts (Table 12)
as separate observations. Seven years have both: 1995 and 1998-2003. These can
be translated to an index using `N[a] = B * p[a] / sum(p * w)`, with B converted
to kg, p the sample proportions and w in kg/fish. This is a reconstruction,
not a published abundance estimate or a replacement for canonical counts.

The framework research document (2025/034, p. 10, equation 2.14) uses stock
body mass in the Smith Sound biomass equation. Beginning-of-year stock weights
(production Table 9) are therefore preferable to mid-year catch weights
(Table 10, used for predicted fishery landings). They still approximate mass
at survey time: neither Smith-specific weights nor a within-year growth
surface is supplied. The zero age-0 and age-14-16 sample categories can be
removed before conversion without changing proportions or reconstructed
biomass. The age-1 biomass contribution is retained in the denominator even
when the tinyAM fit starts at age 2.

The integration trial fits independent Smith catchability by informative age,
separate from RV catchability, and a separate observation SD. It does not
reproduce xteNCAM's latent local population fraction, age-year availability
process or normalization `max(q) = 1`. The existing 1995-2007, age-block RV
catchability adjustment is retained as a proxy for offshore availability
during the period with approximately more than 10 kt in Smith Sound. It is
not an exact translation of the source's 1995-2009 availability process.

## Common definitions

Compare N and mortality at matching ages. Sum official N, biomass and mature
biomass only over the tinyAM ages; do not compare official age-0+ totals with
tinyAM age-2+ totals. Table 17's native age-0 recruitment is not compared with
tinyAM recruitment. The official N-at-age surface supplies a separately
labelled age-2 abundance comparison with tinyAM recruitment. Common F/M means use the matching N and
age-specific mortality surfaces with tinyAM's population weighting. Preserve
the native Table 17/18 aggregates for dashboard context and label comparisons
derived from rounded age-specific tables separately. No official output time
series are digitized, and no standard errors are invented.

## Juvenile timing and integration

The production report (2026/026, pp. 12-13) and framework research document
(2025/034, pp. 14-15) specify shared, time-invariant catchability between
Fleming and Newman, with independent q at ages 0 and 1. Newman sampling spans
July-November. Both reports print the Fleming season in reversed order as
October-September. The cited Fleming survey report (2022/056, pp. 1, 3 and
Table 8.3) resolves this to September-October; it also gives 2020 dates of
September 30-October 29. That supporting report is cached locally.

The 2025 NCAM model inputs specify 0.8 of the year for Fleming and the
fall RV survey and 0.7 for Newman Sound. These replace the earlier seasonal
approximations in the recipe. The source tables remain unchanged.
See the [juvenile data preparation](https://github.com/PaulRegular/NCAM/blob/3f5bf3bafab2c5b58d64843141851856c9c79872/data-raw/juvenile/juvenile.R)
and [model inputs](https://github.com/PaulRegular/NCAM/blob/3f5bf3bafab2c5b58d64843141851856c9c79872/R/mdata.R).

With ages 0–14, `F_settings$age_breaks = 2:15` fixes F at ages 0 and 1
to zero and estimates separate states at ages 2–14. There are 20 Fleming
and 56 Newman Sound observations in 1968–2024. Twelve Fleming observations
from 1959–64 precede this window. Keep Smith Sound at ages 2 and older
when adding juvenile surveys.

## Biomass and yield

Table 9 gives January stock weights for population biomass, spawning
biomass and the Smith Sound conversion. Table 10 gives midyear catch
weights for yield. The [2025 NCAM calculations](https://github.com/PaulRegular/NCAM/blob/3f5bf3bafab2c5b58d64843141851856c9c79872/src/NCAM.cpp)
apply these weights to abundance and predicted catch numbers respectively.
The historical tinyAM comparison used stock weights for both purposes.
With the catch-number likelihood, changing only catch weights changes
reported yield and surplus production while preserving the estimated states.

For example, hold the predicted 2024 catch numbers fixed in the age-2
model with the fall survey at 0.8. January weights give 13,993 t and
midyear weights give 15,665 t. Across the 57 years, the median increase
in yield is 18.4%. This comparison isolates the weight change. Moving the
survey from 0.75 to 0.8 also changes the fitted abundance and catch numbers.

## Recruitment and juvenile limitations

The default fit retains the two surveys and a random walk for age-2
abundance. The `juveniles = TRUE` sensitivity uses all four surveys and
relates recruitment at age 0 to same-year spawning stock biomass (SSB)
with a Beverton–Holt curve (framework 2025/034, equation 2.26). It assumes
independent deviations. The fitted recruitment deviations show strong
serial correlation.

The table gives median absolute percentage differences from DFO estimates
across 1968–2024. We summed SSB, biomass and abundance over ages 2–14
and compared the number at age 2 in the same years. Every juvenile fit
gave zero fishing mortality at both ages in all 57 years.

| Surveys and recruitment model | SSB | Biomass | Abundance | Number at age 2 |
|---|---:|---:|---:|---:|
| Two, random walk at age 2 | 29.9% | 21.3% | 20.8% | 26.6% |
| Four, random walk at age 0, better of two starts | 28.3% | 21.6% | 21.6% | 29.8% |
| Four, Beverton–Holt at age 0 | 27.2% | 24.1% | 26.2% | 30.6% |

The four-survey random walk gave 2024 SSB estimates of 32,689 kt from
default starting values and 437 kt from a nearby fit. Both passed the
numerical checks. The latter had the lower negative log likelihood
(1,227.0 versus 1,245.8). DFO estimated 444 kt on the same ages.

The Beverton–Holt fit improved historical agreement for SSB, but agreement
declined for the other three quantities. Median differences at ages 0
and 1 were about 47%. In particular, the mortality model inherited from
the two-survey fit fixes natural mortality at age 1 at 0.311 per year.
DFO's estimate varies over time and reached 1.22 per year in 2024.

We also tried estimating natural mortality deviations from 1968 for ages
1–7 separately and ages 8–14 together in the Beverton–Holt model. This
fit produced implausibly high abundance. The Hessian failed the positive
definiteness check and the fixed-parameter covariance contained non-finite
values. We excluded that fit from the table and retained the age-2 model
for comparisons.
