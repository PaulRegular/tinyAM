# Northern cod (2J3KL) source review: tinyAM translation notes

These notes extend the [original SAIO review](https://github.com/PaulRegular/saio/blob/4b347a10b95e8d1f9b3d34156bf58ed63c82f775/source_reviews/dfo_cod_2j3kl.md)
with checks against the 2025 NCAM inputs and fits to SAIO release
`saio-2026-12-23-digitization`. The [recipe](../../../inst/translations/dfo/dfo_cod_2j3kl_2025.R)
defines the current comparison and the option to omit Smith Sound.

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

## Biomass and yield

Table 9 gives January stock weights for population biomass, spawning
biomass and the Smith Sound conversion. Table 10 gives midyear catch
weights for yield. The [2025 NCAM calculations](https://github.com/PaulRegular/NCAM/blob/3f5bf3bafab2c5b58d64843141851856c9c79872/src/NCAM.cpp)
apply these weights to abundance and predicted catch numbers respectively.

The original comparison used January weights for both purposes. The
likelihood uses catch numbers, so changing only catch weights leaves
the fitted historical states unchanged. For example, 2024 predicted
yield rises from 14,144 t to 15,834 t. Annual surplus production changes
by the same amount as yield in years with a following biomass estimate.

## Survey timing and age range

The translation retains the SAIO fall survey timing of 0.75 to reproduce
the manuscript comparison. The 2025 NCAM inputs use 0.8. In a separate
trial at 0.8, 2024 SSB changed from 451,595 t to 445,016 t. Agreement
with the official estimates over 1968–2024 changed little overall.

We retained ages 2–14. Trials adding the Fleming and Newman Sound surveys
fixed fishing mortality at ages 0 and 1 at zero. The random walk at age 0
gave very different abundance estimates from different starting values.
Beverton–Holt recruitment improved agreement for SSB but reduced agreement
for age-2 and total abundance. A trial with annual natural mortality
deviations starting at age 1 failed the Hessian and covariance checks.
The trial settings and results are archived in Git at `0b1e4f78`.
