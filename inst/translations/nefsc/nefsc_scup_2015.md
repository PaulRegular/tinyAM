### Scup (Mid-Atlantic and New England)

The 2015 NEFSC assessment (ASAP run S60_BASE_18) covers 1963–2014.
The curated tinyAM fit starts in **1984**, when catch numbers at age become
available. Both models use ages **0–7+**.

**Catch.** We kept commercial and recreational landings and discards as four
separate series. We counted all commercial discards and 15% of recreational
discards as dead removals.

#### Curated model assumptions

| Component | NEFSC ASAP | tinyAM | Interpretation |
|---|------|------|------|
| Catch | Separate totals and age compositions by fleet | Lognormal errors on numbers at age | All four series share one observation error SD. |
| Recruitment | Age-0 recruits and cohort survival | Independent recruitment around a constant mean | Survival determines subsequent abundance without additional deviations. |
| Fishing mortality | Selectivity changes in time blocks | Mean by fleet and age with correlated annual deviations | Fleets share process parameters but vary independently. |
| Natural mortality | Fixed at 0.20 per year | Same at all ages and years | Agreement checks the input only. |
| Surveys | Total indices and age compositions | Positive numbers per tow at age from the NEFSC and CTDEEP fall trawls | Catchability varies by survey and age. Each survey has one error SD. |
| Body weight | Annual fishery weights through age 10 | Catch-weighted average for ages 7–10 | All fleets share the weights. We interpolated the 1999 value because catches at these ages were zero. |

**Survey coverage.** The CTDEEP survey adds information on older fish.
It recorded positive catches at age 7+ in 13 years, compared with seven
years for the NEFSC survey.

**Spawning biomass (SSB).** The age-specific comparison uses official abundance
and mortality, translated weights, annual maturity and survival to a June
spawning midpoint. The 7+ weights and spawning date make this comparison
approximate. The directly reported aggregate SSB remains available separately.
