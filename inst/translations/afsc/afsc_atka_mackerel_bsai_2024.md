### Bering Sea and Aleutian Islands Atka mackerel

The 2024 update of AMAK Model 16.0b covers 1977–2024 and ages 1–11+.
We fit **1990–2023 and ages 2–11+** because early catch-at-age rows are
incomplete, age-1 catch is missing and the 2024 totals lack age compositions.

**Survey catchability.** The Aleutian Islands bottom-trawl survey uses
time-invariant selectivity in both models. AMAK permits a dome-shaped
curve, normalizes ages 4–10 and shares selectivity at 10+. In tinyAM,
catchability increases or stays constant to age 7 and then levels off.
This stabilizes estimates at older ages. We omit the prior on scalar
catchability.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Deterministic survival and equilibrium initial numbers | Deterministic survival with free initial numbers |
| Recruitment | Age-1 Beverton–Holt relationship, steepness 0.8 | Independent age-2 recruitment with constant median and estimated SD |
| Fishing mortality | Annual intensity and changing selectivity, shared at ages 10+ | Logistic mean and log deviations correlated across ages and years |
| Natural mortality | Fixed at 0.3 | Same value at all ages |
| Catch | Biomass with 5% CV and separate age composition | Reconstructed numbers with one estimated lognormal SD |
| Survey errors | Biomass CVs and separate multinomial age compositions | One multiplier on annual log SDs derived from the CVs, without composition covariance |

**Biology.** We retain separate population, catch and survey weights,
the 0.5 female fraction, survey time 6.5/12 and August 1 spawning.
The common-age female biomass comparison uses rounded official numbers
and fishing mortality. The original age-1+ biomass and intervals remain
separate.
