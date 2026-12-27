### British Columbia Yellowtail Rockfish, 2024

The official model covers 1935–2024 and separates males and females.
The pooled tinyAM model covers **1979–2018, ages 0–45+**, from the first
to the last trawl age sample. The
[research document source and appendices](https://github.com/pbs-software/pbs-synth/tree/16f1d4368ad7d3e854219ca1c2d9d6353252c861/models/sweave/2024/YTR/RD)
document the assessment cited in [DFO Science Advisory Report 2025/026](https://publications.gc.ca/collections/collection_2025/mpo-dfo/fs70-6/Fs70-6-2025-026-eng.pdf#page=7).

**Catch and surveys.** We expand age samples using annual biomass and
sex-specific midyear weights before pooling numbers by age. The catch
likelihood excludes 1981 and 1984 because age samples are unavailable.
The dashboard retains annual reported totals. Age observations within
a sample share a biomass total, but tinyAM treats errors as independent
and omits ageing error.

| Component | tinyAM treatment |
|---|---|
| Population | Deterministic survival, exponential initial abundance and independent recruitment deviations with fixed log SD 0.9. The official model uses Beverton–Holt recruitment. |
| Fishing mortality | One rising logistic curve with annual AR(1) effects. We compare abundance-weighted fishing mortality at ages 9–20. |
| Natural mortality | A single lognormal prior matches the official mean of 0.08 and SD of 0.024 for each sex. The official model bounds the rates between 0.02 and 0.20. |
| Surveys | Six NMFS, eight Queen Charlotte Sound and six West Coast Vancouver Island survey years. Each survey has its own logistic catchability and estimated error SD. |

We retain the aggregate survey SDs for reference. Most survey observations
at ages 31–45+ are zeros, which the lognormal
likelihood omits. The West Coast Vancouver Island catchability midpoint
is poorly determined. We retained deterministic survival because a trial
with independent cohort deviations failed numerical checks.

**Comparison.** We weight official mortality by abundance across sexes.
The January spawning biomass comparison uses the native point estimates
of female numbers and reproductive weights. The tinyAM estimate assumes
equal numbers of males and females at each age. This can inflate spawning
biomass relative to the same total abundance when fewer than half of
the mature fish are female.
