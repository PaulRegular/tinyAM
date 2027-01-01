### Eastern Bering Sea Pacific cod

AFSC Model 24.1 covers 1977–2024 and ages 0–20+. The curated translation
focuses on **2000–2023 and ages 1–12+**, when active survey age data are
available. The survey lacks age compositions for 2020.

**Catch reconstruction.** We pool conditional age-at-length samples
across years, weighting each sample by its size. These data are inactive
in the official likelihood. We use this fixed key with annual length
proportions and the weight–length relation at 5 cm bin midpoints.
Lengths without a key remain unallocated.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Deterministic survival and early recruitment adjustments | Deterministic survival with free initial numbers |
| Recruitment | Age-0 entry, steepness 1 and fixed log SD 0.6908 | Independent age-1 recruitment with constant median and estimated SD |
| Fishing mortality | Annual intensity and changing length selectivity | Random walks with correlated increments across ages |
| Natural mortality | Fixed at 0.3866 | Same value |
| Survey | July 1 VAST abundance and marginal age proportions | Age indices reconstructed from these two inputs, with independent lognormal errors |
| Catchability | Scalar level and changing width of length selectivity | Rising logistic curve at age and a common annual random walk in log catchability |

**Biology.** We hold the official fitted weights fixed and apply maturity
at weight-equivalent length. Official abundance weights the age-12+ group.
The January 1 female biomass comparison uses the same maturity proxy and
a female fraction of 0.5. The native estimate integrates over length.

**Fishing mortality.** Rounded beginning- and midyear numbers limit
the precision of reconstructed mortality. We compare abundance-weighted
means and retain the official apical series separately.
