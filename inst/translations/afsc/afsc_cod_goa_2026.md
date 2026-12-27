### Gulf of Alaska Pacific cod

The 2026 update of AFSC Model 24.0 starts in 1977 and includes age 0.
We use **2007–2025 and ages 1–10+**. Sampling of fishery age at length
begins in 2007.

**Reconstructing numbers at age.** For each fishery and the bottom-trawl
survey we pool age samples by length bin across years, weighting them by
sample size. Matching labels must cover at least 95% of a length composition.
The same label can refer to different lengths in the age samples and the
length compositions. We therefore interpolate age probabilities to the centres
of the 5 cm length bins and hold the endpoints fixed. The 2025 catch uses
age samples through 2024.

#### Curated model assumptions

| Component | AFSC Model 24.0 | tinyAM |
|---|---|---|
| Recruitment | Age-0 Beverton–Holt relationship, steepness 1, log SD 0.44 | Random walk in log recruitment at age 1 |
| Abundance | Deterministic survival starting before 2007 | Deterministic survival and exponential initial numbers |
| Fishing mortality | Three fisheries with size-based selectivity | One fishery with correlated random walks at age |
| Natural mortality | Estimated, with a higher rate during 2014–2016 | Same estimates treated as fixed inputs |
| Catch | Fleet biomass and separate composition likelihoods | Numbers from fleet-specific age proportions and catch weights, pooled after conversion |
| Surveys | Bottom-trawl and longline | Bottom-trawl only, with logistic catchability. Longline age compositions are missing. |
| Survey uncertainty | Separate errors for totals and compositions | A common multiplier on annual survey log SDs. Age observations share an estimated total but have independent errors. |

**Official comparisons.** We use January abundance, January biomass,
female spawning biomass and abundance-weighted fishing mortality over
ages 1–10+. The official comparison combines fishing mortality from all
three fleets. Published recruitment uses age 0, so we compare age-1
numbers in the same calendar year. We divide the Model 24.0 spawning
weight by the January stock weight to preserve the official calculation
of maturity and fecundity over lengths. We apply a female fraction of
0.5. Uncertainty in the official age-specific estimates was unavailable.
