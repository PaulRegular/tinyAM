### British Columbia Canary Rockfish, 2022

The DFO assessment (Run 24.01) models both sexes from 1935 at ages 0–60+.
The tinyAM fit covers **1977–2022 and female ages 1–40+**. The 40+ group
retains weights and maturity through age 60+.

**Catch and indices.** We convert biomass to numbers using the sampled
age composition and weights of both sexes before selecting females.
The pooled trawl and other catch uses the trawl composition. Years without
trawl age samples, including 2018–2022, have no catch observations in the
likelihood. The official model uses the annual catch totals.

| Component | DFO stock assessment | tinyAM representation |
|---|---|---|
| Population | Equilibrium initialization and age-0 Beverton–Holt recruitment | Exponential initial abundance and independent age-1 recruitment deviations with the same log SD of 0.9 |
| Fishing mortality | Two fleets with separate selectivity and Pope catches | One rising logistic mean with correlated AR(1) deviations and Baranov catches |
| Natural mortality | Female M has a bounded normal prior with mean 0.06 and SD 0.018 | A constant log M has a normal prior with mean log(0.06) and SD 0.3 |
| Surveys | Six surveys and commercial catch rates | QCS, WCVI and NMFS surveys with separate logistic catchability curves and estimated log SDs |

Only QCS, WCVI and NMFS have survey age samples. We omit the other
indices because their biomass totals alone cannot establish numbers at age.
The data retain the published survey log SDs for aggregate indices.
The age-specific likelihood estimates its own SDs and assumes independent
errors for ages that share the same biomass total. It omits ageing error.

**Spawning biomass.** January female biomass uses reproductive weights
with maturity starting at age 10. We apply no further sex ratio adjustment.
The official intervals summarize the public subset of 500 posterior draws.
The age-0 recruitment series for both sexes cannot directly measure
female recruitment at age 1.
