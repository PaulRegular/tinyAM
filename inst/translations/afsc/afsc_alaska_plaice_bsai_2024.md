### Alaska plaice

AFSC Model 24.1b covers 1975–2024 and ages 0–25+, separately by sex.
We fit both sexes together over **2000–2023 at ages 5–25+**. Fishery age
samples are available only for 2000, 2002 and 2003. The last survey age
sample is from 2021.

**Observation reconstruction.** We use total biomass, joint age and sex
proportions and the official midyear weights to calculate numbers before
pooling sexes and restricting ages. We fit separate lognormal errors for
the catch and the midyear survey. The fit omits length compositions and
ageing error.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Deterministic survival by sex | Deterministic survival and free initial abundance |
| Recruitment | Age-0 entry, fixed steepness 1, log SD 0.4243 | Independent age-5 recruitment with estimated SD |
| Fishing mortality | Annual intensity and static selectivity by sex | Independent random walks by age |
| Natural mortality | Fixed at 0.13 for both sexes | Same value |
| Survey calibration | Fixed catchability exp(0.182322) and sex-specific selectivity | Divide survey numbers by the fixed calibration and fit one rising logistic curve with asymptote 1 |

**Spawning biomass.** We hold growth-derived weights fixed and assume
equal numbers by sex when calculating population weights and effective
female maturity. The January 1 comparison uses sex-specific official
numbers at the modeled ages. Changing sex ratios can affect agreement.

Earlier fits from both default and source-based starts failed convergence
checks. Inspect the diagnostics before interpreting estimates.
