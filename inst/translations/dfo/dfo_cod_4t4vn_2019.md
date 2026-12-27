### Southern Gulf of St. Lawrence cod, 2019

DFO reports recruitment at age 2. The published landings series starts
at age 3, so tinyAM estimates recruitment at age 3 and covers **1971–2018,
ages 3–12+**. Treat the two recruitment series as different quantities.

| Component | Official assessment | tinyAM representation |
|---|---|---|
| Catch | Biomass and age proportions fitted separately | Landings numbers at age serve as a proxy for catches |
| Recruitment | Spawning biomass two years earlier and autocorrelated variation | Random walk with deterministic survival of older cohorts |
| Fishing mortality | Fully recruited mortality and period-specific logistic selectivity | Separate means at ages 3–4, 5–6, 7–8 and 9–12+ with correlated AR(1) deviations |
| Natural mortality | Random walks at ages 2–4, 5–8 and 9+ with initial priors and fixed log increment SD 0.075 | Random walks at ages 3–4, 5–8 and 9+ with supplied baselines 0.65, 0.15 and 0.15 |

The 1971 mortality levels have no prior penalty. We estimate the SD of
annual changes in log M from 1972 onward. Direct fits were unstable, so
we initialize the walks from a fit with independent mortality deviations.
The dashboard expands the reported terminal mortality
estimates at ages 5–8 and 9+ across the corresponding modeled ages.

**Surveys.** We use the September research vessel survey and August mobile
Sentinel survey at approximate year fractions 0.75 and 0.625. We omit the
longline survey and the 1980, 1985 and 2003 research vessel indices.
We interpolate research vessel weights for 1980 and 1985 and use age-11
weights for the 12+ group.
