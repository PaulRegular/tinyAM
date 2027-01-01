### Northern cod (2J3KL)

The curated tinyAM model covers **1968–2024 and ages 2–14**. DFO's 2025
xteNCAM assessment covers 1954–2024 and ages 0–14.

**Recruitment** corresponds to DFO abundance at age 2. Compare abundance,
biomass and spawning biomass over ages 2–14 and mean mortality over ages 5–14.
DFO's rounded age tables (19–24) provide no standard errors.

#### Curated model assumptions

| Component | DFO xteNCAM | tinyAM | Interpretation |
|---|------|------|------|
| Recruitment | Beverton–Holt at age 0 | Random walk at age 2 | Survival through the first two years affects age-2 numbers. |
| Survival | Age-structured state-space model | Exponential initialization, then deterministic survival | No additional abundance deviations after recruitment. |
| Fishing mortality | Correlated across ages and years | Independent random walks by age | Persistence over time is retained. Correlation across ages is lost. |
| Natural mortality | Age, year and capelin effects | Fixed baseline with correlated deviations by age block from 1984 | Estimating the baseline and deviations together was unstable. The capelin effect is omitted. |
| Catch | Age composition and bounds on landings | Lognormal errors on numbers at age | The fit omits the bounds and treats zeros as missing. |
| Surveys | Includes sentinel and juvenile surveys | Fall research vessel (RV) and Smith Sound surveys only | RV catchability is shared from age 6. An adjustment for 1995–2007 approximates offshore availability. |
| Biomass and yield | Separate stock and catch weights | January stock weights for biomass and midyear weights for catch, with annual female maturity | The published weight tables are rounded. |

**Forecasts.** The natural mortality baseline uses the median of DFO's annual
mean estimates over the full series. For hindcasts, use a baseline available at each forecast date.

**Survey timing.** The curated comparison uses the fall survey timing
in SAIO (0.75 of the year). The 2025 NCAM model uses 0.8.

**Juvenile surveys.** We retained ages 2–14 after trials with the Fleming
and Newman Sound surveys. With a random walk for recruitment at age 0,
spawning biomass was sensitive to starting values even with fishing mortality
fixed at zero for ages 0 and 1. A trial with annual variation in natural
mortality from age 1 failed numerical checks.

**Smith Sound.** We reconstructed numbers at age from acoustic biomass, age
samples and beginning-of-year stock weights for seven years (1995 and 1998–2003).
The conversion includes age-1 fish in the sample mean weight before we
select the modelled ages.
Catchability by age absorbs local availability. DFO models the inshore population explicitly.
