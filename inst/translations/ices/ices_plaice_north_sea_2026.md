### North Sea plaice

The curated tinyAM model covers **1957–2025 and ages 1–10+** in the North Sea
and Skagerrak. The 2026 ICES assessment reports forecasts for recruitment
and spawning biomass in 2026. The historical comparison ends in 2025.

**Spawning biomass.** We compare mature biomass at the start of the year
using annual stock weights. The mature fraction is zero at age 1, half at
ages 2–3 and one from age 4. The ICES 95% confidence intervals apply only
to the official estimates.

#### Curated model assumptions

| Component | ICES SAM | tinyAM | Interpretation |
|---|------|------|------|
| Abundance | Separate process variance for age 1 | Recruitment follows a random walk. Older cohorts have independent survival deviations. | Initial abundance declines exponentially with age. |
| Fishing mortality | Annual changes correlated across ages, with ages 9 and 10+ sharing one value | Correlated random walks with one SD across nine states | Mean fishing mortality covers ages 2–6. |
| Natural mortality | Age-specific values from the 2022 benchmark | Same values every year | Agreement reflects a shared input. |
| Catch | Combined landings and discards at age | One catch series with one error SD | The published total includes half the mature catch from Division 7.d in the first quarter. |
| Surveys | Five series with shared catchabilities and varying error correlations | Catchability by survey and age, one error SD per survey | The report leaves some survey assignments uncertain. |

**Survey timing.** The fit uses 0.125 of the year for IBTS Q1 and 0.75 for
BTS-Isis, BTS-IBTS Q3, SNS1 and SNS2. These fractions are approximate.
The report gives no index units, so we kept the published scales.
