### North Sea Norway pout

The 2026 ICES SESAM benchmark covers quarterly population dynamics from
1984 to 2025. The curated tinyAM model uses **annual observations from
1984 to 2024 at ages 0–3+**. Catch observations end in Q3 of 2025.

**Recruitment.** Age-0 fish enter the quarterly model in Q3. We use Q3
abundance and weight for recruits and Q1 values for older ages. We compare
recruitment separately because Q1 age-0 abundance precedes recruitment.

#### Curated model assumptions

| Component | ICES SESAM | tinyAM | Interpretation |
|---|---|---|---|
| Abundance | Quarterly variation grouped at ages 0–2 and 3+ | Random-walk recruitment, independent annual survival deviations and free initial abundance | Age 3+ has a separate survival SD. The fit uses default starting values. |
| Fishing mortality | Correlated quarterly random walks with two variance groups | Correlated annual random walks with a common SD | Annual increments omit adjustments for large quarterly changes. Mean fishing mortality covers ages 1–2. |
| Natural mortality | Fixed quarterly North Sea SMS rates, with the 2022 pattern carried forward | Fixed annual exposure by age | We sum one quarter of each rate over Q3–Q4 for recruits and all quarters for older ages. The same rule gives annual fishing mortality for comparison. |
| Catch | Quarterly numbers at age | Annual sums with three error SDs | Groups cover age 0, ages 1–2 and age 3+. |
| Surveys | Five series with shared catchability and error parameters | Age-specific indices with the recovered groups | Survey times are 0.125 in Q1 and 0.625 in Q3. We omit the grouped IBTS observation for ages 2–3+. |
| Spawning biomass | Beginning-of-quarter abundance and stock weights | Q1 inputs and official maturity at age | Age-0 maturity is zero. We compare Q1 spawning biomass. |

**Survey coverage in 2025.** The reported IBTS other-countries Q3 records
remain unresolved in the fitted source object. We did not infer these
observations.
