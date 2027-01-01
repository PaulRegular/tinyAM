### Northern Shelf haddock, 2026 assessment

The fit covers **1972–2026 and ages 0–8+**. Both surveys retain their
reported timing, index scales and relative precision. Catch ends in 2025.

#### Curated model assumptions

| Component | tinyAM representation of the SAM assessment |
|---|---|
| Abundance | Recruitment follows a random walk. Initial abundance at all ages is integrated without a first-year density. Independent survival deviations share one SD at ages 1–7 and have a separate SD at 8+. |
| Fishing mortality | Log fishing mortality follows random walks with changes correlated across ages. |
| Natural mortality and biology | The fit uses official natural mortality, stock weights, maturity and spawning at the start of the year. The reporting grid repeats 2025 catch weights in 2026. There is no observed yield for 2026. |
| Observation errors | Catch and survey observations are independent on the log scale. They use the official age-specific SD groups. |
| Catchability | Baseline catchability varies by survey and age. The model estimates separate powers of abundance for Q1 at age 1 and Q3+Q4 at ages 0 and 1. |

**Mean fishing mortality.** Both series in the comparison use ages 2–4,
weighted by each model’s abundance at age. The published SAM mean is
arithmetic. See the [native model checks](https://github.com/PaulRegular/tinyAM/tree/main/analysis/sam_equivalence#northern-shelf-haddock-2026)
for the likelihood and reporting comparisons.
