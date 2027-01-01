### Eastern Bering Sea pollock

The curated model and AFSC Model 23.0 both cover **1964–2024 and ages
1–15+**. The report pools abundance at ages 10 and older. For that
comparison we sum tinyAM ages 10–15+. Biomass uses ages 3 and older.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Annual recruitment, penalized initial ages and deterministic survival | Log recruitment random walk, exponential initial numbers and deterministic survival |
| Fishing mortality | Annual intensity and changing age selectivity | Random walks with correlated increments across ages |
| Natural mortality | Fixed at 0.9, 0.45 and 0.3 for ages 1, 2 and 3+ | Same values |
| Catch | Biomass and weighted age compositions | Reconstructed numbers using catch weights and one lognormal SD. We omit catches below 20 fish to match rounded zeros in the report. |
| Bottom-trawl survey | VAST biomass with covariance across years and separate age composition | Midyear index at age from biomass, survey weights and age proportions |
| Acoustic-trawl survey | Separate age-1 recruitment index and age-2+ compositions | One age-specific index. Both models omit age 1 in 2024 because its relative uncertainty exceeded 40%. |
| Survey selectivity | Changes over time | Separate static logistic curves, catchability levels and observation SDs |

**Coverage.** No 2024 fishery age composition was available. We omit
historical catch rates and vessel-of-opportunity indices without age
compositions. Reconstructed age observations have independent lognormal
errors, so the biomass covariance and composition weights are lost.

**Spawning biomass.** Both series use stock weights, maturity scaled by
0.5 and spawning at year fraction 0.25. Official fishing mortality at
age comes from the source code and saved parameters. Its uncertainty is
unavailable.
