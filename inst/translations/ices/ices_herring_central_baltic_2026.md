### Central Baltic herring: Official 2026 ICES assessment

| Component | Official assessment | tinyAM translation | Main difference |
|---|---|---|---|
| Years and ages | 1974-2025, ages 0-8+; age 8 is the plus group. | Fit 1974-2025 and ages 0-8+. | The earlier assessment history is not modeled. |
| Recruitment and abundance | SS3 Beverton-Holt recruitment with autoregression; process SD fixed at 0.5. | Use the same curve family and fixed SD with an estimated AR1 correlation; keep age-0 recruitment. | tinyAM has a simplified stock-recruit and initial-population structure. |
| Fishing mortality | One commercial fleet; age selectivity is time-invariant with a logistic older-age pattern. | Use an AR1 F process and a logistic age mean. | tinyAM does not reproduce the SS3 likelihood or all selectivity parameters. |
| Natural mortality | Advice is an ensemble of three fixed-M scenarios. | Use the medium fixed-M surface. | One scenario does not reproduce the official ensemble. |
| Catch and survey | Catch-at-age and BIAS acoustic index; the survey reports October and has age-specific selectivity. | Retain catch and BIAS age values, estimate age-specific q, and use timing 0.8 as an October approximation. | Age-composition sample sizes and annual acoustic CVs were not recovered; the exact survey day is unknown. |
| Biology and outputs | Annual weights, maturity, aggregate SSB and age-0 recruitment are reported. | Use the tabulated source biology and compare SSB and recruitment. | Official age-specific N, F and M outputs are unavailable, so those comparisons cannot be made. |

The medium-M scenario is selected as a transparent single-model approximation to the official three-model ensemble. The BIAS timing value of 0.8 is an analysis assumption for October, not a value reported by ICES. Age-zero acoustic values are kept in the canonical database and omitted from the lognormal observation table because they are zero. The displayed M comparison is an input-consistency check, not an independent estimate. The fit uses package-default starting values.
