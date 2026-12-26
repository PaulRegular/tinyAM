### Irish Sea plaice: Official 2026 ICES assessment

The Official SAM assessment fits 1981–2025 at ages 1–8+, with age 8 as the plus group. The native fitted object supplies N-at-age, F-at-age, fixed M, SSB, recruitment, and other fitted summaries. tinyAM uses the same historical years, ages, fixed M, weights, and maturity.

| Component | Official assessment | tinyAM translation | Difference |
|---|---|---|---|
| Catch | One commercial dead-catch series at age; two year-age cells are missing. Discard survival is 40%. | Keep the fitted catch series, including missing cells. | The cached input data are pre-adjustment; canonical catch is the final fitted series after the TAF survival adjustment. |
| Surveys | Age-specific UK BTS Q3 index at ages 1–7; aggregate NIGFS-WIBTS Q1/Q4 SSB indices. | Fit UK BTS Q3 with q by age. | The two NIGFS indices have no age composition, so they are omitted from tinyAM. The UK BTS scale multiplier is unresolved. |
| N, F, and M | SAM uses random-walk recruitment and a shared survival variance at older ages, age-correlated random-walk F, age-7/8 shared F state, and fixed age-specific M. | Use random-walk recruitment, IID cohort deviations and integrated initial states. Share the correlated F random walk at ages 7-8. | Fixed M is an input check. |
| Biology and SSB | Fixed maturity, discard-adjusted stock weights, and zero pre-spawning F and M. | Use the same biological surfaces and SSB timing. | No biological values are substituted. |
| Comparisons | The fitted object supplies N/F at age and aggregate SSB, recruitment, total biomass, and Fbar. | Compare N/F at age, abundance, SSB, and recruitment. | Recalculate a common abundance-weighted F from each model. The original SAM mean is arithmetic. |

The Q1 and Q4 aggregate biomass indices remain in the canonical database, but tinyAM's current index likelihood requires age-specific values and no age allocation is inferred.
