### Celtic Sea haddock: 2026 ICES assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | SAM fits 1993–2025 at ages 0–8+, with age 8 as the plus group. | Fit the same years and ages. | The source grid is retained. |
| N and recruitment | Recruitment at age 0 follows a log random walk. Ages 1-8 share a survival variance. | Fit random-walk recruitment and IID cohort deviations with a shared SD for ages 1-8. Integrate all initial abundance states. | The first-year states have no transition density. |
| F | F follows a temporal random walk with AR(1) age correlation; ages 7 and 8 share a state, and age-0 F is fixed at zero. Fbar is the arithmetic mean over ages 3–5. | Set F to zero at age 0. Fit correlated F increments over six single ages and a shared age 7-8 state. Average F over ages 3-5. | The translated mean uses abundance weights. The reported mean is arithmetic. |
| M and biology | M is fixed by age. Annual stock, catch, landings and discard weights and fixed maturity are supplied. | Use the same M and native stock-weight and maturity surfaces. | Zero pre-spawning F and M fractions are retained. |
| Catch | Combined landings and discards in thousands of fish, with relative precision weights. | Omit zero catches as in the SAM log likelihood. Scale the shared observation SD by the inverse square root of the source weight. | SAIO retains the 35 zeros, including every age-0 catch. The SD multiplier approximates SAM's weighting. |
| Survey and q | One VAST-standardized French–Irish Q4 index covers ages 0–7 at sampling time 0.875; q is age-specific. | Retain the native index scale, timing and age-specific q; estimate two observation SD groups for ages 0–5 and 6–7. | The index physical unit is unresolved, and tinyAM does not reproduce the full SAM likelihood. |
| Outputs | SAM reports N, F, recruitment, SSB, total biomass and Fbar. | Compare N/F-at-age and the available aggregate quantities. | Total abundance is derived from SAM N-at-age and has no uncertainty. |
