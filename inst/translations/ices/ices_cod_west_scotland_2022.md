### West of Scotland cod: final standalone 2022 assessment

**Earlier exploratory fit: severe scale and identifiability problems.** The earlier source-start retry passed numerical checks but gave extremely large abundance, near-zero F and many highly correlated parameters.

This is the historical Division 6.a assessment. It was merged into the broader Northern Shelf assessment in 2023 and is not an additional independent contemporary stock.

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | 1981-2021; ages 1-7+. No 2022 intermediate-year survey. | Same historical grid and plus group. | None. |
| N and recruitment | Random-walk age-1 recruitment; independent older-age survival errors share one SD. Separate initial latent N at every age. | Use random-walk recruitment, IID cohort deviations and latent initial states at every age. | The first-year N and recruitment states have no transition density. |
| F | Correlated temporal random-walk increments; ages 1, 2 and 3 distinct, ages 4-7 share one state. Age 1 has a separate process SD. | Fit correlated F random walks with ages 4-7 sharing a state, a distinct SD for age 1 and mean ages 2-5. | The documented state and variance groupings are retained. |
| M | Fixed annual age-specific Lorenzen M, based on the source smoothed stock weights. | Supply the same complete M surface. | No estimated M process. |
| Catch | Lognormal residual catch includes landings and discards; SD groups are age 1, ages 2-6 and age 7+. SD doubles from 2006. | Same observations, SD groups and relative precision. | SAM also estimates annual catch-scaling factors in 1995-2006; tinyAM omits that correction. |
| Indices and q | Five surveys with independent lognormal residuals, survey-specific SDs, age-sharing q keys and relative precision for the two current Scottish surveys. | Retain all five series, q sharing, SD sharing, precision weights and timing. | Scottish rates are per hour; Irish rates remain per minute. |
| Biology | Annual stock/catch weights, maturity and fixed M; zero pre-spawning fractions. | Retain source biology and calculate mature biomass at time zero. | Source biological smoothing is treated as fixed. |
| Comparisons | N, F, SSB, recruitment, biomass and arithmetic Fbar. | Compare matched ages and units; recalculate population-weighted Fbar for both models. | Native outputs remain available separately; derived totals have no invented uncertainty. |

Catch and index observations are unchanged. In particular, the fitted SAM catch-scaling factors are never used to adjust the tinyAM observations. The source's missing 2021 catches at ages 1 and 2 remain missing, and zeros are omitted by the lognormal observation model.
