### Eastern English Channel plaice: Official 2026 ICES assessment

| Component | Official assessment | tinyAM translation | Main difference |
|---|---|---|---|
| Years and ages | Fit through 2025; ages 1-7 with age 7 as the plus group; 2026 recruitment and SSB are forecasts. | Fit 1980-2025, ages 1-7. | The forecast year is shown as official context, not fitted as a historical year. |
| Recruitment and N | Age-1 recruitment and cohort abundance follow the SAM process structure. | Use random-walk recruitment, IID cohort-survival innovations and integrated initial abundances. | One shared SD describes survival innovations at older ages. |
| F and M | SAM has an age-correlated F random walk, shares the age-6/7 F state, and uses fixed age-specific M. | Use correlated F random walks with one age-6/7 state and the same fixed M input. | Correlation applies across the six ordered F states. |
| Catch and indices | One aggregate catch-at-age stream; age-specific UK BTS Q3 and FR GFS Q4 indices. | Keep native age-specific observations, use separate survey q patterns and SDs. | Index scaling is not stated; SAM uses survey-specific q and observation variance sharing. |
| Biology and SSB | Annual stock/catch/landings/discard weights, fixed maturity, and start-of-year SSB timing. | Use the archived biology surfaces and zero pre-spawning mortality. | No biological surfaces are substituted. |
| Comparison outputs | SAG reports recruitment, SSB and Fbar, with 95% intervals. | Compare age-1 recruitment and start-of-year SSB; show Fbar as non-equivalent. | Official N-at-age, F-at-age and total abundance are unavailable. The local pinned SAM refit did not reproduce the published SAG estimates, so its state estimates are not reported as official. |

A previous retry used N, F and survey q from a local refit of the pinned SAM model as starting values. The local SAM refit does not reproduce SAG's published aggregate estimates and is not treated as an official output source. Catch data and model inputs come from the public SAM archive; annual catch-at-age totals agree with SAG catches to rounding. Fbar is retained as an FYI comparison only: ICES reports an unweighted ages 3-6 mean, while tinyAM reports abundance-weighted F. The archive configuration also says fbarRange=3 7, so the published reporting definition is kept and the discrepancy is noted in the source review.
