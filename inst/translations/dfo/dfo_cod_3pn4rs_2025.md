### Northern Gulf cod (3Pn4RS): 2025 DFO assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | 1973-2024; ages 2-11+. | 1995-2024; ages 2-11+. | Restrict to the years with the translated Sentinel mobile age index. |
| N and recruitment | First-year abundance is estimated freely; age-2 recruitment has two mean periods and stationary AR(1) variation. | Free initial abundance in 1995; AR(1) recruitment with one mean for the post-1990 period. | The initial-state integration and pre-1995 history are omitted. |
| F | Age/year-correlated deviations around 16 age- and year-block means. | AR(1) age/year process around additive age-block and period means. | TinyAM uses a simpler mean surface and correlation structure. |
| M | Fixed age means plus AR(1) age/year deviations, grouped at ages 4-5, 6-7, 8-9 and 10-11+. | The documented baseline means with an AR(1) process; age 4 and age 5 have separate process blocks, then 6-7, 8-9 and 10-11+. | TinyAM requires supplied means to be constant within each process block; the source groups age 4 and 5 despite different means. The process also starts in 1995 rather than 1984. |
| Catch | Catch-at-age and censored catch observations are modeled with the Baranov catch equation. | Published catch-at-age fitted with lognormal observation error. | Censoring and the source catch likelihood are not reproduced. |
| Index | Six age-specific survey series with survey-specific timing and observation models. | Sentinel mobile only, with a separate q by age and approximate mid-July timing (0.54). | Five official index series and their observation weights are omitted; the retained index is relative mean fish per standardized tow. |
| Biology | Annual stock weights and female maturity are from separate upstream models. | Digitized annual fitted curves from Figures 90 and 70. | Values are approximate readings from published plots; empirical points are excluded. |
| Comparison | Published annual abundance, biomass, F, M, recruitment and SSB. | Compare annual SSB, recruitment, N, F and M over 1995-2024. | Source estimates are rounded and the model definitions differ. |

The fit uses package-default starting values. No official population estimates are used as inputs or starting values.
