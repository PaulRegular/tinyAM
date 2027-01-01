### Celtic Sea common sole: 2026 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | 1971-2025, ages 1-10+, with age 10 as the plus group. | Fit the same years and ages. | The source grids are retained. |
| N and recruitment | SAM uses a random walk on log age-1 abundance; N-at-age is reported. | Integrated initial states, IID cohort innovations and a separate random walk for recruitment. | A single process SD applies across older ages. |
| F and M | AR(1) F structure, Fbar ages 3-8 and M fixed at 0.1. | Age-correlated F increments, one state for ages 8-10+ and fixed source M. | The oldest ages share a state to reduce the number of F paths. The exact source age grouping was unavailable. |
| Catch | Catch numbers-at-age and catch weights-at-age; the SAM configuration omits ages 1 and 2 before 2004. | Omit those catch cells and estimate separate log SDs at ages 1-2 and 3+. | Canonical source values remain unchanged. |
| Indices and q | Five commercial beam-trawl biomass indices and the UK(E&W)-BTS-Q3 age-specific index at ages 1-5. | Fit the age-specific BTS-Q3 series with age-specific q; retain commercial indices in the database only. | tinyAM's current direct index likelihood cannot represent the aggregate biomass series faithfully. |
| Biology and SSB | Annual stock weights, maturity by age, and fixed M. | Use the reported stock weights, maturity and M. | The report's exact SSB timing is not clear; tinyAM uses a start-of-year default. |
| Outputs | N-at-age and F-at-age are reported; recruitment, total biomass, SSB, catch and Fbar include low/value/high values. | Compare N/F and available aggregate series. | The low/high level is not identified in the table; age-specific uncertainty is unavailable. |

The Q3 timing of 0.625 is a midpoint assumption for tinyAM, not a reported source-model setting. The five commercial biomass series are retained on their native scales because the report does not state physical units.
