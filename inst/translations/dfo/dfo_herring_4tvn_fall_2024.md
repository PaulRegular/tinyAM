### Southern Gulf fall-spawning herring: detailed assessment to 2023

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years | Population estimates cover 1978-2023; CPUE, acoustic and RV indices have shorter series. | Fit 1978-2023 with all available indices. | The population period follows the official assessment; indices enter only in observed years. |
| Ages | Ages 2-11+, with age 11 as the plus group. | Retain ages 2-11+. | The model age range and plus group are preserved. |
| N | Recruitment enters at age 2; older fish survive with cohort structure. | Random-walk recruitment, IID N deviations and exponential initial abundance. | tinyAM does not reproduce the source's initial-state integration and likelihood. |
| F | Three regional populations with fishery selectivity and time-varying F. | One population with a correlated random walk in age-specific F. | Regional populations and source selectivity are pooled or simplified. |
| M | Estimated log-M random walks for ages 2-6 and 7-11+, with a 0.2 initial mean and 0.075 increment SD in the documented methods. | Two age-blocked AR1 processes centered on 0.2 with estimated process variation. | Stationary AR1 dynamics do not reproduce the source random walks or fixed increment SD. |
| Catch | Fixed- and mobile-gear catch-at-age by region. The 2024 mobile table repeats fixed-gear values. | Sum fixed-gear catch-at-age across regions; the suspect mobile table is excluded. | This is a documented subset of removals, not a reconstructed total catch. |
| Indices | Regional fixed-gear CPUE, fall acoustic age index, and September multispecies RV age index. | Preserve three regional CPUE series plus acoustic and RV series with separate q and SD levels. | The three regional CPUE series index one pooled tinyAM population. |
| Timing | CPUE and acoustic observations are collected in fall; RV sampling is in September. | Use approximate fractions 0.8 for CPUE/acoustic and 0.75 for RV; SSB is timed to August 1 (212/365). | Exact annual survey dates are not supplied in the source tables. |
| Weights and maturity | Beginning-year weights derive from fixed/mobile commercial weights; ages 4+ are mature. | Average available gear-region weights, interpolate gaps, apply the adjacent age-year geometric mean, and use knife-edge maturity at age 4. | Regional/gear pooling and edge-year weights are approximate. |
| Comparisons | January 1 N and F, August 1 biomass and SSB, recruitment at age 2. | Compare N, F, recruitment, August 1 SSB, and Fbar; biomass-at-age and total biomass are marked approximate because of timing. | No numerical age-specific M output or source uncertainty is available. |

The official assessment fits North, Middle, and South populations separately. tinyAM uses one pooled population. Catch includes only fixed-gear observations because the 2024 mobile-gear table duplicates fixed-gear catch values. The regional CPUE series remain separate and receive separate catchability levels, but they are all linked to the pooled population.

The acoustic age-index values are in thousand fish, as clarified by DFO Research Document 2016/060, Table 16. CPUE and RV observations retain their number-per-net-haul and mean-number-per-tow scales. The observation likelihoods, source selectivity, and M process are simplified.

Weights are pooled from available regional and gear-specific input rows because the source model uses regional weight surfaces and tinyAM has one population. The official fitted August 1 biomass-at-age is not directly comparable with tinyAM's annual biomass-at-age; August 1 SSB is compared using the source's ages 4+ maturity convention.

The 2026 assessment is recorded separately as summary-only. Its revised acoustic-biomass series is not mixed into this 2024 translation.
