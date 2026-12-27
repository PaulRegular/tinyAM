### Northeast Arctic beaked redfish: JRN-AFWG 2026 SCAA

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | 1992-2025, age-2 recruitment and population ages 2-19+ with older cohorts. | 1992-2025, ages 6-19+. | The published fixed weights and maturity begin at age 6; the source framework treats ages below 6 as immature. The age-6 entry is not biological age-2 recruitment. |
| N | AR1 age-2 recruitment, deterministic cohort survival and explicit older-age states. | AR1 age-6 entry and free initial abundance at ages 7-19+. | Age-2 recruitment and survival through ages 2-5 are not estimated by tinyAM; the shifted age-6 entry approximates that boundary. |
| F | Separate demersal and pelagic annual components and selectivity; fixed M = 0.05. | One aggregate-fishery AR1 F process; the same fixed M on ages 6-19+. | The fishery-specific processes are collapsed; only the official total catch-at-age is used once. |
| Catch | Fleet catch-at-age, catch weights and total catch. | Total catch-at-age for ages 6-19+, with one lognormal error scale. | The pelagic series is a subset of total catch and is omitted to avoid double counting. Catch-weight likelihoods are omitted. |
| Indices | Russian autumn cohort survey, ecosystem and winter age indices, plus deep-pelagic age proportions. | Ecosystem and winter number indices for ages 6-15, with survey-specific quadratic age effects on log q. | Cohort-based Russian observations and unavailable deep-pelagic proportions are omitted. The framework describes high selectivity for young ages and lower selectivity at older ages; the tinyAM trend allows a declining q with age. |
| Survey q/selectivity | Survey scaling and age-specific selectivity; the ecosystem and winter surveys have high selectivity for young fish that declines at older ages. | Estimate a separate quadratic log-q curve for each survey. | This is a compact approximation to the source's survey-specific age-selectivity curves. |
| Biology and SSB | Fixed M, stock weights and model-input maturity; age-2 to 5 are immature. | Published fixed biology for ages 6-19+, with January-start SSB. | The 19+ group uses published mean weight and maturity; native older-cohort detail is unavailable. |

We compare spawning biomass at ages 6–19+ using the published numbers,
weights and maturity at those ages. Pooling older fish at 19+ can change
their contribution to spawning biomass. The age restriction also prevents
comparisons of age-2 recruitment, total abundance and total biomass.
