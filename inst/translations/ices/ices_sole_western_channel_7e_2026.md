### Western English Channel common sole: 2026 ICES XSA assessment

| Component | Official assessment | tinyAM translation | Main difference |
|---|---|---|---|
| Years and ages | XSA fitted through 2025, ages 2-12+, with age 12 as the plus group. | Fit the same years and ages. | 2026 aggregate recruitment and SSB are forecasts and are excluded from model fitting. |
| Catch and population | XSA treats landings numbers-at-age as input to the survivor equations. | Fit the same catch-at-age values in tinyAM's catch observation model. | tinyAM estimates population states with a likelihood on catch, rather than treating catch as the XSA accounting input. |
| N, F and M | XSA estimates N/F through its survivors analysis and fixes M at 0.1 per year. | Estimate initial abundance freely and use deterministic cohort survival, random-walk age-2 recruitment, AR(1) F and fixed M=0.1. | The process model and catch likelihood are structural approximations to XSA. |
| Tuning series and q | Four lognormal series; ages 3-11, with q plateauing at age 7. XSA applies a 15-year tricubic time taper. | Retain all four series, separate q and observation SD by series, and share q from age 7 onward. | tinyAM does not apply XSA's temporal taper; zero index cells are omitted from its lognormal fit. |
| Survey timing | Source timing windows are 0-1 for UK-CBT/UK-COT, 0.1-0.25 for Q1SWBeam, and 0.7-0.75 for FSP. | Use the window midpoints: 0.5, 0.175, and 0.725. | These are point-time approximations to source windows. |
| Biology and outputs | Annual stock weights, age-specific maturity, fixed M, N/F-at-age, and aggregate recruitment, biomass, SSB and Fbar. | Use source biology and compare available N/F and aggregate series. | Age-specific output uncertainty is not published; native Fbar is unweighted, while the dashboard's common-definition Fbar is N-weighted. |

The source tuning file stores effort followed by catch numbers-at-age. The canonical database retains both source fields and reconstructs each index as catch-at-age divided by effort. Index values outside the official fleet year/age ranges, the Q1 2022 series, zero-effort rows, and zero-valued index cells are not passed to tinyAM. These choices are documented approximations; source rows remain unchanged. The fit uses package-default initialization without source-based starts.
