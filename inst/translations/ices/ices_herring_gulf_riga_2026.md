### Gulf of Riga herring: official 2026 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | 1977-2025, ages 0-8+; age 8 is the plus group. | Fit the full 1977-2025 and 0-8+ grid. | The historical model grid is retained. |
| N and recruitment | Age-0 recruitment random walk; separate recruitment and shared age-1-8 survival process variances. | IID N process with exponential initial abundance and random-walk recruitment. | tinyAM uses a different initial-state and variance-sharing structure. |
| F | Correlated temporal random walk; ages 7 and 8+ share a state; Fbar ages 2-6. | Use correlated F increments, a shared state at ages 7-8+ and six SD groups for ages 0, 1, 2-4, 5, 6 and 7-8+. | F state and variance groups follow SAM. |
| M | Fixed at 0.20 per year, except 0.25 in 1979-1983. | Use the source M-at-age surface. | The numerical M assumptions are retained. |
| Catch and index | Lognormal catch-at-age and August GRAHS acoustic index; q at age 1, age 2, and ages 3-8; observation SD groups follow the SAM keys. | Retain the source observations, timing, q and SD groups. Use AR(1) age errors for GRAHS. | One correlation coefficient approximates the two survey correlation groups. |
| Biology and SSB | Annual stock weight equals catch weight; maturity is fixed through 1994 and GAM-smoothed thereafter; SAM uses separate F/M pre-spawning fractions. | Retain weight and maturity, with a single effective spawning fraction equal to the mean of source F and M fractions. | tinyAM uses one fraction of total mortality and cannot represent separate F and M timing exactly. |
| Comparisons | SAM reports N-at-age, F-at-age, SSB, recruitment and Fbar; 95% intervals are available for SSB, recruitment and Fbar. | Compare trajectories over the same ages and years in source units. | Confidence limits remain on the source scale. The survey covariance is simplified. |

The fit uses package-default starting values. The acoustic index is kept on its native scale because the report gives no physical multiplier.
