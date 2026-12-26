### West of Scotland whiting: 2025 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | SAM models 1981–2025 at ages 0–7+, with catch through 2024. | Fit 1981–2025 at ages 0–7+, preserving the age-7 plus group. | The model grid is retained; 2025 has no catch observations. |
| Recruitment and N | Recruitment follows the SAM random-walk specification; older N process variances are shared across ages 1–7. | Use a random-walk recruitment process and an IID N process with exponential initialization. | The N transition covariance and initial-state treatment are simplified. |
| F | SAM uses age-specific F states, random-walk time evolution, and AR(1) correlation across age increments. Fbar is ages 1–3. | Use correlated random walks across ages and calculate Fbar over ages 1–3. | tinyAM uses one shared process SD and does not reproduce all SAM variance settings. |
| M and biology | M is fixed at the supplied age-year values; stock and catch-related weights, maturity, and spawning-time fractions are supplied. | Retain the same M and biological input surfaces. | No M process is estimated in either representation. |
| Catch | Total catch-at-age in thousands of fish, with lognormal errors grouped for age 0, ages 1–6, and age 7+. | Retain the catch series and use the same three age-based SD groups. | The source likelihood's remaining observation structure is simplified. |
| Surveys | Two Q1 fleets and one Q4 fleet remain separate. Timing is 0.125, 0.125, and 0.8530996. q is shared over the source age groups; Q4 residuals have AR(1) age correlation. | Retain the three fleets, timing, q groups, and available relative precision weights. | tinyAM uses independent survey residuals; the Q4 age correlation is omitted. |

The translated model uses source N, F, and q outputs only for comparison. No source starting values are supplied; tinyAM uses its normal initialization.
