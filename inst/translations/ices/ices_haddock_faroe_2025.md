### Faroe haddock: 2025 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | SAM fits 1957–2025 at ages 1–10+, with age 10 as the catch plus group. | Fit the same years and ages. | The source grid is retained. |
| N and recruitment | Age-1 recruitment follows a random walk; N variance differs between age 1 and ages 2–10. | Use IID N survival deviations and a separate random-walk recruitment process. | Variance sharing and initial-state integration differ. |
| F | F states are fitted at ages 1–8, with ages 9–10 shared; age innovations are AR(1). Fbar is the arithmetic mean over ages 3–7. | Fit correlated F random walks with ages 9 and 10 sharing one state. Average F over ages 3-7. | The translated mean uses abundance weights. The reported mean is arithmetic. |
| M and biology | M is fixed at 0.2 per year. Annual stock, catch, landings, and discard weights, maturity, and spawning fractions are supplied. | Use the same M and native stock-weight and maturity surfaces. | Zero pre-spawning F and M fractions are retained. |
| Catch | Catch numbers-at-age are in thousand fish. One observation SD is shared across ages; 2025 has relative precision 0.5. | Retain catch-at-age and one estimated SD multiplier, with relative SD offsets of 1 for 1957–2024 and sqrt(2) for 2025. | This represents the relative precision by scaling the observation SD; the weighted SAM likelihood is not reproduced exactly. |
| Surveys and q | FO-GFS-Q3 (1996–2025, ages 1–8) and FO-GFS-Q1 (1994–2025, ages 1–7), at times 0.65 and 0.225. Q3 ages 1–6 and Q1 ages 1–5 are separate; older sampled ages are pooled. | Retain both surveys, timing, q and SD groups. Estimate one AR(1) coefficient across ages for each survey. | The correlation structure follows the source. Survey parameters are re-estimated. |
| Comparisons | SAM reports N, F, recruitment, SSB, total biomass, Fbar, q, and fitted observations. | Compare age-specific N/F and annual abundance, biomass, SSB, recruitment, and Fbar. | Total abundance uncertainty is unavailable; Fbar definitions differ. |
