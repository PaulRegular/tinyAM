### Celtic Sea cod: official 2026 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | 1980-2025, ages 1-7+; age 7 is the plus group. | Fit the full 1980-2025 and 1-7+ grid. | The full fitted historical grid is retained. |
| Catch | Total catch-at-age, including landings and discards; ages 1 and 2 are missing through 2003. | Retain the same available catch observations and ages. | Unavailable source cells are omitted, not filled or set to zero. |
| Indices | The final SAM run uses French OTDEF Q2+3+4 aggregate LPUE and the combined Irish IGFS/French EVHOE Q4 VAST index at ages 1-3. | Use the age-specific VAST index only. | The aggregate commercial LPUE likelihood is not supported by tinyAM's age-specific index model. The report's VAST age-4 series is not used by the fitted SAM object. |
| N and recruitment | SAM uses age-1 recruitment and a shared age-2+ survival process. | Use latent initial N and recruitment states, IID N deviations and a random-walk recruitment process. | tinyAM does not reproduce the source variance groups or complete initial-state treatment. |
| F | The source has six age-specific F states, AR(1)-correlated process increments across ages, and a shared age-6/7+ state; Fbar is ages 2-5. | Use correlated random walks with separate F states for ages 1-5 and one for ages 6 and 7+. Average F over ages 2-5. | The number of F states follows SAM. The reduced survey set can affect inferred mortality. |
| M | Fixed age-specific M: 0.501, 0.330, 0.264, 0.233, 0.211, 0.211 and 0.211 per year for ages 1-7+. | Use the same fixed M input. | The source M surface is retained; M is not estimated. |
| Catchability and observation error | VAST q is separate at ages 1, 2 and 3; its residuals use AR correlation across ages. Catch SD groups are age 1, age 2 and ages 3-7. | Use separate q by VAST age, one VAST SD, AR(1) survey errors across ages and three catch SD groups. | A single survey coefficient describes the correlation between adjacent ages. |
| Biology and biomass | The SAM run uses annual stock weights, annual catch/landings/discard weights and constant maturity; F and M fractions before spawning are zero. | Retain source stock weights and maturity, and set spawning time to zero. | The same SSB timing and biological inputs are used. |
| Comparisons | SAM reports N, F, SSB, total biomass, age-1 recruitment and Fbar. | Compare those metrics over the full fitted period; total abundance is derived from N-at-age. | Total abundance has no uncertainty because it is calculated from N-at-age without covariance information. |

The stock-annex PDF was attempted but returned HTTP 401. The final SAM object supplies model settings and numerical inputs. tinyAM uses package-default starting values.
