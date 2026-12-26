### North Sea autumn-spawning herring, 2026 assessment

The single-fleet fit covers **1947–2025 and ages 0–8+**. Ages count winter
rings. The official population estimates extend through 2026, but catch
and the full set of biological inputs end in 2025.

#### Curated model assumptions

| Component | Official assessment | tinyAM |
|---|---|---|
| Abundance | Separate recruitment variance and shared survival variance at ages 1–8+ | Random-walk recruitment, independent survival deviations and freely estimated initial abundance. |
| Fishing mortality | Random walks with correlated changes across ages | Ages 7 and 8+ share a state. Changes share SDs over ages 0–1, 2–5 and 6–8+. Mean fishing mortality covers ages 2–6. |
| Natural mortality | Annual SMS-2023 surface plus 0.02 | Add 0.02 once and fix the resulting values by year and age. |
| Catch | Numbers in thousands, missing during the 1978–1979 closure | Independent lognormal errors at positive catches. Ages 0–1, 2–6 and 7–8+ have separate SDs. |
| Surveys | Four age-structured series and four larval indices | Retain HERAS, IBTS-Q1, IBTS0 and IBTS-Q3 with the reported catchability and SD groups. IBTS-Q3 has AR(1) errors across ages. The larval indices cover only parts of the spawning population and are omitted. |

**Timing and scale.** Survey times approximate seasonal midpoints because
the fleet timing file was unavailable. Catchability absorbs unresolved
survey units. The fit retains annual weights and maturity. Exact spawning
fractions are unavailable, so start-year spawning biomass may differ from
the published values.
