# North Atlantic and Northeast Pacific comparison

The [archived results](https://github.com/PaulRegular/tinyAM/tree/e3131a4235a37aab258ef474367e6f43e86887be/analysis/comp_assessments/snapshots/2026-12-19-manuscript) record the 19 December 2026 comparison. The [supplement](../../../manuscript/supplement.docx) shows the 41 assessments selected for translation and four sets of annual trajectories. Stock numbers follow Table S1 throughout. Selection is independent of convergence and agreement. The [earlier snapshot](../2026-12-18-manuscript/) describes a different selection and data release.

| Region | Selected | Not fit | Failed checks | Timed out | Converged |
|---|---:|---:|---:|---:|---:|
| Northwest Atlantic | 9 | 0 | 0 | 0 | 9 |
| Northeast Atlantic | 13 | 0 | 0 | 0 | 13 |
| Northeast Pacific | 19 | 5 | 1 | 1 | 12 |
| Total | 41 | 5 | 1 | 1 | 34 |

[Table S1](../../results/tables/table_s1.csv) links each stock to its source and records the model family, translation notes, numerical checks and coverage of each quantity. Five scripts stop deliberately before optimization because inputs, model features or matching reference series are missing. The Alaska plaice optimizer reported false convergence. The Bering Sea and Aleutian Islands Pacific ocean perch fit exceeded 1,200 seconds. A timeout leaves convergence unresolved.

## Agreement among the converged models

The [heatmap](../../results/figures/agreement_heatmap.png) and [underlying estimates](../../results/tables/comparison_summary.csv) cover all 34 converged stocks, including those with weak agreement. The four trend figures show [spawning stock biomass](../../results/figures/ssb.png), [recruitment](../../results/figures/recruitment.png), [total abundance](../../results/figures/abundance.png) and [mean fishing mortality](../../results/figures/F_bar.png). Pale lines show the translation alone when no comparable reference is available.

| Quantity | Matched | Approximate | Non-equivalent | Unavailable | Compared |
|---|---:|---:|---:|---:|---:|
| Spawning stock biomass | 22 | 12 | 0 | 0 | 34 |
| Recruitment | 31 | 1 | 2 | 0 | 32 |
| Total abundance | 30 | 1 | 3 | 0 | 31 |
| Mean fishing mortality | 23 | 4 | 1 | 6 | 27 |
| Total | 106 | 18 | 6 | 6 | 124 |

A match refers to the definition of a quantity. It does not imply a numerical match. The `definition` and `reason` columns describe how we aligned estimates, including recalculations from official values at age. For each usable series we paired estimates by year, calculated the absolute percentage difference relative to the reference where nonzero, and took the median across years. Pearson correlations use paired annual levels. Regional medians give each stock with a usable comparison equal weight.

## Reproduction

We reran the registered specifications from the [tinyAM checkout](https://github.com/PaulRegular/tinyAM/tree/409962b3b1b3c591c73f0388ed5fbe0820e31938) after restoring the twelve scripts to the curated tier without changing their contents. We subsequently [refit Flemish Cap cod with default starting values](https://github.com/PaulRegular/tinyAM/commit/6412a0338ea71793c3501d0281c8f25f3c744f4f), keeping the observations, model assumptions and package code unchanged. All 41 cases used the [19 December SAIO audit](https://github.com/PaulRegular/saio/releases/tag/saio-2026-12-19-audit). The CSV records each case's tinyAM revision, SAIO revision and manifest key. Wall times depend on the machine and the number of concurrent fits.

After examining the initial comparisons, we revised and refit two translations with default starting values. Revision `8b0f1f80` preserves the package code used for these fits and the initial results. We retained all other fits and checked their comparisons against the saved estimates.

- **8. American plaice (4T).** The [translation](../../scripts/curated/dfo_american_plaice_4t_2016.R) uses the [original 2016 VPA data](https://github.com/ricardd/NAFO-4T-plaice-VPA-2016/blob/38c9dc4be92ce14108af2e4b338a62b305166ecd/pla16m14p.dat) to recover values rounded in the report. On first use, the script reads this file from GitHub unless it is already in `analysis/comp_assessments/results/inputs/pla16m14p-38c9dc4.dat`. The comparison uses January numbers at age and the original weights and maturity schedules. The forward model retains catchability limits and shares fishing mortality at ages 15 and 16+.
- **34. Yellowfin sole (EBS).** The [translation](../../scripts/curated/afsc_yellowfin_sole_ebs_2024.R) fits females aged 1–20+ in 1975–2023 with separate logistic fishery curves for 1975–84, 1985–89, 1990–2007 and 2008–23. We retained the original 1982–2023 comparison period, age-2 entry, ages 2–20+ for abundance and SSB, and abundance-weighted fishing mortality over those ages. The source repeats the 2022 fishery age proportions in 2023.

From the repository root, follow the [batch instructions](../../README.md) with this release, the curated tier and a 20-minute limit per assessment. Save the complete batch and its checkpoints. Skip the dashboard step. To refresh the current tables and figures from saved results, run the following in R.

```r
source("analysis/comp_assessments/scripts/manuscript_comparison.R")
source("analysis/comp_assessments/scripts/stats_plots.R")
source("analysis/comp_assessments/scripts/trend_plots.R")
```

Render [the manuscript](../../../manuscript/tinyAM.qmd) and [the supplement](../../../manuscript/supplement.qmd) with Quarto. To verify the medians directly from the current tables, run the following in R.

```r
folder <- "analysis/comp_assessments/results/tables"
cases <- read.csv(file.path(folder, "table_s1.csv"))
x <- read.csv(file.path(folder, "comparison_summary.csv"))
with(cases, table(ocean, outcome))
with(x, table(metric, comparison_status))
usable <- subset(x, comparison_status %in% c("matched", "approximate"))
with(usable, table(ocean, metric))
aggregate(cbind(median_absolute_percent_difference, trend_correlation) ~
            metric, data = usable, FUN = median)
aggregate(cbind(median_absolute_percent_difference, trend_correlation) ~
            ocean + metric, data = usable, FUN = median)
```
