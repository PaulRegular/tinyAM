# Manuscript comparison, 18 December 2026

The [archived heatmap](https://github.com/PaulRegular/tinyAM/blob/e3131a4235a37aab258ef474367e6f43e86887be/analysis/comp_assessments/snapshots/2026-12-18-manuscript/agreement_heatmap.png) and [stock-level results](comparison_summary.csv) cover the 29 assessments in the [curated set at `c360f7b6`](https://github.com/PaulRegular/tinyAM/tree/c360f7b6/analysis/comp_assessments/scripts/curated). The table includes the sources, definitions and qualifications for each quantity. It combines the reviewed fits from the catchability initialization study with the seven subsequent ICES fits from default starting values, including North Sea whiting at ages 0–6+. All used the [16 November 2026 SAIO release](https://github.com/PaulRegular/saio/releases/tag/saio-2026-11-16-curation).

The review set aside five cases with unresolved input, model or reference requirements, five that failed numerical checks and two that timed out. The [preliminary scripts](../../scripts/preliminary/) retain these cases. The [earlier snapshot](../saio-2026-11-16-curation/) records a different set of fits.

## Reading the results

For each stock and quantity, we paired estimates by year. We calculated the absolute difference as a percentage of the assessment reference, omitting zero denominators, and took the median across years. Correlations use paired annual levels. Regional summaries give equal weight to each stock with a usable comparison.

The figure includes 91 matching and 14 approximate comparisons. Grey cells mark six unavailable and five non-equivalent comparisons. The `definition` and `reason` columns explain where we recomputed the reference from official estimates at age.

## Reproduction

To refit, follow the [analysis workflow](../../README.md) at the revision above. Set `SAIO_DATABASE_DIR` to the November release, select the curated tier and run the fitting and overview steps. The figure uses [stats_plots.R](../../scripts/stats_plots.R).

To check the regional statistics from the repository root without refitting, run the following in R.

```r
x <- read.csv("analysis/comp_assessments/snapshots/2026-12-18-manuscript/comparison_summary.csv")
usable <- subset(x, comparison_status %in% c("matched", "approximate"))
aggregate(cbind(median_absolute_percent_difference, trend_correlation) ~
            ocean + metric, data = usable, FUN = median)
```
