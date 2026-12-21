# Comparing tinyAM with SAM

**[View the five-model comparison](results/overview.png)** from the [paper](../manuscript/tinyAM.qmd) and [Methods S3](../manuscript/supplement.qmd). The four tables below contain the values used by [both documents](../manuscript/scripts/sam-results.R). You can inspect them without installing SAM.

| Question | Evidence |
|---|---|
| Do both implementations evaluate the same joint likelihood? | [Paired evaluations](results/joint.csv) at the SAM estimates and a common perturbation. |
| Do gradients and Hessians agree? | [Numerical checks](results/checks.csv) with differences and tolerances. |
| Does tinyAM converge from its own defaults? | [Independent fits](results/default_starts.csv) and optimized marginal negative log-likelihoods. |
| How much do abundance estimates differ across refits? | [Paired estimates](results/abundance.csv), [age-by-year differences](results/abundance.png) and [example time series](results/series.png). |

## Run the scripts

Open the tinyAM project in RStudio. Run each script from the **project root** with Source or step through its numbered sections.

| Goal | Script | What it writes |
|---|---|---|
| Recreate the figures from the saved tables | [plot_samjr.R](plot_samjr.R) | Three PNGs in `results/`. Uses `ggplot2`, `scales`, `testthat` and `withr`. |
| Refit one or all five models | [compare_samjr.R](compare_samjr.R) | One saved comparison per model. A successful full run replaces the four CSVs in `results/`. |
| Open a comparison dashboard | [render_samjr.R](render_samjr.R) | A self-contained `comparison.html` in `results/samjr/<model>/`. |

To open the default dashboard for the first time, run both lines in order.

```r
source("analysis/sam_equivalence/compare_samjr.R")
source("analysis/sam_equivalence/render_samjr.R")
```

To fit only the default dashboard example, set `model <- "nscodcovar-ESTMATED"` in the comparison script. For another model, use the same name in both scripts. The dashboard shows the **independent tinyAM fit** beside SAM. Once the comparison is saved on this computer, rerun just the render script.

## Northern Shelf haddock (2026)

This separate example compares tinyAM with the archived assessment. Run [compare_haddock.R](compare_haddock.R) once, then [render_haddock.R](render_haddock.R) to open `results/haddock/comparison.html`.

Both comparison scripts use your installed `stockassessment` and load the local tinyAM source with `pkgload`. The first run downloads and checks the inputs. Fits and dashboards stay local. See [sources and methods](sources/SOURCES.md) for versions, model assumptions, optional checks and limitations.

