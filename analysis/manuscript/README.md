# Building the tinyAM paper

## Render the article and supporting information

From the repository root, run the following in R with Quarto and the R packages quarto, knitr, rmarkdown and xfun installed. For Word readers that need PNG copies of the SVG diagrams, make `rsvg-convert` available on the system path.

```r
quarto::quarto_render("analysis/manuscript/tinyAM.qmd")
quarto::quarto_render("analysis/manuscript/supplement.qmd")
```

The Quarto command line works as well.

```sh
quarto render analysis/manuscript/tinyAM.qmd
quarto render analysis/manuscript/supplement.qmd
```

The article and supplement use the same saved results. Rendering requires neither local model objects nor a fresh round of fitting. Edit the model and diagnostic sections in [model.qmd](model.qmd) and [diagnostics.qmd](diagnostics.qmd). Both are included in [supplement.qmd](supplement.qmd). Each document uses its own Word template and the same [bibliography](references.bib) and citation style.

## Update the results

- **Northern cod.** [cod-results.csv](cod-results.csv) has one row per configuration. The `cod-summary` chunk in [cod-results.R](cod-results.R) reads this table for both documents. The model calls in the article come from [001_models.R](../case_study/001_models.R).
- **Numerical agreement with SAM.** [sam-results.R](sam-results.R) checks the [saved comparisons](../sam_equivalence/manuscript/). The [SAM comparison guide](../sam_equivalence/README.md) identifies the package revisions and explains how to review or rerun them.
- **Assessment comparisons.** [assessment-results.R](assessment-results.R) selects the [assessment snapshot](../comp_assessments/snapshots/2026-12-19-manuscript/). Update that path in one place when replacing the data, heatmap and trend plots. Review the text, especially the reasons for missing comparisons, after any change.

To refresh Northern cod results from the repository root, run the first line only if you need to refit the models. It renders dashboards and runs hindcasts with four workers. The last two lines use the saved fits in `analysis/case_study/outputs`.

```r
source("analysis/case_study/001_models.R")
source("analysis/case_study/002_plots.R")
source("analysis/manuscript/cod-results.R", chdir = TRUE)
```

The dashboard illustration is a screenshot. Replace `tinyam-dashboard.png` if the displayed survey data or dashboard layout change. Render both documents after refreshing results and keep the updated figures and CSV together.

## Prepare the review copy

The working draft uses public links. Before double-anonymous review, provide anonymous access to the source and data, replace identifying links and installation instructions, and check document metadata. Prepare the separate title page with the confirmed author list, affiliations, correspondence details, contributions, funding, acknowledgements, conflicts of interest and data availability. Confirm the AI disclosure and complete the [MEE Application code checklist](https://besjournals.onlinelibrary.wiley.com/hub/journal/2041210X/features/applicationpapers).
