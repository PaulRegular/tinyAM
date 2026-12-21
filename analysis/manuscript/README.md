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

The [article](tinyAM.qmd) and [supplement](supplement.qmd) render from the files tracked in Git. Both Word documents appear in this folder. You can render them without fitting models or downloading the assessment database.

## Dashboard S1

Download [Dashboard-S1.zip](../case_study/outputs/Dashboard-S1.zip), extract `Dashboard-S1.html` and open it in a browser. The dashboard works offline and shows the three full-series Northern cod fits. Table 1 in the article reports hindcast performance.

The `dashboard-s1` section of [001_models.R](../case_study/001_models.R) uses the [case study guide](../case_study/dashboard-s1.md) and the R package `zip` to rebuild the archive. With `scaa`, `sam`, `ncam` and `out_dir` in your R session, you can rerun that section alone. The separate `vis-tam-save` section builds the website dashboard.

## Find the source files

| Folder | Contents |
|---|---|
| [sections](sections/) | The supplement includes [model.qmd](sections/model.qmd) and [diagnostics.qmd](sections/diagnostics.qmd). |
| [scripts](scripts/) | Both documents source the same three scripts to read the results and check statements in the text. |
| [figures](figures/) | The two diagrams and the [dashboard screenshot](figures/tinyam-dashboard.png). Replace the screenshot if the layout or survey data change. |
| [resources](resources/) | Word templates, [bibliography](resources/references.bib) and [citation style](resources/apa.csl). |

## Update the results

- **Northern cod.** [cod-results.R](scripts/cod-results.R) reads [one row per configuration](../case_study/outputs/cod-results.csv). The article uses `knitr::read_chunk()` only to show the model calls from [001_models.R](../case_study/001_models.R).
- **Numerical agreement with SAM.** [sam-results.R](scripts/sam-results.R) checks the [saved comparisons](../sam_equivalence/results/). The [SAM comparison guide](../sam_equivalence/README.md) explains how to review or rerun them.
- **Assessment comparisons.** [assessment-results.R](scripts/assessment-results.R) checks the [tables](../comp_assessments/results/tables/) behind the [heatmap and trends](../comp_assessments/results/figures/). Follow the [assessment guide](../comp_assessments/README.md) to update them together. Review the reasons for missing comparisons after each update.

To refresh Northern cod results from the repository root, run the first line only if you need to refit the models. It renders dashboards and runs hindcasts with four workers. The next two scripts read the saved fits in `analysis/case_study/outputs` and write the figures and CSV there.

```r
source("analysis/case_study/001_models.R")
source("analysis/case_study/002_plots.R")
source("analysis/case_study/003_results.R")
```

Render both documents after refreshing results and keep the updated figures and tables together.

## Prepare the review copy

The working draft uses public links. Before double-anonymous review, provide anonymous access to the source and data, replace identifying links and installation instructions, and check document metadata. Prepare the separate title page with the confirmed author list, affiliations, correspondence details, contributions, funding, acknowledgements, conflicts of interest and data availability. Confirm the AI disclosure and complete the [MEE Application code checklist](https://besjournals.onlinelibrary.wiley.com/hub/journal/2041210X/features/applicationpapers).
