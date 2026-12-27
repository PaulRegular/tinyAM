# Checking translations against SAIO

Run these checks when a recipe changes or when reviewing a new SAIO release.
For the package's self-contained checks, run
`testthat::test_local(filter = "^translation")` from the repository root.

## Check a release

Follow the [data setup instructions](../comp_assessments/README.md#get-the-data)
for `saio-2026-12-23-digitization`. From the repository root, run

```r
source("analysis/translation_checks/run_checks.R")
```

The driver reads the release once, prints each file as it runs and stops on
the first failure. It prepares models without fitting. The checks cover

- [common](common/) for translation settings, units, age and year groups,
  preparation of registered recipes and reasons for blocked cases.
- [recipes](recipes/) for stock-specific choices such as which surveys to use,
  how fleets are grouped and how catch weights enter the model.
- [sources](sources/) for data provenance, including assessments without a
  tinyAM recipe. Keep these checks until equivalent coverage is verified in SAIO.

For a single check, load the same database and helpers, then run the file
in its own environment. For example, to check Northern cod, run

```r
source("analysis/translation_checks/setup.R")
sys.source("analysis/translation_checks/recipes/dfo/dfo_cod_2j3kl_2025.R", envir = new.env())
```

## Additional checks

After setup, use `sys.source()` in the same way for either of the following.

- [Western Baltic herring](integration/age_subsets.R) fits two reduced-age
  models and renders a temporary dashboard. It requires Pandoc.
- [Native source checks](native/) compare the release with local ICES
  files. They require the original files under
  `analysis/comp_assessments/source_cache/`. Each script gives the paths for
  its stock. The English Channel plaice check also needs the SAG XML file.

For reproduction of the paper's fitted comparisons, see
[the reference fit instructions](../comp_assessments/migration/README.md#rebuild-the-reference-fits).
