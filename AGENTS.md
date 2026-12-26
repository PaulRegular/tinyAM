
# tinyAM development conventions

tinyAM is an R package built with RTMB. Keep changes small,
transparent, and consistent with existing package structure.

## General package conventions

- Treat this as a standard R package, not a collection of scripts.
- Put exported/user-facing functions in `R/`.
- Put internal helpers in `R/` with a leading `.` where appropriate.
- Only the assessment translation loader may source R files from package
  code. Load registered recipes from the installed `inst/translations/`
  collection in a private environment. Keep shared helpers in `R/`.
- Do not use `library()` or `require()` inside package functions.
- Use namespace-qualified calls for non-imported functions where practical,
  e.g. `stats::model.matrix()`, `RTMB::dnorm()`.
- Add package dependencies only when necessary.
- Update `DESCRIPTION` if a new dependency is genuinely required.
- Do not hand-edit `NAMESPACE`; generate it from roxygen.
- Do not hand-edit generated `.Rd` files unless explicitly requested;
  update roxygen comments and regenerate documentation.
- Preserve compatibility with R >= 4.1.0 unless explicitly changing the
  package requirement.

## Documentation

- Every exported function must have roxygen2 documentation.
- Use roxygen markdown syntax.
- Document new arguments in the function where they are introduced.
- Include mathematical definitions for model parameters and processes when useful.
- Keep terminology consistent across `prepare_tam()`, `make_par()`, `nll_fun()`,
  simulation, tidying, and documentation.
- Regenerate documentation after modifying exported interfaces.
- Write user-facing documentation primarily for fisheries biologists and ecologists
  with basic statistical training.
- Follow the principles of Simplified Technical English. Use short, active
  sentences and one term for each concept. Put one action in each numbered step.
  Define fisheries and statistical terms when readers first need them.
- Use plain biological and modelling language first.
- Explain what an option does, what assumption it represents, and when a user might
  choose it before describing implementation details.
- Keep equations and statistical precision where useful, but place more technical
  material such as parameterizations, likelihood details, transformations,
  covariance structures, and implementation terminology in `Details` or clearly
  identified technical sections.
- Define statistical jargon when it cannot reasonably be avoided.
- Write examples to emphasize specifying, fitting, and interpreting assessment
  models rather than package internals.
- Cite scientific papers and assessment reports in vignettes using linked
  author–year text, e.g. `([Stock and Miller 2021](https://doi.org/10.1016/j.fishres.2021.105967))`.
  Link to the DOI or the issuing agency's publication page. End each vignette
  that cites studies with an alphabetical `## References` section. Give each
  cited work's authors, year, title, journal or report series, and DOI or stable
  link. Keep navigation links to dashboards and package help in the text.
  
- When adding a fitted-model option or structured effect, update its shared
  description and equations. Add a prepared fixture to the coverage tests.
  The site build requires complete descriptions for the vignette fits.

## Errors and messages

- Use `cli::cli_abort()` for user-facing errors.
- Use `cli::cli_warn()` for warnings.
- Use `cli::cli_inform()` for informational messages.
- Prefer concise, actionable messages.
- Do not use base `stop()`, `warning()`, or `message()` for new user-facing
  conditions unless there is a specific technical reason.

## Testing

- Add or update `testthat` tests for every behavioural change.
- Test both intended behaviour and important invalid inputs.
- Prefer small deterministic unit tests for model mathematics.
- Mock only tinyAM functions or imports in tinyAM's namespace. Keep independent
  reference calculations and at least one real test of each integration.
- Add regression tests when fixing bugs.
- Run targeted tests first, then the full test suite.
- Run `R CMD check` for substantial changes when practical.
- Do not weaken existing tests merely to make new code pass.
- Share fitted fixtures across tests; refit or render HTML only when that
  operation protects behavior not already covered. Judge coverage by meaningful
  contracts rather than the number of assertions.
- Keep a real integration for each distinct workflow in the default suite.
  Use the shared on-demand fits in `tests/testthat/setup-fixtures.R`. Load a
  fit before mocking any function needed to construct it.
- Set `TINYAM_EXTENDED_TESTS=true` before starting R to run the full-size
  assessment comparisons and supplemental dashboard renders. The Ubuntu
  release job runs these checks. Keep independent numerical and seeded
  reproducibility checks in both modes.
- Retired interfaces and old saved-object migrations need no compatibility
  tests. Preserve checks of current scientific conventions, including M blocks.

## RTMB / model conventions

- Preserve the latent-state convention:
  `log_r`, `log_n`, `log_f`, and `log_m` are absolute latent log states.
- Process deviations should be calculated explicitly as `eta_*`.
- Use `N`, `B`, and `S` for year-by-age abundance, biomass, and spawning
  biomass contributions. Years are rows and ages are columns. Their annual
  sums are `N_total`, `B_total`, and `S_total`, and annual recruitment is
  `R`. Mathematical notation puts age before year, as in the manuscript:
  `N_{a,y}`. This does not change the year-by-age storage layout. Use `selectivity`
  for relative fishing selectivity.
- In mathematical documentation, use `X^T beta` for ordinary predictor effects,
  `h` for structured predictor effects and `eta` for process deviations. Keep
  the population prediction separate from the realized state. Use `s(x)` for
  relative selectivity, `S` for spawning biomass and `A_max` for the oldest
  retained biological age. State whether an observation prediction is a median
  or an arithmetic mean, and distinguish catch numbers from catch biomass.
- At the tidy population boundary, use `abundance`, `biomass`, `ssb`, and
  `recruitment` for the annual summaries. Resolve supported formula aliases
  to model names before building model terms. External assessment measure
  names belong to the source schema and map to this convention at import.
- Expected/mean log surfaces should use `log_mu_*`.
- Estimation and simulation must use the same mathematical model.
- A new process option must update:
  `prepare_tam()`, `make_par()`, `nll_fun()`, simulation, tidying,
  documentation, and tests as applicable.
- Avoid hidden special cases that cause model semantics to differ between
  fitting and simulation.
- Do not add unused parameters or parameters with flat likelihood directions.

## API design

- Prefer compact, explicit settings over adding many top-level arguments.
- Follow existing structures such as:
  `N_settings`, `F_settings`, `M_settings`, `catch_settings`,
  and `index_settings`.
- Defaults should favour stable, identifiable models.
- Scientific assumptions should be visible in the interface rather than hidden.
- Preserve backward compatibility unless the task explicitly authorizes an
  API change.
- If retiring an experimental argument, update all package code, tests,
  examples, analyses, and documentation rather than leaving compatibility
  hacks unless explicitly requested.

## Code style

- Match the surrounding code style.
- Prefer clear vectorized/base-R code over clever abstractions.
- Keep helpers small and single-purpose. Use one when it names a model
  assumption, centralizes a rule, isolates a dependency for testing or makes
  the caller easier to follow.
- Inline trivial forwarding calls when the underlying operation reads just as
  clearly. Prefer named objects for fixed lookup tables.
- Before removing a private helper, check for callers in package code,
  templates, roxygen comments, workflows, analyses and tests.
- Dashboard chunks should primarily call exported plotting functions, so users
  can reproduce the displayed plots outside the dashboard. Keep small
  dashboard-specific overlays in the template, with styling visible there.
- Define shared dashboard formatting helpers in the `helpers` chunk of
  `inst/rmd/vis_tam.Rmd`. Keep statistical calculations in `R/`. Qualify
  calls to private tinyAM functions and functions from other packages.
  Check that the setup, data and helpers chunks and affected child chunks
  run with `library(tinyAM)` and a named list of fits. Development tools
  can hide missing imports by exposing private functions.
- Avoid deep nesting.
- Use descriptive object names consistent with existing model notation.
- Do not introduce a new dependency just for code style or convenience.

## Repository-wide changes

When changing parameter dimensions, names, settings, or semantics, search the
entire repository for downstream assumptions, including:

- `R/`
- `tests/`
- `analysis/`
- `inst/examples/`
- `inst/rmd/`
- `README.md`
- roxygen/man documentation

Warm starts, retrospectives, simulation, plotting, tidying, and saved analysis
objects are especially likely to depend on parameter structure.

## Analysis scripts and interactive workflows

- Design analysis scripts to run interactively in R. Users should be able to
  run individual lines or sections, or run the whole script with `source()`.
- Keep scripts flat and sequential. Use clearly labelled sections and named
  intermediate objects that remain available in the user's R session.
- Keep each section runnable once its prerequisites have been run. Do not
  assume the script will run through `Rscript` in a terminal.
- Keep scientific assumptions, model calls, data transformations, and
  plotting code directly visible. Call existing package functions directly
  when a wrapper adds little or no functionality.
- Do not wrap an entire analysis script in a function or add `main()`,
  an execution guard such as `sys.nframe()`, command-line arguments such as
  `commandArgs()`, or a command-line interface unless explicitly requested.
- Do not add automated caching, dependency hashing, provenance frameworks,
  or generalized execution machinery unless explicitly requested.
- Use direct `saveRDS()` and `readRDS()` calls to save and reuse results that
  take a long time to compute.
- Use project-relative paths and assume the working directory is the
  repository root unless the analysis specifies otherwise.
- Preserve labelled chunks that manuscripts or documentation import with
  `knitr::read_chunk()`.
- Keep documentation generation, website builds, and CI separate from
  scientific analysis scripts. Put build-specific code in those workflows
  and have them use the canonical analysis code and saved outputs.

- Package functionality belongs in `R/`; analysis-specific code belongs in
  `analysis/`.
- Do not move one-off analysis logic into package code unless it is genuinely
  reusable.
- Keep competing models identical except for the assumption being tested.
- Do not silently change multiple scientific assumptions in the same model
  comparison.

## Scope of analysis refactoring

- Preserve the user's workflow, coding style, object names, and script
  organization unless explicitly asked to change them.
- Do not restructure a working analysis solely to improve abstraction, reduce
  duplication, enforce programming conventions, or support automation.
- A general request to refactor, simplify, or optimize the package does not
  authorize substantial restructuring of user-maintained analysis scripts.
- Remove unnecessary code where possible. Keep supporting code minimal.
- If a proposed refactor would substantially change how an analysis runs or
  how its results are accessed, explain the change and ask for approval before
  implementing it.

Judge simplicity by how easily scientists can read, modify, and run the
analysis interactively.

## Generated files and experimental work

- Prefer stable output names and existing entrypoints to new scripts for each run.
- Keep generated fits, dashboards, figures and build intermediates in ignored
  output/cache directories. Track only designated deliverables, such as the
  canonical cheatsheet PDF; generate other assets from their existing sources.
- Use temporary directories for disposable probes and render intermediates;
  clean them on completion. Retain one useful failure log rather than numbered
  copies of every build.
- Record substantive model trials, failed approaches and their outcomes in
  commits before removing their development files. Git history is the archive;
  do not leave retired experiments in the current checkout solely for history.
- Keep current-run warnings, failures and source notes with saved results.
  Preserve useful history before pruning obsolete caches.
- Promote a scratch check to a permanent test only when it protects meaningful
  package behavior that existing tests do not cover.
- Retain the current scientific workflow, canonical imports/validators, final
  stock recipes, concise source provenance and meaningful regression tests.
  Keep compact recovery studies and their current report sources; retire
  stock-specific experiment runners and duplicate delivery reports.
- Judge files by behavior rather than names: a review script that populates
  canonical assumptions is provenance and must remain reproducible.
- Before deleting a report, move lasting definitions or current limitations
  into maintained guidance/source notes and repair its consumers and links.
  Remove tests of retired review artifacts without weakening scientific checks.
- Ask about genuinely ambiguous material. Preserve local source/review caches
  and explicitly designated summary figures/tables unless authorized otherwise.
- Finish each milestone by removing stale scratch files. Preserve user edits
  and report open/locked files rather than closing applications forcibly.

## Versioning and releases

- Increment versions for releases, not individual commits or pushes.
- Use patch releases for fixes without intentional API or model changes;
  use minor releases for new capabilities or substantial pre-1.0 API changes.
- Use a development suffix (e.g. `0.1.1.9000`) for unreleased work.
- Maintain concise `NEWS.md` entries. Reserve **Breaking change** for changes
  that require users upgrading from the last published release to take action.
  For shared development builds, give brief upgrade instructions when users
  need to update a model call or refit saved models.
- The evaluation and fleet expansion targets a future `0.2.0`; do not tag,
  release, or merge a branch without the user's request.

## Before finishing a task

Report:
- files changed;
- API or mathematical changes;
- tests added/updated;
- targeted test results;
- full test-suite result;
- `R CMD check` result if run;
- any remaining warnings or limitations.

Do not merge branches unless explicitly asked.
