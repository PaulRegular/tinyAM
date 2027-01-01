# tinyAM 0.1.1.9003

* Experimental stock-recruit options let you explore reduced productivity
  at low spawning biomass. Use `sig_bh()` or `sig_ricker()` to vary the shape,
  and `sat_bh()` or `sat_ricker()` for a bounded effect on effective spawning
  biomass. Supply a positive `shape` or `x50` to fix it, or omit it to estimate
  it. `tidy_recruitment()` reports actual and effective spawning biomass and
  recruitment per unit of actual biomass.

* `density_dependent()` in the natural mortality formula now accepts
  `type = "saturating"` (experimental). Set `x50` to the predictor value
  giving half the limiting change in log mortality, or omit it to estimate
  it. The power response remains the default.

* `fit_translation()` warns when SSB upper limits are non-finite for the
  preliminary sandeel assessments in Areas 3r and 4.

* Official references now show the same pooled ages and historical survey
  years as the fitted model. Dashboard catch adjustments leave saved fits
  unchanged.

* Gulf of Alaska pollock now uses the supplied catch weights for predicted
  yield and production. Refit this translation before using those quantities
  or their uncertainty. Translations also recognize equivalent count units
  such as `thousand fish` and `thousands of fish`.

* Catch projections now refine the fishing mortality multiplier during
  automatic differentiation. This keeps the projected mean fishing
  mortality used for uncertainty estimates consistent with the reported
  value for small catch targets.

* Northern cod now uses January stock weights for biomass and midyear
  catch weights for yield in both `cod_obs` (2026) and the 2025 SAIO
  recipe. When working with the weight table directly, select rows by
  `type` (`"stock"` or `"catch"`) before matching years and ages.
  Refit saved models to update yield, surplus production and forecasts
  that use catch biomass.

* `vignette("translate-assessments", package = "tinyAM")` shows how to
  find and fit assessments, compare estimates with official results and
  test a change in model settings across stocks.

* Use `make_tam_ref()` to read official estimates from SAIO and
  `compare_estimates()` to compare a fit with those estimates or another fit.
  The tables report paired estimates, biological definitions and the reasons
  why some quantities cannot be compared.

* `list_translations()` lists each SAIO assessment once across the curated
  and preliminary tiers. Use `!blocked` in place of the former status filter to find packaged
  recipes. Use `translate_assessment()` to inspect or edit a model and
  `fit_translation()` to fit it. Request preliminary IDs explicitly with
  `tier = "preliminary"`. The package and comparison workflow share
  36 curated and 64 preliminary recipes. Source limitations block five
  curated and 14 preliminary assessments. Check data coverage in the
  selected SAIO release and inspect fit diagnostics separately.

* Density-dependent natural mortality now uses available January predictors
  in the first year. Terms that depend on mortality to initialize abundance
  or split the plus group still begin in year two. Refit affected models
  to update initial mortality and subsequent survival.

* `check_tam()` flags invalid historical parent spawning biomass in
  stock-recruit models. `fit_tam()` retains the failed fit and annual
  pairs for diagnosis and omits the recruitment curve.

* Stock-recruit models now initialize correctly when fishing mortality
  follows a random walk by fleet without an estimated mean.

* `fit_tam()` reports annual surplus production (`production`) and its
  rate relative to starting biomass (`production_rate`). Both include
  uncertainty on the original scale and omit the final modeled year.

* `make_par()` uses matched survey and catch observations to initialize
  log catchability for simple survey designs with a single fishery and
  lognormal observations. If the optimizer raises an error or returns a
  nonzero convergence code with these defaults, `fit_tam()` retries once
  with zero log catchability coefficients.
  Explicit `start_par` values still take precedence and disable this retry.

* Set `proj_settings$F_mult` or `proj_settings$catch` for each fleet with
  a named list or a year-by-fleet matrix. A zero closes that fleet for
  the year. Joint catch projections account for removals by all fleets.
  Numeric vectors still control the whole fishery.

* Supply future covariates, weights, maturity or timing in input rows marked
  `is_proj = TRUE`. Missing values keep the usual projection defaults.
  Fishing mortality retains terminal selectivity. Retrospectives and
  hindcasts exclude these scenario rows. Transformations such as `scale()`
  and `poly()` use historical data to define the predictor in all years.

* Use `sample_tam()` to compare conditional Stan draws (`"mle-mcmc"`, the
  default, requires tmbstan) with a Gaussian approximation (`"mle-mvn"`).
  Both hold fitted fixed parameters constant. The annual getters,
  `tidy_tam(fit, draws)` and `vis_tam(fit, draws)` show medians and central
  intervals. Predictions include catch and survey indices at age, annual
  survey totals, and fleet and total yield. Trends include annual biomass.

* Use `residuals(fit, draws = draws)` to evaluate quantile residuals at
  one retained state across fisheries and surveys. Set `iteration` and
  `chain` to inspect a particular draw. Dashboard residual plots identify
  the selected state and include normal Q-Q plots.

* Use `add_residual_summary()` to compare the spread of observation
  diagnostics across retained states. Inspect the results by age with
  `plot_residual_summary()` or in the dashboard's Across draws tab.

* Use `plot_draws()` to inspect individual population trajectories from
  `sample_tam()` or `sim_tam()`. The median and interval use all draws.

* Use `check_laplace()` to check agreement between simulation and the
  likelihood and estimate parameter bias from the Laplace approximation.
  This optional check supports historical lognormal fits without measured
  covariate processes. It leaves model fitting and convergence checks unchanged.

* For N, F and M, `"iid"`, `"rw"` and `"ar1"` now describe independent age
  trajectories. Use `"cor_iid"`, `"cor_rw"` or `"cor_ar1"` to correlate annual
  innovations across ages or age blocks. All three report the annual
  innovation SD at one age.
* Refit saved models. To retain an earlier age–year AR1 structure, change
  `"ar1"` to `"cor_ar1"` when there are multiple age states. Divide old
  AR1 SDs by `sqrt(1 - rho^2)` using the old age correlation `rho`. Check
  SD sharing when fleets have different age correlations. With `sd_form = ~ 1`,
  `"cor_ar1"` preserves the original starting covariance automatically.
* Use `dprocess()` and `rprocess()` in place of the process-specific helpers.
  Set `phi = 0` for independent years, `phi = 1` for a random walk, or
  `abs(phi) < 1` for a stationary AR(1). Use `rho` for age correlation.
  Random walks start at zero in `rprocess()`. The log density conditions
  on the first row of the supplied matrix. Fitted-model simulations
  retain their starting states.

# tinyAM 0.1.1.9002

* Use `process_residuals()` to extract joint-sample population process
  diagnostics directly from one or more fitted models.

* `residuals()` now returns quantile observation residuals by default. Use
  `type = "standardized"` for standardized observation residuals.

* Joint parameter draws in `sim_tam()` now use the same sparse Matrix solves
  as process and quantile residuals. Simulations reuse one factorization
  across draws without expanding it into separate matrices.

* Aggregate yield and survey plots now show each hindcast's forecast origin
  and horizon. They omit the shared forecast line when origins differ.

* `plot_age_year()` builds trend plots faster by sharing Plotly traces across
  controls. Switching between annual trends and age profiles now fits the
  plot to the current dashboard size after a window resize.
* Dashboards preserve literal survey and model names, including quotes and
  dollar signs, and keep R function calls separate from mathematical notation.
* Fishing mortality random walks now support drift across multiple fleets
  with different age blocks. Checks for fishing mortality and cohort means
  now handle a single informative year–age cell or annual increment.
* Natural mortality SD checks now count only historical process years.
  Correlated fishing mortality random walks now check the estimate and
  uncertainty for each applicable correlation group.
* Each `vis_tam()` call renders in its own temporary directory so simultaneous
  dashboards can use the same installed templates safely. Rendering leaves
  the R search path unchanged and checks dashboard arguments before Pandoc.
* `fit_retro()` and `fit_hindcast()` now start each peel from the supplied
  fit by default. This can speed up refits and may change which solution the
  optimizer finds. Use `start_from_fit = FALSE` for the previous behaviour.
* Generate a fitted-model methods draft with `describe_model()` and export it to
  Markdown, Word, or PDF. The diagram cards and dashboard Description tab use
  the same equations.
* Compare AIC and conditional AIC under **Tables → Information criteria** in
  dashboards with multiple fitted models. Comparisons use matching observations.
* Retrospective and hindcast summaries compare peels that pass numerical checks
  for all models. The hindcast summary reports RMSE and pooled MASE for
  matching survey observations at age on the original scale, including sampled
  zeros. Survey-total and age-specific scores are available in `scores`. The
  summary warns when fewer than half the requested peels can be compared.
* Hindcast summaries also report Mohn's rho for spawning stock biomass,
  recruitment and average fishing mortality on common successful peels.
* Use cohort innovations to compute abundance before solving fishing mortality
  in catch-controlled projections. This improves numerical stability and
  retains forecast uncertainty.
* Use `s()` with observed covariates in the mean formulas for cohort survival,
  natural mortality and recruitment. Inspect fitted curves and intervals in
  `tidy_tam()`.
* Fit independently measured annual covariates with `covariate_settings`.
  IID, random-walk and AR(1) trajectories can enter several model formulas.
  Each declared trajectory retains its annual measurements in null models.
* Inspect measured and estimated covariate trajectories with `tidy_covariates()`,
  `plot_covariate()` and the dashboard's Covariates menu.
* Model natural mortality or survey catchability as a function of abundance
  or biomass at age (`N`, `B`) or across the whole stock (`N_total`, `B_total`).
  Mortality uses January 1 values and catchability uses the survey date.
  `density_dependent()` also accepts `abundance` and `biomass` for the stock totals.
  Use `density_dependent(capelin / B_total)` for prey per unit of stock biomass.
  Stock–recruit curves accept `S_total` and `ssb` for annual spawning stock biomass.
* Raw population reports and simulations use `N`, `B`
  and `S` for year-by-age quantities, `N_total`, `B_total`, `S_total` and `R`
  for annual quantities, and `selectivity` for relative fishing selectivity.
  Refit saved objects to use the new report names. Tidy annual summaries
  retain the descriptive names. Use `get_abundance()`, `get_biomass()`,
  `get_ssb()`, and `get_recruitment()` to extract annual estimates.

# tinyAM 0.1.1.9001

* Use `cor_str` in place of `cor_struct` to configure observation correlation in
  `catch_settings` and `index_settings`. Update model calls and refit saved
  models that use the previous setting name.

* Use `R_settings` in place of `rec_settings` to configure
  recruitment, matching the model's notation. Update model calls and refit
  models saved with the old setting name.

* Reject explicitly labelled age compositions in catch and survey inputs.
  `check_tam_data()` warns when repeated annual sums suggest age proportions.

* Add `"logit-link"` (default) and `"poisson-link"` types for
  `delta_lognormal()`, `delta_gamma()`, and `delta_gengamma()`. Add `tweedie()` with
  an optional fixed power for catch and survey observations. Tweedie models
  require the suggested `tweedie` package for residuals and positive medians.

* Replace the previous Poisson-link-only constructors with the `delta_*()` interface. Shared
  observation-family help describes prediction scales, dispersion, and zeros.
  The Northern cod guide compares four families in a common assessment.

* Pool complete native-age observations for delta and Tweedie plus groups.
  Keep incomplete tail observations missing and preserve native counts for
  observed-catch hindcasts.

* Default to quantile residuals from a conditional Gaussian draw in state-space
  fits. Keep fitted-state quantiles available through `method = "mle-eb"` and
  standardized residuals for lognormal fits without random effects.

* Add Gamma and generalized gamma observations. Use `stats::Gamma(link = "log")`
  or `gengamma()` in catch and index settings.

* Calculate conditional AIC for all observation families. AIC and cAIC can
  compare families that use identical observations and units, including sampled
  zeros where applicable.

* Delta families fit one fixed or estimated soft detection scale per fleet or
  survey. The overall arithmetic mean uses a log link.
  Outputs include fitted zero probabilities and randomized quantile residuals.

* Rename the catchability marker `power()` to `q_power()` to avoid masking
  `stats::power()`. Use `q_power(N)` in catchability formulas.

* Add symmetric dome-shaped `normal()` curves for fishing mortality and
  survey catchability. Document all four selectivity markers together.

* Allow positive within-year age AR1 observation correlation separately for
  catch fleets and surveys with `cor_str`. Independent errors remain the default.

* Allow penalized mgcv `s()` and age-year `t2()` terms in catch and index
  observation SD formulas. Estimate smoothness jointly with the assessment.

* Add concise website guides for comparing Northern cod model structures and
  fitting multiple fisheries and surveys. Link both from a Guides menu alongside
  the model-structure examples and cheatsheet. Include an evaluated NCAM
  retrospective SSB comparison and a companion simulated-cod dashboard.

* Add simulated, 3Ps-inspired cod inputs with three active fleets and two
  surveys of coastal and offshore areas. Keep compact generating truth and
  monitoring provenance separate from the estimated observations; SimSurvey
  is required only by the data-generation script. Use age-based selectivity
  and annual fleet F targets with a trawl reduction after year 10. Compare
  fleet-specific and aggregate assessments with an age-14 plus group.
  Show aggregate catch fits and residuals alongside fleet pages in mixed
  dashboards.

* Organize plots by purpose and colocate population getters. Share fitted test
  fixtures, remove redundant renders and unused implementations, and retire the
  `check_obs()` and `tidy_mat()` aliases in favor of `check_tam_data()` and
  `tidy_array()`. Old saved-fit migrations are no longer maintained.

* Open dashboards on Background when supplied, followed by Model structure
  with Diagram and Function calls tabs. Use compact, responsive HTML boxes,
  readable typography and cleaner SVG connectors without a new dependency.

* Restore catch-only preparation, projections, simulation and tidy outputs,
  retaining empty survey tables without unused catchability or survey-SD
  parameters. Render reporting references with missing yield, observations or
  age-year surfaces without inventing unavailable quantities.

* Add `plot_model()` and a Model structure dashboard page showing biological
  connections, process switches, formulas, initialization and input predictors.
  Compare stored specifications with an independent model selector; link
  components to maintained equations without calculating or changing fits.

* Offer Standardized / OSA residual controls without bubble outlines. Start with
  retained OSAs when available; overlays use a common residual type and model
  frames choose separately. Preserve partial gaps and identify the OSA method;
  plotting never calculates residuals. Explicit row-wise hover values stay
  aligned through model frames and missing residuals.

* Select any supported OSA algorithm through `method` and retain diagnostics
  with `add_osa_residuals()`, without refitting. Explicit computation requests
  refresh catch and survey residuals together; cached extraction stays cheap.
  Retain method/settings/coverage metadata through tidying and model comparisons.

* Add `get_ssb()`, `get_recruitment()`, `get_fbar()`, `get_mbar()`, `get_f()`
  and `get_m()` for common population tables, retaining uncertainty, units,
  projections and comparison labels without calculating diagnostics.

* Print a concise input-validation summary with `check_tam_data()`; internal
  preparation remains quiet. Install dashboard R dependencies automatically and
  check for Pandoc before rendering.

* Preserve smooth warm-start functions across equivalent mgcv basis signs and
  rotations, while rejecting changes to predictor grids or Gaussian penalties.
  This fixes platform-dependent retrospective warm-start checks.

* Run comparative assessments from committed data in a local SAIO checkout
  and record its commit with the results. Separate fitting, dashboard
  rendering and overview figures; honor the caller's future plan. Keep curated
  and preliminary membership and revision-specific result caches separate.

* Group fishery diagnostics under Fisheries: one complete page per fleet,
  followed by Aggregate fishery. Unlabeled catches remain stock-wide; aggregate
  residuals are not invented for multi-fleet fits.
* Separate inferred count-unit labels from source notes in translated reporting
  references, keeping herring abundance labels concise without changing values.
* Add mgcv thin-plate/cubic `s()` and age-year `t2()` smooths to F means and
  catchability formulas, including fleet/survey scopes. Estimate normalized
  Gaussian smooth penalties jointly, retain training bases for prediction,
  and report complete smooth functions with joint uncertainty. Flag weak
  separation from IID/AR1 F residuals; intrinsic F random walks are excluded.
* Retire experimental `warped_normal()` support before release. Its code and
  diagnostic history remain at revision `417e2636`; historical caches are retained.
* Add WHAM-style `double_logistic()` curves for F and q. Report maximum realized
  fleet F without normalizing selectivity peaks.
  Keep likelihood calculations stable when selectivity is extremely small.
* Add `for_fleet()` and `for_survey()` for group-specific F means and
  catchability relationships within one formula, alongside shared effects.
  Scoped curves, Gaussian effects and abundance powers retain their own groups.
* Add optional catch fleets with independent F surfaces on one shared population,
  shared or fleet-specific correlation groups and F age blocks, and typed
  fleet-specific catch weights. Total F drives population survival.
* F mean, process-SD and correlation covariates are supplied in the catch table;
  recruitment, N and M covariates remain in the population table.
* Expand reproducible curve/smooth recovery and multi-fleet assessment trials.
  Default-start failures and weak smoothing identification remain
  documented limitations; these flexible combinations are experimental.

# tinyAM 0.1.1.9000

* Add optional F age blocks with explicit closing boundaries. Blocks share
  actual F; younger ages below the first boundary have exactly zero F.
  M accepts the same boundaries while preserving all legacy specifications.
  Pinned SAMjr examples and native SAM provide numerical equivalence checks.

* Partial OSA requests now map returned residuals to their original observations;
  unrequested and conditioning rows retain missing residuals.

* `q_power(N, by = group)` in `q_form` estimates positive abundance exponents
  using abundance at survey time. Missing group labels retain p = 1 without
  removing observations. Effective and baseline catchability are reported separately.
  A focused Northern Shelf haddock comparison reproduces the pinned 2026 SAM
  likelihood and fit; see `analysis/sam_equivalence` for checks and limitations.

* `R_settings$init = "latent"` integrates unpenalized recruitment boundary
  states without an initial density or SD. The default `"free"` preserves
  fixed boundary parameters, independently of the subsequent process and N initialization.

* Optional `weight$type` distinguishes complete stock and catch weights.
  Stock weights determine biomass and SSB; catch weights determine yield,
  catch targets and observed-catch hindcasts. Untyped and stock-only inputs
  retain their existing behavior. `W_catch` reports effective catch weights.

* `vis_tam()` now accepts retrospective and hindcast results directly. Select
  one model's reference and successful peels; omitted attempts are explained
  on Background. Forecast hover text identifies each peel's origin and horizon.

* The assessment translation batch honours its dashboard switch, reports stock
  progress, and saves per-stock checkpoints immediately. Its script applies a
  configurable subprocess deadline, recording timeouts without changing model
  assumptions or blocking the remaining assessments.

* Add reproducible Gaussian joint-sample process residuals to `tidy_tam()`,
  alongside fitted deviations, with explicit uncertainty status and a local seed.
  New standalone process plots and the Random dashboard separate Recruitment,
  N, F, M, fitted deviations and joint-sample residuals; signed matrices retain
  unique M state blocks. Model likelihoods and fitting assumptions are unchanged.
  Each process plotting helper returns one Plotly widget selected by `component`;
  flexdashboard supplies the Recruitment/N/F/M dropdowns. Residual bubbles use
  N/F/M buttons and a model animation slider, matching ordinary residual plots.

* `check_tam()` accepts multiple fitted models or a named `model_list`, with
  labeled CLI output and separate diagnostics for each model. Single-model
  results and all diagnostic calculations are unchanged. Supply `grad_tol`
  and `detailed` by name; unnamed arguments now represent additional models.

## Example data

* Simplified `cod_obs` by removing the optional `smith_sound_effect` and
  `log_capelin_per_cod` predictors. Existing observations, mortality blocks,
  units, and the allometric natural-mortality baseline are retained.

* The cheatsheet now demonstrates the case-study SCAA, SAM, and NCAM structures,
  simple multi-model visualization and hindcasting, and tidy outputs for static
  report figures. Its cached SSB comparison uses the package palette.

## Evaluation refinements

* Deterministic recruitment with an annual `factor(year)` effect now carries its
  terminal historical effect into projections and hindcasts, without estimating
  unsupported future-year coefficients. Numeric time trends are unchanged.

* `residuals(fit, type = "osa")` calculates missing OSA residuals on request,
  reusing cached results when present. Calculations use a temporary fitted
  objective without refitting or changing the supplied fit.

* Hindcasts expose their one-year, observed-catch default in Usage. They accept
  actual removals or one F multiplier; numeric catch scenarios and horizon vectors
  remain available only in ordinary projections. Printed statistics and forecast
  conditioning assumptions are documented explicitly.

* `R_settings$process = "off"` supports deterministic recruitment formulas
  and BH/Ricker curves, retaining free recruitment boundary states and derived
  uncertainty without extra annual states or process parameters.
  Joint uncertainty simulation falls back to fixed-parameter draws when no
  random effects remain. Recruitment warm starts respect changes in fitted bases.

* F mean formulas are trained on historical support and carry terminal design
  rows into projections, fixing SCAA hindcasts with `factor(year)`. Cohort
  means share the mean-formula compiler while retaining destination-age checks.

## Evaluation workflows

* `fit_retro()` and `fit_hindcast()` accept multiple fits and return `tam_retro`
  objects with a concise print method, detailed fold diagnostics and retained failures.
* Hindcasts support multiple forecast horizons, biological averaging settings,
  persistence-relative MASE, survey age/aggregate scores and catch-composition scores.
* **Breaking:** forecast controls now belong in `proj_settings`. Fitted folds are nested by model and terminal year.
  Scores are in `$scores`, replacing the former single `$hindcast_rmse` value.
* `start_par` accepts a fitted model, including when uncertainty estimation failed.

## Diagnostic displays

* `residuals()` extracts keyed observation residuals without refitting.
  OSA calculation is requested explicitly with `type = "osa"`.
* Random parameters distinguish latent N/F/M states from their deviations.
  Recruitment deviations retain signed annual trends; N/F/M use bubbles.
  The same point tables are available in `tidy_tam()$deviations`.

## Cohort covariates

* `N_settings$mu_form` accepts ordinary fixed covariates for proportional
  apparent cohort gains/losses after survival, indexed by destination year/age.
  Recruitment and initial abundance remain separate. Constant directions under
  an intrinsic N random walk are rejected rather than silently estimated.

## Formula-driven F

* `F_settings$process = "off"` uses an explicit ordinary, monotonic or logistic
  mean without F latent states or residual variance/correlation parameters.
  Existing terminal-F and catch-conditioned projection controls remain available.
