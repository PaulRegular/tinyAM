### Northern cod case study

The three models illustrate how assessment assumptions affect estimates and diagnostics. They use the same Northern cod observations in `cod_obs`. The examples follow a statistical catch-at-age (SCAA), a state-space assessment model (SAM), and a Northern Cod Assessment Model (NCAM) structure. See the [tinyAM cheatsheet](https://paulregular.github.io/tinyAM/cheatsheet/tinyAM_cheatsheet.pdf) for the model calls.

### Inspect the fits

- **Model structure** shows the settings and fitted model calls.
- **Fisheries** and **Surveys** show observations, predictions, and residuals. The observation plots start with standardized residuals for the lognormal SCAA fit and quantile residuals for the state-space fits. Use the selector to see other available residuals.
- Use **Trends** to compare population estimates.
- Under **Parameters**, select **Fixed** for fixed-effect estimates or **Random** for fitted states, process deviations, and joint-sample residuals.
- **Tables** shows the inputs, fit checks, and estimates. Check numerical diagnostics before comparing population trends.

### Compare predictions

The case study tests one-year forecasts of survey indices at age. The scores use the same held-out observations for all three models and include sampled zeros. Each forecast uses the observed catch biomass in the held-out year. The [hindcast help](https://paulregular.github.io/tinyAM/reference/fit_retro.html) explains the scores.
