## Observations ----
years <- 1946:2026
ages <- 3:12
source_ages <- 3:15
obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = source_ages,
  assumptions = source$assumptions
)
obs$index$q_key <- interaction(
  obs$index$survey,
  pmin(obs$index$age, 11),
  drop = TRUE,
  lex.order = TRUE
)

## Background and comparisons ----
age_plus_group <- 12

background <- c(
  "### Northeast Arctic cod: official 2026 SAM assessment", "", print_sources(source$assessment),
  "", "| Component | Official assessment | tinyAM representation | Reason for difference |", "|---|------|------|------|",
  "| Years | Population and survey series span 1946–2026; catch ends in 2025. | Fit years 1946–2026. | Retains the final survey year; the 2026 catch row is missing. |",
  "| Ages | Population model ages 3–15, with survey observations reported as ages 3–12+. | Fit ages 3–12 with source biology retained through age 15; tinyAM's age-12 plus group uses hidden ages 12–15. | The grouped survey values remain 12+ observations and are compared with the corresponding grouped predictions. |",
  "| N | Stochastic recruitment, age-structured process variation, and no first-state process density. | Random-walk recruitment, IID abundance process, and free initial abundance. | A latent-initialization trial was sensitive to starting values; retain the stable fixed initial states. Process variance sharing also differs from SAM. |",
  "| F | The log-F random walk separates age 3 from older ages and shares some older states. | Estimate one increment SD for age 3 and one for all older ages. | Modeled ages have independent F increments. The older ages retain separate F states up to the plus group. |",
  "| M | Fixed annual age surface includes background mortality and externally iterated cannibalism. | Fixed supplied M retained through age 15. | The source age-specific mortality values contribute to tinyAM's hidden age-12+ group. |",
  "| Catch | Residual-catch numbers-at-age with missing observations retained. | Source values are kept; missing observations are excluded from the likelihood, with predictions still available. | tinyAM uses independent lognormal catch errors. |",
  "| Index | Five surveys with age-correlated errors. Ages 11 and 12 share catchability within each survey. | Retain the catchability groups and estimate one log SD and one AR(1) age correlation per survey. | Each survey uses a single coefficient to approximate the source covariance. |",
  "| Weights and maturity | Original annual age-specific inputs through age 15; spawning fractions are zero. | Original annual values retained through age 15. | tinyAM uses hidden-age biology to form the age-12+ group. |",
  "", "Source: official 2026 JRN-AFWG assessment and its saved SAM fit. SAM's short-term recruitment forecast is not treated as a fitted recruitment estimate.",
  "", "Comparison units: tinyAM numbers, recruitment and biomass are converted to the official assessment's reported units in the dashboard and comparison tables."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "rw", mu_form = NULL, sd_form = ~ factor(age == 3)),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(cor_str = "ar1", q_form = ~ 0 + q_key, sd_form = ~ 0 + survey),
    silent = silent
  )
}
