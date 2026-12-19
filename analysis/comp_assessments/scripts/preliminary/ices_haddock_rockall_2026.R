## Observations ----
years <- 1991:2025
ages <- 1:8

obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  surveys = c("Rockall pt1", "Modelled Q3"),
  sampling_times = c("Rockall pt1" = 0.725, "Modelled Q3" = 0.75),
  assumptions = source$assumptions
)

# 2026 TAF model_sam.assessment.R sets q keys 0, 1, 2, 3, 3, 3, 3, 3.
obs$index$q_age_group <- ifelse(obs$index$age >= 4, "4-8", as.character(obs$index$age))
obs$index$q_key <- interaction(
  obs$index$survey, obs$index$q_age_group,
  drop = TRUE, sep = "."
)
obs$index$q_power_group <- with(obs$index, ifelse(
  survey == "Modelled Q3", ifelse(age == 1, "age1", "ages2_8"), NA_character_
))
obs$index$relative_sd <- 1
q3_cv <- source$inputs[
  source$inputs$type == "index" &
    source$inputs$survey == "Modelled Q3" &
    source$inputs$measure == "relative_standard_error", , drop = FALSE
]
# The TAF script downweights the 2022 and 2023 cohorts using age-specific maxima.
cohort <- q3_cv$year - q3_cv$age
adjust <- cohort %in% 2022:2023 & q3_cv$year %in% 2023:2025
max_cv <- ave(q3_cv$value, q3_cv$age, FUN = max)
q3_cv$value[adjust] <- max_cv[adjust]
q3_key <- paste(q3_cv$year, q3_cv$age, sep = "\034")
obs_q3 <- obs$index$survey == "Modelled Q3"
obs_key <- paste(obs$index$year[obs_q3], obs$index$age[obs_q3], sep = "\034")
cv_index <- match(obs_key, q3_key)
if (anyNA(cv_index)) stop("Modelled Q3 indices need matching published CVs.")
obs$index$relative_sd[obs_q3] <- sqrt(log1p(q3_cv$value[cv_index]^2))

comparison_outputs <- source$outputs[
  source$outputs$year >= min(years) & source$outputs$year <= max(years), , drop = FALSE
]
comparison_aggregates <- "ssb"
comparison_definitions <- list(
  ssb = list(
    status = "approximate",
    definition = "Common-definition SSB from official N-at-age, maturity and observed stock weights.",
    reason = "The SAM fit uses observations copied from catch weights. Its fitted stock-weight surface is unavailable, so the comparison uses the observations directly."
  ),
  recruitment = list(
    status = "approximate",
    definition = "Age-1 recruitment in the same calendar year.",
    reason = "Both use age-1 random-walk recruitment. The integrated boundary states have no initial density in tinyAM."
  )
)
age_plus_group <- 8

## Model ----
background <- c(
  "### Rockall haddock: official 2026 ICES SAM assessment",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|---|---|---|",
  "| Years and ages | 1991-2025, ages 1-8+; age 8 is the plus group. | Fit 1991-2025 and ages 1-8+. | The reported historical assessment grid is retained. |",
  "| Recruitment and N | Age-1 recruitment follows a random walk. Ages 2-8 share a process SD. | Use random-walk recruitment and IID cohort deviations at older ages with one shared SD. | First-year abundance and recruitment are integrated without initial densities. |",
  "| F | The 2026 TAF model uses a single F state from age 6 onward, correlated age increments and a shared process variance. | Use correlated random walks with F shared at ages 6-8 and summarize F over ages 2-5. | The SAIO summary gives a 7-8 grouping. This translation follows the TAF configuration. Published F is identical at ages 6-8 in every fitted year. |",
  "| M | Fixed, time-invariant scaled-Lorenzen M-at-age. | Use the published fixed M-at-age values. | The numerical M profile is retained. |",
  "| Catch | Total catch numbers-at-age with additional observation uncertainty from 2011. | Estimate one catch SD through 2010 and one from 2011 onward, shared across ages. | Two unconstrained SDs approximate the extra variance component. |",
  "| Indices and q | Rockall pt1 and Modelled Q3 have separate q at ages 1-3 and a shared q for ages 4-8 within each survey. Modelled Q3 uses two density powers and age-specific precision. | Estimate the TAF q groups and one observation SD per survey. Apply separate abundance powers at age 1 and ages 2-8 for Modelled Q3. | Published rounded CVs approximate the precision inputs used by SAM. |",
  "| Weights and maturity | Fixed maturity. SAM fits a correlated stock-weight process to observations copied from catch weights. | Use published maturity and stock-weight observations as fixed inputs. | The fitted SAM stock-weight surface is unavailable. |",
  "| Comparisons | N-at-age and F-at-age are reported for 1991-2025; SSB, recruitment, Fbar ages 2-5 and estimated catch are reported in summary tables. | Compare age-specific N/F, fixed M, common-definition SSB, recruitment, total abundance and Fbar over 1991-2025. | Summary Low/High bounds are retained without calling them 95% intervals; age-specific N/F uncertainty is not available. |",
  "",
  "The exact 2026 survey fractions are not stated in the report. The Q3 timing values 0.725 and 0.75 were checked in the overlapping 2025 SAM object and carried forward as documented assumptions. The 2022 and 2023 cohort CVs in 2023-2025 are replaced with age-specific maxima as in the 2026 TAF script, using published rounded values. Modelled Q3 CVs are then transformed to relative log-SD factors using sqrt(log(1 + CV^2)); Rockall pt1 has no published CV and uses a neutral relative factor of 1. The fit uses package-default starting values."
)

fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent", sd_form = ~1),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:6, 9), mean_ages = 2:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~ factor(year >= 2011)),
    index_settings = list(
      q_form = ~0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~0 + survey,
      sd_supplied = ~relative_sd
    ),
    silent = silent
  )
}
