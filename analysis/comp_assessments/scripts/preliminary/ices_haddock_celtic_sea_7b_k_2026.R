## Observations ----
years <- 1993:2025
ages <- 0:8
assessment_id <- source$assessment$assessment_id[[1]]
survey <- "FRA_IRL_IBTS"

obs <- database_to_tam_obs(
  assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  surveys = survey,
  assumptions = source$assumptions
)

obs$catch$obs[obs$catch$obs == 0] <- NA_real_

catch_weight <- source$inputs[
  source$inputs$assessment_id == assessment_id &
    source$inputs$type == "catch" &
    source$inputs$measure == "relative_precision_weight",
  , drop = FALSE
]
catch_key <- function(x) paste(x$year, x$age, sep = "\r")
catch_index <- match(catch_key(obs$catch), catch_key(catch_weight))
if (anyNA(catch_index)) stop("Catch weights do not cover the translated catch grid.")
obs$catch$relative_sd <- 1 / sqrt(catch_weight$value[catch_index])
obs$catch$sd_scale <- 1

obs$index$sd_age <- ifelse(obs$index$age <= 5, "ages0_5", "ages6_7")
obs$index$sd_group <- interaction(
  obs$index$survey, obs$index$sd_age,
  drop = TRUE, lex.order = TRUE
)

## Background and comparisons ----
age_plus_group <- 8L
comparison_outputs <- source$outputs
# SAIO stores age-0 recruitment under population. The reference reader
# expects recruitment as both the type and the measure.
comparison_outputs$type[comparison_outputs$measure == "recruitment"] <- "recruitment"
comparison_aggregates <- c("abundance", "biomass", "ssb", "recruitment", "F_bar")
comparison_definitions <- list(
  abundance = list(
    status = "matched",
    definition = "Total start-of-year abundance over ages 0–8+ in thousand fish.",
    reason = "Official total abundance is derived from the same complete SAM N-at-age surface."
  ),
  biomass = list(
    status = "matched",
    definition = "Total stock biomass over ages 0–8+ using the native stock weights.",
    reason = "Both values use the source stock-weight surface and the same model ages."
  ),
  ssb = list(
    status = "matched",
    definition = "Spawning-stock biomass over ages 0–8+ using native stock weights, maturity and spawning fractions.",
    reason = "The source pre-spawning mortality fractions are zero, and the same biological surfaces are supplied."
  ),
  recruitment = list(
    status = "matched",
    definition = "Start-of-year abundance at age 0 in thousand fish.",
    reason = "Both models define recruitment as the initial number at age 0 for each calendar year."
  ),
  F_bar = list(
    status = "approximate",
    definition = "F averaged over ages 3–5.",
    reason = "The official Fbar is the arithmetic mean; tinyAM reports its population-weighted mean over the same ages."
  ),
  F = list(
    status = "approximate",
    definition = "Annual fishing mortality at ages 0–8+.",
    reason = "Both models fix F to zero at age 0 and share the age 7-8 state. The catch likelihood remains approximate."
  ),
  M = list(
    status = "matched",
    definition = "Fixed natural mortality at ages 0–8+.",
    reason = "The same age-specific M surface is supplied to both assessments."
  )
)

background <- c(
  "### Celtic Sea haddock: 2026 ICES assessment",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Main difference |",
  "|---|---|---|---|",
  "| Years and ages | SAM fits 1993–2025 at ages 0–8+, with age 8 as the plus group. | Fit the same years and ages. | The source grid is retained. |",
  "| N and recruitment | Recruitment at age 0 follows a log random walk. Ages 1-8 share a survival variance. | Fit random-walk recruitment and IID cohort deviations with a shared SD for ages 1-8. Integrate all initial abundance states. | The first-year states have no transition density. |",
  "| F | F follows a temporal random walk with AR(1) age correlation; ages 7 and 8 share a state, and age-0 F is fixed at zero. Fbar is the arithmetic mean over ages 3–5. | Set F to zero at age 0. Fit correlated F increments over six single ages and a shared age 7-8 state. Average F over ages 3-5. | The translated mean uses abundance weights. The reported mean is arithmetic. |",
  "| M and biology | M is fixed by age. Annual stock, catch, landings and discard weights and fixed maturity are supplied. | Use the same M and native stock-weight and maturity surfaces. | Zero pre-spawning F and M fractions are retained. |",
  "| Catch | Combined landings and discards are in thousand fish; source relative precision weights are retained. | Retain catch-at-age and scale the shared observation SD by the inverse square root of the source weight. | This represents relative precision; the weighted SAM likelihood is not reproduced exactly. |",
  "| Survey and q | One VAST-standardized French–Irish Q4 index covers ages 0–7 at sampling time 0.875; q is age-specific. | Retain the native index scale, timing and age-specific q; estimate two observation SD groups for ages 0–5 and 6–7. | The index physical unit is unresolved, and tinyAM does not reproduce the full SAM likelihood. |",
  "| Outputs | SAM reports N, F, recruitment, SSB, total biomass and Fbar. | Compare N/F-at-age and the available aggregate quantities. | Total abundance is derived from SAM N-at-age and has no uncertainty. |"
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
    N_settings = list(process = "iid", init = "latent", sd_form = ~1),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:7, 9), mean_ages = 3:5),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(
      sd_form = ~0 + sd_scale,
      sd_supplied = ~relative_sd
    ),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + sd_group
    ),
    silent = silent
  )
}
