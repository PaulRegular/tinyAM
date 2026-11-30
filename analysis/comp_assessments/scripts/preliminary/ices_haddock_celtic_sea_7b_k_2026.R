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
comparison_outputs <- source$outputs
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
    reason = "Both values use the fitted SAM age-0 abundance."
  ),
  F_bar = list(
    status = "approximate",
    definition = "F averaged over ages 3–5.",
    reason = "The official Fbar is the arithmetic mean; tinyAM reports its population-weighted mean over the same ages."
  ),
  F = list(
    status = "approximate",
    definition = "Annual fishing mortality at ages 0–8+.",
    reason = "SAM shares the age-7/8 state and uses correlated age innovations; tinyAM estimates its own full-age process."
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
  "| N and recruitment | Age-0 recruitment follows a log random walk; N variance separates age 0 from ages 1–8. | Use IID N survival deviations and a separate random-walk recruitment process. | Variance sharing and initial-state integration differ. |",
  "| F | F follows a temporal random walk with AR(1) age correlation; ages 7 and 8 share a state, and age-0 F is fixed at zero. Fbar is the arithmetic mean over ages 3–5. | Use a correlated random walk over ages 0–8 and mean ages 3–5. | tinyAM estimates age-0 F and reports an N-weighted Fbar. |",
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
  # Earlier fits from default and source-based starts both failed convergence checks.
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp", sd_form = ~1),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 3:5),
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
