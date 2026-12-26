translate <- function(source) {
  years <- 1993:2025
  ages <- 0:8
  assessment_id <- source$assessment$assessment_id[[1]]
  survey <- "FRA_IRL_IBTS"

  obs <- .database_to_tam_obs(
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
  if (anyNA(catch_index)) cli::cli_abort("Catch weights do not cover the translated catch grid.")
  obs$catch$relative_sd <- 1 / sqrt(catch_weight$value[catch_index])
  obs$catch$sd_scale <- 1

  obs$index$sd_age <- ifelse(obs$index$age <= 5, "ages0_5", "ages6_7")
  obs$index$sd_group <- interaction(
    obs$index$survey, obs$index$sd_age,
    drop = TRUE, lex.order = TRUE
  )

  list(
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
    )
  )
}

comparison <- function(source, spec) {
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
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
