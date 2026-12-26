translate <- function(source) {
  years <- 1959:2025
  ages <- 1:10
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("FO-GFS-Q3", "FO-GFS-Q1")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c("FO-GFS-Q3" = 0.65, "FO-GFS-Q1" = 0.225),
    assumptions = source$assumptions
  )

  obs$catch$sd_block <- factor(ifelse(
    obs$catch$age == 10, "age10_plus", "ages2_9"
  ), levels = c("ages2_9", "age10_plus"))
  obs$index$q_age <- factor(ifelse(
    obs$index$age <= 7, paste0("age", obs$index$age), "ages8_9"
  ), levels = c(paste0("age", 1:7), "ages8_9"))
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_age <- factor(ifelse(
    obs$index$age == 1, "age1", "ages2_9"
  ), levels = c("age1", "ages2_9"))
  obs$index$sd_block <- interaction(
    obs$index$survey, obs$index$sd_age,
    drop = TRUE, lex.order = TRUE
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp", sd_form = ~1),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(2:7, 10, 11), sd_form = ~ factor(age == 2), mean_ages = 3:7),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~0 + sd_block),
    index_settings = list(cor_str = c("FO-GFS-Q3" = "ar1"), q_form = ~0 + q_key, sd_form = ~0 + sd_block)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Sum of N-at-age over ages 1–10+ in the same year, in thousand fish.",
      reason = "The source total is derived from the complete native SAM N-at-age surface; uncertainty is unavailable for this derived sum."
    ),
    biomass = list(
      status = "matched",
      definition = "Total biomass over ages 1–10+ using the same annual stock weights.",
      reason = "The source and tinyAM use the same age range and biological inputs."
    ),
    ssb = list(
      status = "matched",
      definition = "Mature biomass over ages 1–10+ using source stock weights and maturity; pre-spawning F and M fractions are zero.",
      reason = "The native SAM SSB definition is reproduced by the same source biology and spawning-time convention."
    ),
    recruitment = list(
      status = "matched",
      definition = "Beginning-of-year age-1 abundance in the same calendar year, in thousand fish.",
      reason = "The age and units match; the recruitment and initial-state parameterizations differ."
    ),
    F = list(
      status = "approximate",
      definition = "Annual F-at-age on ages 1–10+, with source Fbar defined as the mean over ages 3–7.",
      reason = "Both models set F to zero at age 1 and share one state for ages 7-9. Initial conditions may differ."
    ),
    M = list(
      status = "matched",
      definition = "Fixed natural mortality of 0.2 per year at ages 1–10+.",
      reason = "The same fixed source M surface is supplied to tinyAM; neither model estimates an M process."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
