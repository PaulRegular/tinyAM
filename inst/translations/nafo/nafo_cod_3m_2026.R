translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1988:2025
  ages <- 1:8
  F_block_ages <- 2:7
  survey <- "EU Flemish Cap bottom-trawl survey"

  inputs <- source$inputs
  inputs$value <- suppressWarnings(as.numeric(as.character(inputs$value)))
  inputs <- inputs[!(inputs$type == "index" & inputs$measure != "numbers_at_age"), , drop = FALSE]
  inputs <- inputs[!(inputs$type %in% c("catch", "index") &
    (is.na(inputs$value) | inputs$value <= 0)), , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = survey,
    sampling_times = c("EU Flemish Cap bottom-trawl survey" = 0.54),
    exclude_index_years = list("EU Flemish Cap bottom-trawl survey" = 2018),
    assumptions = source$assumptions
  )

  obs$index$q_key <- factor(
    paste0("age", ifelse(obs$index$age >= 4, "4plus", obs$index$age)),
    levels = c("age1", "age2", "age3", "age4plus")
  )
  obs$index$q_power_group <- ifelse(obs$index$age == 1, "age1", NA_character_)
  # Keep a valid formula row at age 1, where there is no F state.
  obs$catch$F_age_group <- factor(
    ifelse(obs$catch$age >= 7, "age7plus", paste0("age", pmax(2L, obs$catch$age))),
    levels = c("age2", "age3", "age4", "age5", "age6", "age7plus")
  )

  translation <- attr(obs, "translation")
  translation$M$status <- "source_estimated_fixed_at_prior_median"
  translation$M$notes <- paste(
    "The source estimates M with age-specific priors; this approximation fixes",
    "tinyAM M at the reported prior medians. The posterior M estimates are not",
    "treated as observations or displayed as a direct M comparison."
  )
  attr(obs, "translation") <- translation

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(
      process = "cor_ar1", mu_form = ~ 0 + F_age_group,
      age_breaks = c(F_block_ages, 9), mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0, sd_supplied = ~ I(0.1980422)),
    index_settings = list(
      q_form = ~ 0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~ 0, sd_supplied = ~ I(0.2935604)
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_outputs <- source$outputs[!(
    source$outputs$type == "mortality" &
      source$outputs$measure == "natural_mortality_at_age"
  ), , drop = FALSE]
  comparison_definitions <- list(
    F_bar = list(
      status = "approximate",
      definition = "Official mean F over ages 3–5 compared with tinyAM N-weighted mean F over ages 3–5.",
      reason = "Both summarize ages 3–5, but tinyAM weights age-specific F by abundance."
    ),
    abundance = list(
      status = "matched",
      definition = "Common-definition total abundance over ages 1–8+.",
      reason = "Both sum abundance over the same modeled ages."
    ),
    biomass = list(
      status = "matched",
      definition = "Common-definition stock biomass over ages 1–8+.",
      reason = "The comparison uses source N and the same translated stock weights over the fitted age range."
    ),
    ssb = list(
      status = "matched",
      definition = "Common-definition mature biomass over ages 1–8+ at start of year.",
      reason = "The comparison applies the translated stock weights and maturity to source N."
    ),
    recruitment = list(
      status = "matched",
      definition = "Beginning-of-year abundance at age 1.",
      reason = "Both models define recruitment as age-1 abundance in the same calendar year."
    )
  )
  list(comparison_outputs = comparison_outputs, comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions)
}
