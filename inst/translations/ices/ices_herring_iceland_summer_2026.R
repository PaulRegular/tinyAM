translate <- function(source) {
  years <- 1980:2023
  ages <- 2:15
  survey <- "IS-Her-Aco-4Q/1Q"

  inputs <- source$inputs
  inputs$year_basis[!is.na(inputs$year)] <- "calendar_year"
  inputs <- inputs[!(
    (inputs$type == "catch" & inputs$measure == "numbers_at_age" & inputs$value <= 0) |
      (inputs$type == "index" & inputs$measure == "numbers_at_age" & inputs$value <= 0)
  ), , drop = FALSE]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = survey,
    sampling_times = stats::setNames(0, survey),
    assumptions = source$assumptions
  )

  obs$catch$F_age_block <- factor(ifelse(
    obs$catch$age <= 6,
    paste0("age", obs$catch$age),
    "age7plus"
  ), levels = c(paste0("age", 2:6), "age7plus"))
  obs$index$q_age <- factor(ifelse(
    obs$index$age <= 3,
    "age2to3",
    ifelse(obs$index$age <= 6, paste0("age", obs$index$age), "age7plus")
  ), levels = c("age2to3", "age4", "age5", "age6", "age7plus"))
  obs$maturity$spawn_time <- 0

  settings <- list(
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "iid", init = "latent", mu_form = ~1),
    F_settings = list(
      process = "cor_ar1", mu_form = ~0 + F_age_block, mean_ages = 5:10
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_age, sd_form = ~1)
  )

  c(list(data = obs, years = years, ages = ages), settings)
}

comparison <- function(source, spec) {
  years <- spec$years
  inputs <- source$inputs
  comparison_outputs <- source$outputs[source$outputs$year %in% years, , drop = FALSE]
  age_n <- comparison_outputs[
    comparison_outputs$measure == "numbers_at_age" & comparison_outputs$year %in% years,
    c("year", "age", "value")
  ]
  stock_weight <- source$inputs[
    source$inputs$type == "weight" & source$inputs$measure == "weight_at_age" &
      source$inputs$year %in% years,
    c("year", "age", "value")
  ]
  maturity <- source$inputs[
    source$inputs$type == "maturity" & source$inputs$measure == "maturity_at_age" &
      source$inputs$year %in% years,
    c("year", "age", "value")
  ]
  names(age_n)[[3]] <- "N"
  names(stock_weight)[[3]] <- "weight"
  names(maturity)[[3]] <- "maturity"
  derived <- Reduce(function(x, y) merge(x, y, by = c("year", "age")),
    list(age_n, stock_weight, maturity)
  )
  derived_output <- function(measure, value, notes) data.frame(
    assessment_id = source$assessment$assessment_id,
    type = "biomass", measure = measure,
    fleet = "", survey = "", sex = "combined", region = "ICES 5.a", season = "",
    year = derived$year, age = derived$age, age_group = "", value = value,
    se = NA_real_, lwr = NA_real_, upr = NA_real_, unit = "tonnes",
    source_type = "derived_official_output",
    source_reference = "Derived from MFRI 2026 tables: stock numbers, stock weights, and maturity-at-age",
    notes = notes, scenario = NA_character_, stringsAsFactors = FALSE
  )
  comparison_outputs <- rbind(
    comparison_outputs,
    derived_output(
      "biomass_at_age", derived$N * derived$weight,
      "Official N-at-age (thousand fish) multiplied by stock weight (kg/fish); no uncertainty reported."
    ),
    derived_output(
      "mature_biomass_at_age", derived$N * derived$weight * derived$maturity,
      "Official N-at-age (thousand fish) multiplied by stock weight and maturity at start of model year; no uncertainty reported."
    )
  )
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "approximate",
      definition = "Total abundance derived by summing official N-at-age over ages 2-15.",
      reason = "tinyAM represents the terminal age as a plus group; the 2024 SAM benchmark treats age 15 as a distinct age."
    ),
    biomass = list(
      status = "approximate",
      definition = "Total biomass derived from official N-at-age and the reported stock weights over ages 2-15.",
      reason = "The terminal age treatment differs, and tinyAM uses an annual weight surface on its model-year grid."
    ),
    B = list(
      status = "approximate",
      definition = "Official N-at-age multiplied by the reported stock weight at each age and year.",
      reason = "The terminal age treatment differs; derived rows have no reported uncertainty."
    ),
    S = list(
      status = "approximate",
      definition = "Official N-at-age multiplied by reported stock weight and maturity at each age and year.",
      reason = "This start-of-year common definition does not include survival to spawning; the production timing is unknown and derived rows have no uncertainty."
    ),
    ssb = list(
      status = "approximate",
      definition = "Spawning biomass from official N-at-age, reported weights, and maturity at the start of the model year.",
      reason = "The published production-run spawning timing and the current infection-related M surface were not recovered."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Same-year abundance at age 2, in the source-reported units.",
      reason = "The age matches, but tinyAM's recruitment process and initial-state treatment simplify SAM."
    ),
    N = list(
      status = "approximate",
      definition = "Annual abundance-at-age over the common 1980-2023 period.",
      reason = "tinyAM's age-15 state is a plus group, unlike the 2024 benchmark's distinct age-15 class."
    ),
    F = list(
      status = "approximate",
      definition = "Annual fishing mortality at age over the common 1980-2023 period.",
      reason = "The tinyAM process and terminal-age treatment simplify the SAM state structure."
    ),
    F_bar = list(
      status = "matched",
      definition = "Population-weighted mean F over ages 5-10, using each model's own numbers at age.",
      reason = "Recomputed from official N and F at age. The published Fbar is retained separately."
    ),
    M = list(
      status = "unavailable",
      definition = "The current age-year official M surface is not available for comparison.",
      reason = "The supplied 0.1 per-year value is only baseline M and excludes infection-related mortality."
    ),
    M_bar = list(
      status = "unavailable",
      definition = "The current age-year official M surface is not available for comparison.",
      reason = "The supplied 0.1 per-year value is only baseline M and excludes infection-related mortality."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
