translate <- function(source) {
  years <- 1995:2025
  ages <- 3:10

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = "Coastal swept-area index",
    sampling_times = c("Coastal swept-area index" = 0.8),
    assumptions = source$assumptions
  )

  obs$index$q_key <- factor(
    ifelse(
      obs$index$age <= 4,
      paste0("age", obs$index$age),
      ifelse(obs$index$age <= 9, "ages5_9", "age10_plus")
    ),
    levels = c("age3", "age4", "ages5_9", "age10_plus")
  )
  obs$maturity$spawn_time <- 0.8

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(
      process = "cor_rw",
      mu_form = NULL,
      age_breaks = c(3:7, 10, 11),
      mean_ages = 4:8
    ),
    M_settings = list(
      process = "off",
      mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~1)
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  ages <- spec$ages
  inputs <- source$inputs
  source_N <- source$outputs[
    source$outputs$measure == "numbers_at_age" &
      source$outputs$year %in% years &
      source$outputs$age %in% ages,
    , drop = FALSE
  ]
  source_weight <- source$inputs[
    source$inputs$type == "weight" &
      source$inputs$measure == "weight_at_age" &
      source$inputs$year %in% years &
      source$inputs$age %in% ages,
    , drop = FALSE
  ]
  state_key <- function(x) paste(x$year, x$age)
  weight_index <- match(state_key(source_N), state_key(source_weight))
  if (anyNA(weight_index) || anyDuplicated(state_key(source_N)) ||
    anyDuplicated(state_key(source_weight))) {
    cli::cli_abort("Official N and stock weight do not align on the comparison grid.")
  }
  biomass_at_age <- source_N
  biomass_at_age$type <- "biomass"
  biomass_at_age$measure <- "biomass_at_age"
  biomass_at_age$value <- source_N$value * source_weight$value[weight_index]
  biomass_at_age$se <- biomass_at_age$lwr <- biomass_at_age$upr <- NA_real_
  biomass_at_age$unit <- "tonnes"
  biomass_at_age$source_type <- "derived_source_output"
  biomass_at_age$source_reference <- "Derived from AFWG 2026 Tables 2.2.13 and 2.2.19"
  biomass_at_age$notes <- paste(
    "Point estimate derived as official N-at-age in thousand fish multiplied by",
    "official stock weight in kg per fish; age 10 is the 10+ group.",
    "Age-specific uncertainty is unavailable."
  )
  comparison_outputs <- rbind(source$outputs, biomass_at_age)
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar", "M_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "approximate",
      definition = "Total abundance across ages 3-10, with age 10 representing the source 10+ group.",
      reason = "tinyAM does not expand hidden ages within the source plus group."
    ),
    biomass = list(
      status = "approximate",
      definition = "Biomass across the common modeled ages 3-10, using source stock weights.",
      reason = "Age 2 is excluded to align tinyAM recruitment with the official age-3 recruitment; age 10 is a terminal plus group."
    ),
    B = list(
      status = "matched",
      definition = "Annual biomass at age from official numbers-at-age and stock weight; age 10 is the 10+ group.",
      reason = "Derived point estimate; age-specific N uncertainty is unavailable."
    ),
    ssb = list(
      status = "approximate",
      definition = "Mature biomass over ages 3-10 at survey time 0.8, using source stock weights and maturity.",
      reason = "Age 2 is excluded; the official native SSB over the full age range remains available in the reference."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-3 recruitment in thousand fish.",
      reason = "Both series describe recruitment at age 3; tinyAM uses a random walk and its own initial-state treatment."
    ),
    F = list(
      status = "approximate",
      definition = "Annual fishing mortality at ages 3-10.",
      reason = "Both models share F across ages 7-9 and correlate F increments. The translation excludes age 2."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Abundance-weighted F over ages 4-8.",
      reason = "This common definition is derived from age-specific F and N; the native SAM output is an arithmetic mean."
    ),
    M = list(
      status = "matched",
      definition = "Fixed annual natural mortality at ages 3-10.",
      reason = "The same values are supplied to tinyAM; this checks input translation, not mortality estimation."
    ),
    M_bar = list(
      status = "matched",
      definition = "Abundance-weighted fixed M over ages 3-10.",
      reason = "The same fixed age-specific M inputs are used; this is an input consistency check."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
