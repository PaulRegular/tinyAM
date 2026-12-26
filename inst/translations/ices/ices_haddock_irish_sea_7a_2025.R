translate <- function(source) {
  years <- 1993:2024
  ages <- 0:5

  analysis_inputs <- source$inputs
  missing_index <- analysis_inputs$type == "index" &
    is.na(analysis_inputs$value)
  analysis_inputs <- analysis_inputs[!missing_index, , drop = FALSE]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    analysis_inputs,
    years = years,
    ages = ages,
    surveys = c("NIGFS-WIBTS-Q1", "NIGFS-WIBTS-Q4", "NI-MIK", "UK-FSPW"),
    assumptions = source$assumptions
  )
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age,
    drop = TRUE, lex.order = TRUE
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "off", mu_form = ~ factor(age) + factor(year),
      mean_ages = 2:4),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + survey)
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  comparison_outputs <- source$outputs[
    source$outputs$assessment_id == source$assessment$assessment_id[[1]] &
      source$outputs$year >= min(years) & source$outputs$year <= max(years), , drop = FALSE
  ]
  comparison_aggregates <- c("ssb", "recruitment", "F_bar")
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Annual SSB as reported by ICES, compared with tinyAM mature biomass.",
      reason = "The report does not provide all spawning-time details needed to confirm that the tinyAM and ASAP biomass calculations use identical timing."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-0 recruitment in the same year, in thousands of fish.",
      reason = "The age and unit match; tinyAM's process and initial-state treatment are simplified."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "Official Fbar over ages 2-4; tinyAM Fbar is N-weighted.",
      reason = "Official N-at-age is unavailable, so the official Fbar cannot be re-expressed using tinyAM's population weighting."
    ),
    M = list(
      status = "approximate",
      definition = "Fixed M-at-age input from the 2016 Lorenzen table, ages 0-5.",
      reason = "The exact M vector in the 2025 ASAP fit was not recovered; equality in the dashboard checks input mapping only."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
