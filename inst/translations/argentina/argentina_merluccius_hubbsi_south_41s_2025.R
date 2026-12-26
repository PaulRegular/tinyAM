translate <- function(source) {
  years <- 1986:2024
  ages <- 1:7
  survey <- "INIDEP global winter survey"

  model_inputs <- source$inputs
  is_weight <- !is.na(model_inputs$type) & model_inputs$type == "weight" &
    !is.na(model_inputs$measure) & model_inputs$measure == "weight_at_age"
  keep <- !is_weight | (!is.na(model_inputs$season) & model_inputs$season == "1 July")
  model_inputs <- model_inputs[keep, , drop = FALSE]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    model_inputs,
    years = years,
    ages = ages,
    surveys = survey,
    sampling_times = stats::setNames(0.5, survey),
    assumptions = source$assumptions
  )

  N_settings <- list(process = "off", init = "exp")
  R_settings <- list(process = "iid", mu_form = ~1)
  F_settings <- list(process = "rw", mu_form = NULL, mean_ages = 3:6)
  M_settings <- attr(obs, "translation")$M$settings
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~1, sd_form = ~1)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = N_settings,
    R_settings = R_settings,
    F_settings = F_settings,
    M_settings = M_settings,
    catch_settings = catch_settings,
    index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  ssb_rows <- comparison_outputs$type == "biomass" &
    comparison_outputs$measure == "spawning_biomass"
  comparison_outputs$measure[ssb_rows] <- "SSB"
  comparison_aggregates <- c("ssb", "recruitment", "biomass")
  comparison_definitions <- list(
    N = list(
      status = "approximate",
      definition = "Official beginning-of-year numbers at ages 1-6 and 7+",
      reason = "Population dynamics and the source age-structured likelihood are simplified."
    ),
    ssb = list(
      status = "approximate",
      definition = "Official spawning biomass, reported as spawning_biomass",
      reason = "tinyAM uses the source July weight, maturity and fixed M schedules, but simplifies the population and spawning calculations."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Official recruitment at age 1",
      reason = "tinyAM uses an IID recruitment process rather than the source model's recruitment structure."
    ),
    biomass = list(
      status = "approximate",
      definition = "Official total biomass",
      reason = "The population dynamics and biomass calculation are simplified in tinyAM."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
