translate <- function(source) {
  years <- 1981:2023
  ages <- 1:8
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("BTS+COAST", "BSAS")

  inputs_for_obs <- source$inputs
  source_weight <- inputs_for_obs[
    inputs_for_obs$type == "weight" & inputs_for_obs$measure == "weight_at_age",
    , drop = FALSE
  ]
  fitted_weight <- source$outputs[
    source$outputs$type == "biology" & source$outputs$measure == "weight_at_age",
    , drop = FALSE
  ]
  weight_grid <- expand.grid(year = years, age = ages)
  key <- function(x) paste(x$year, x$age, sep = "\034")
  missing_weight <- weight_grid[!key(weight_grid) %in% key(source_weight), , drop = FALSE]
  fitted_index <- match(key(missing_weight), key(fitted_weight))
  if (anyNA(fitted_index)) {
    cli::cli_abort("The SAM-fitted stock-weight surface does not fill every missing source-weight cell.")
  }
  weight_supplement <- source_weight[rep(1L, nrow(missing_weight)), , drop = FALSE]
  weight_supplement$year <- missing_weight$year
  weight_supplement$year_basis <- "calendar_year"
  weight_supplement$age <- missing_weight$age
  weight_supplement$value <- fitted_weight$value[fitted_index]
  weight_supplement$source_type <- "derived_source_output"
  weight_supplement$source_reference <- paste(
    unique(fitted_weight$source_reference), collapse = "; "
  )
  weight_supplement$transformation <- paste(
    "For missing year-age cells only, use the official SAM fitted latent stock-weight estimate exp(logSW).",
    "Observed weight inputs are retained unchanged; no canonical input values are replaced."
  )
  weight_supplement$notes <- "Analysis-only supplement because tinyAM requires a complete fixed weight surface; the fitted SAM surface is an estimated biological quantity."
  inputs_for_obs <- rbind(inputs_for_obs, weight_supplement)

  obs <- .database_to_tam_obs(
    assessment_id,
    inputs_for_obs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c("BTS+COAST" = 0.705, BSAS = 0.705),
    assumptions = source$assumptions
  )

  obs$catch$sd_group <- factor(
    ifelse(obs$catch$age == 1, "age1",
      ifelse(obs$catch$age <= 6, "ages2_6", "ages7_8")
    ),
    levels = c("age1", "ages2_6", "ages7_8")
  )

  obs$index$q_group <- ifelse(
    obs$index$survey == "BTS+COAST",
    ifelse(obs$index$age <= 5, as.character(obs$index$age), "6+"),
    ifelse(obs$index$age <= 6, as.character(obs$index$age), "7+")
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_group,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_group <- ifelse(
    obs$index$survey == "BTS+COAST",
    ifelse(obs$index$age == 1, "BTS_age1",
      ifelse(obs$index$age <= 5, "BTS_ages2_5", "BTS_ages6_7")
    ),
    ifelse(obs$index$age == 1, "BSAS_age1", "BSAS_ages2_8")
  )
  obs$index$sd_group <- factor(obs$index$sd_group)
  obs$catch$F_sd_group <- factor(
    ifelse(obs$catch$age == 1, "age1",
      ifelse(obs$catch$age == 2, "age2",
        ifelse(obs$catch$age <= 4, "ages3_4", "ages5_8")
      )
    ),
    levels = c("age1", "age2", "ages3_4", "ages5_8")
  )
  obs$maturity$spawn_time <- 0

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL,
      sd_form = ~0 + F_sd_group, age_breaks = c(1:7, 9), mean_ages = 2:6
    ),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~0 + sd_group),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + sd_group,
      cor_str = stats::setNames("ar1", surveys[1])
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_outputs <- source$outputs
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total abundance summed over ages 1-8+ in the same year.",
      reason = "The source age-specific N and modeled age range are available; uncertainty for the sum is not propagated."
    ),
    biomass = list(
      status = "matched",
      definition = "Total biomass over ages 1-8+ using the completed fixed weight surface shared by the common-definition calculations.",
      reason = "Common-definition biomass applies official N to the same completed weight surface used by tinyAM; it is not SAM native biomass from its latent weight estimates."
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year mature biomass over ages 1-8+ using official N and the shared translated weight and maturity surfaces.",
      reason = "This common-definition value applies official N to the same weight and maturity surfaces used by tinyAM; zero pre-spawning F/M preserves the start-of-year definition, but the value is not native SAM SSB."
    ),
    F_bar = list(
      status = "matched",
      definition = "N-weighted F over ages 2-6, matching tinyAM's population-weighted mean.",
      reason = "The official age-specific N and F surfaces allow calculation under the same age range and weighting."
    ),
    M_bar = list(
      status = "matched",
      definition = "N-weighted fixed M over ages 2-6.",
      reason = "M is fixed to the same source age-specific input in tinyAM; this is an input consistency check, not an estimated fit comparison."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
