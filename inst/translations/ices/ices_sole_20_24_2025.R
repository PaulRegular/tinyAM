translate <- function(source) {
  years <- 1984:2024
  ages <- 1:9
  assessment_id <- source$assessment$assessment_id[[1L]]
  survey_names <- c("Q4Solesurvey1-9+", "Gillnet", "Trawl")
  translation_inputs <- source$inputs[!(
    source$inputs$type == "index" &
      source$inputs$measure == "numbers_at_age" &
      is.na(source$inputs$value)
  ), , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id,
    translation_inputs,
    years = years,
    ages = ages,
    surveys = survey_names,
    sampling_times = c(
      "Q4Solesurvey1-9+" = 0.8754645,
      Gillnet = 0.56,
      Trawl = 0.875
    ),
    assumptions = source$assumptions
  )

  obs$index$relative_sd <- 1
  q4 <- obs$index$survey == "Q4Solesurvey1-9+"
  obs$index$relative_sd[q4] <- 1 / sqrt(obs$index$relative_precision_weight[q4])
  obs$index$q_block <- ifelse(
    obs$index$survey == "Q4Solesurvey1-9+",
    ifelse(obs$index$age >= 4, "4+", as.character(obs$index$age)),
    ifelse(obs$index$age >= 5, "5+", as.character(obs$index$age))
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_block,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- factor(obs$index$survey, levels = survey_names)
  obs$maturity$spawn_time <- 0

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, age_breaks = c(2:6, 10), mean_ages = 4:8),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + sd_block, sd_supplied = ~relative_sd,
      cor_str = c(Gillnet = "ar1")
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_definitions <- list(
    recruitment = list(
      status = "matched",
      definition = "Age-1 recruitment in the same model year.",
      reason = "The source SAM and tinyAM model both use age 1 as the first modeled age."
    ),
    ssb = list(
      status = "approximate",
      definition = "Official SSB and tinyAM mature biomass for ages 1-9+.",
      reason = "SAM estimates a stock-weight process; tinyAM uses the annual reported stock weights as fixed inputs."
    ),
    abundance = list(
      status = "matched",
      definition = "Sum of abundance at ages 1-9+ in each year.",
      reason = "Official total abundance is derived from the native N-at-age surface and has no separate uncertainty estimate."
    ),
    F = list(
      status = "matched",
      definition = "Instantaneous fishing mortality by age and year.",
      reason = "SAM does not estimate age-1 F; that age remains unavailable in the official output."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Official Fbar for ages 4-8 compared with tinyAM Fbar for the same ages.",
      reason = "The source report gives the age range but not enough detail to confirm that its aggregation weights match tinyAM's abundance-weighted Fbar."
    ),
    biomass = list(
      status = "approximate",
      definition = "Official total biomass for ages 1-9+.",
      reason = "SAM estimates stock weights; tinyAM uses the observed stock-weight inputs as fixed values."
    ),
    M = list(
      status = "non_equivalent",
      definition = "Natural mortality is fixed at 0.1 per year in both models.",
      reason = "This checks consistency of a shared input and is not an estimated-M comparison."
    ),
    M_bar = list(
      status = "non_equivalent",
      definition = "Mbar is calculated from the shared fixed M input.",
      reason = "This is a fixed-input consistency check, not a comparison of estimated natural mortality."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
