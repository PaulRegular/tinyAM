translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1960:2020
  ages <- 5:15
  surveys <- c(
    "Canadian spring RV bottom-trawl survey",
    "Canadian autumn RV bottom-trawl survey",
    "EU-Spain Divisions 3NO spring bottom-trawl survey"
  )
  sampling_times <- c(
    "Canadian spring RV bottom-trawl survey" = 0.38,
    "Canadian autumn RV bottom-trawl survey" = 0.84,
    "EU-Spain Divisions 3NO spring bottom-trawl survey" = 0.38
  )

  inputs <- source$inputs
  inputs$value <- suppressWarnings(as.numeric(as.character(inputs$value)))
  inputs <- inputs[!(inputs$type %in% c("catch", "index") &
    (is.na(inputs$value) | inputs$value <= 0)), , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id, inputs,
    years = years, ages = ages,
    surveys = surveys, sampling_times = sampling_times,
    assumptions = source$assumptions
  )
  obs$index$q_key <- factor(paste(obs$index$survey, obs$index$age, sep = "_"))

  N_settings <- list(process = "off", init = "free")
  R_settings <- list(process = "rw", mu_form = NULL)
  F_settings <- list(process = "rw", mu_form = NULL, age_breaks = c(5:14, 16), mean_ages = 9:14)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption)
  catch_settings <- list(sd_form = ~0, sd_supplied = ~ I(0.01))
  index_settings <- list(
    q_form = ~ 0 + q_key,
    sd_form = ~0,
    sd_supplied = ~ I(1)
  )

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  comparison_aggregates <- c("ssb", "abundance")
  comparison_outputs <- subset(source$outputs,
    measure %in% c("SSB", "total_numbers", "recruitment", "Fbar") & year %in% years)
  trend_note <- paste("NAFO recommends interpreting trends only.",
                      "Annual estimates were read from the ADAPT base-run graphs.")
  comparison_definitions <- list(
    ssb = list(status = "approximate",
      definition = "January biomass at ages 5+ weighted by female maturity.",
      reason = trend_note),
    abundance = list(use_reported = TRUE, status = "approximate",
      definition = "January population at ages 5+, including the 15+ group.",
      reason = paste(trend_note, "The plotted scale is millions of fish despite the thousands label.")),
    recruitment = list(status = "approximate",
      definition = "January age-5 abundance in the same calendar year.",
      reason = trend_note)
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
