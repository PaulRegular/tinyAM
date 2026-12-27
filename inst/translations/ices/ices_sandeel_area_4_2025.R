translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1993:2024
  ages <- 1:4
  inputs <- source$inputs

  # With constant supplied M0 and F0=0, the juvenile index is proportional to next January N1.
  m0 <- inputs[inputs$type == "M" & inputs$age == 0 & inputs$season == "2", ]
  f0 <- source$outputs[source$outputs$measure == "fishing_mortality_at_age" &
    source$outputs$age == 0 & source$outputs$season == "annual", ]
  stopifnot(setequal(m0$year, years), length(unique(m0$value)) == 1L, all(m0$value > 0),
    setequal(f0$year, years), all(f0$value == 0))
  index <- inputs[inputs$type == "index", ]
  index_mapping <- data.frame(source_survey = index$survey, source_year = index$year,
    source_age = index$age, value = index$value)
  index$survey <- paste0(index$survey, " (source age ", index$age, ")")
  juvenile <- index$age == 0
  index$year[juvenile] <- index$year[juvenile] + 1L
  index$age[juvenile] <- 1L
  index$season <- "annual"
  index$transformation[juvenile] <- "Analysis only: link the original age-0 index to next January age-1 abundance. Constant supplied M0 and zero age-0 F imply a constant q multiplier; observed index values are unchanged."
  index_mapping$survey <- index$survey
  index_mapping$model_year <- index$year
  index_mapping$model_age <- index$age
  index_mapping$included <- index$year %in% years & !is.na(index$value)
  index <- index[index$year %in% years, ]
  index$unit <- "native survey index (unit unresolved)"
  sampling_times <- c("Dredge (source age 0)" = 0, "Dredge (source age 1)" = .9375,
    "Dredge2 (source age 0)" = 0, "Dredge2 (source age 1)" = .9375)
  translated_inputs <- rbind(.sandeel_annual_inputs(inputs, ages), index)
  obs <- .database_to_tam_obs(assessment_id, translated_inputs, years = years, ages = ages,
    surveys = names(sampling_times), sampling_times = sampling_times, assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0
  obs$catch$catch_sd_group <- factor(ifelse(obs$catch$age <= 2, "young", "old"))
  obs$index$q_group <- obs$index$sd_group <- factor(obs$index$survey)
  mapping <- index_mapping[index_mapping$included, ]
  key_index <- function(z, year) paste(z$survey, year)
  obs$index$source_year <- mapping$source_year[match(key_index(obs$index, obs$index$year),
    key_index(mapping, mapping$model_year))]
  obs$index$source_age <- mapping$source_age[match(key_index(obs$index, obs$index$year),
    key_index(mapping, mapping$model_year))]

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "rw", mu_form = NULL, mean_ages = 1:2),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + catch_sd_group),
    index_settings = list(q_form = ~0 + q_group, sd_form = ~0 + sd_group)
  )
}

ssb_warning <- "Exploratory result: SSB has non-finite upper uncertainty limits. Numerical convergence alone does not establish a usable abundance scale."

comparison <- function(source, spec) {
  comparison_definitions <- list(
    N = list(status = "approximate", definition = "January N at ages 1-4+.",
      reason = "Annual dynamics replace seasonal dynamics; source M and biology are rounded."),
    F = list(status = "approximate", definition = "Annual integrated F at ages 1-4+.",
      reason = "Independent random-walk F increments replace common effort-proportional states. Exact zero F in 2009/2024 is not enforced; zero denominators have no percent difference."),
    F_bar = list(status = "approximate", definition = "January-N-weighted annual F over ages 1-2.",
      reason = "Recalculated from official annual F/N, rather than native arithmetic Fbar. Terminal source F is zero."),
    M = list(status = "matched", definition = "Sum of the supplied integrated seasonal M hazards.",
      reason = "Fixed-M input consistency only; M is not estimated."),
    M_bar = list(status = "approximate", definition = "January-N-weighted fixed annual M at ages 1-4+.",
      reason = "Any difference arises from N weights, not M estimation."),
    recruitment = list(status = "approximate", definition = "January age-1 abundance in the same calendar year.",
      reason = "Reference uses official January N1; native July age-0 recruitment remains separate. Reference years are not shifted."),
    ssb = list(status = "approximate", definition = "January SSB at ages 1-4+ under shared first-half biology.",
      reason = "Annual dynamics approximate the two-season assessment."),
    abundance = list(status = "approximate", definition = "January abundance summed over ages 1-4+.",
      reason = "July age-0 recruits are not added to January abundance."),
    biomass = list(status = "approximate", definition = "January biomass at ages 1-4+ under shared first-half weights.",
      reason = "Rounded source weights; native aggregates remain separate source context."))
  .sandeel_comparison(source, spec, comparison_definitions, zero_catch = "check_landings")
}
