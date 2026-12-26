translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1987:2025
  ages <- 1:4
  inputs <- source$inputs

  catch <- inputs[inputs$type == "catch" & inputs$measure == "numbers_at_age" &
    inputs$age %in% ages, ]
  annual_catch <- stats::aggregate(value ~ year + age, catch, sum)
  annual_rows <- function(rows, values) {
    out <- rows[match(paste(values$year, values$age), paste(rows$year, rows$age)), ]
    out$value <- values$value
    out$season <- "annual"
    out
  }
  catch_rows <- annual_rows(catch, annual_catch)
  catch_rows$transformation <- "Analysis only: sum first- and second-half catch numbers at the same year and age; retain 2025 zeros."

  m <- inputs[inputs$type == "M" & inputs$age %in% ages, ]
  m_rows <- annual_rows(m, stats::aggregate(value ~ year + age, m, sum))
  m_rows$basis <- "per_year"
  m_rows$unit <- "per year"
  m_rows$transformation <- "Analysis only: add the two integrated half-year M hazards at the same year and age."
  biology <- inputs[inputs$type %in% c("weight", "maturity") &
    inputs$season == "1" & inputs$age %in% ages, ]
  biology$season <- "annual"
  index <- inputs[inputs$type == "index" & inputs$age %in% ages, ]
  # Retain the numerical survey scale; these are not absolute fish counts.
  index$unit <- "native survey index (unit unresolved)"
  translated_inputs <- rbind(catch_rows, m_rows, biology, index)
  obs <- .database_to_tam_obs(assessment_id, translated_inputs,
    years = years, ages = ages, sampling_times = c(Dredge = .9375, Acoustic = .3),
    surveys = c("Dredge", "Acoustic"), assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0
  effort <- inputs[inputs$type == "covariate" & inputs$measure == "effort" &
    inputs$season == "annual", ]
  stopifnot(!anyDuplicated(effort$year), setequal(effort$year, years),
    all(effort$value >= 0), mean(effort$value) > 0)
  obs$catch$relative_effort <- effort$value[match(obs$catch$year, effort$year)] / mean(effort$value)
  obs$catch$catch_sd_group <- factor(ifelse(obs$catch$age <= 2, "young", "old"))
  obs$index$q_group <- factor(ifelse(obs$index$survey == "Dredge", "Dredge1",
    paste0("Acoustic", pmin(obs$index$age, 3))))
  obs$index$sd_group <- factor(obs$index$survey)

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "off", mu_form = ~ factor(pmin(age, 3)) + relative_effort, age_breaks = c(1:3, 5), mean_ages = 1:2),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + catch_sd_group),
    index_settings = list(q_form = ~0 + q_group, sd_form = ~0 + sd_group)
  )
}

ssb_warning <- "Exploratory result: SSB has non-finite upper uncertainty limits. The abundance scale is poorly resolved; numerical convergence alone does not make this a usable assessment comparison."

comparison <- function(source, spec) {
  catch_reporting <- .sandeel_catch_reporting(source$inputs, spec$ages, zero_catch = "mean_weight")
  comparison_outputs <- source$outputs[!(source$outputs$measure == "fishing_mortality_at_age" &
    source$outputs$season != "annual"), ]
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_definitions <- list(
    N = list(status = "approximate", definition = "January abundance at ages 1-4+.",
      reason = "Annual dynamics approximate the seasonal model; July age-0 states are omitted."),
    F = list(status = "approximate", definition = "Annual integrated F at ages 1-4+.",
      reason = "Log F varies with relative annual effort, with three age effects. Exact zero F in 2025 is not enforced. Zero source F has no percent difference."),
    F_bar = list(status = "approximate", definition = "January-N-weighted annual F over ages 1-2.",
      reason = "Recalculated from annual F and January N, rather than native arithmetic Fbar. Official F in 2025 is zero; terminal percent difference is unavailable."),
    M = list(status = "matched", definition = "Sum of supplied integrated half-year M hazards at each year and age.",
      reason = "Fixed-M input consistency only; time-varying M is supplied, not estimated."),
    M_bar = list(status = "approximate", definition = "January-N-weighted supplied annual M over ages 1-4+.",
      reason = "Differences arise from N weights, not M estimation."),
    recruitment = list(status = "approximate", definition = "January age-1 abundance in the same calendar year.",
      reason = "Official January N1 replaces native July age-0 recruitment for this comparison; no cohort-year shift."),
    ssb = list(status = "approximate", definition = "January SSB over ages 1-4+ under shared first-half biology.",
      reason = "Annual dynamics replace seasonal dynamics, with rounded source inputs."),
    abundance = list(status = "approximate", definition = "January abundance summed over ages 1-4+.",
      reason = "Later July age-0 recruits are excluded from this simultaneous population."),
    biomass = list(status = "approximate", definition = "January biomass over ages 1-4+ under shared first-half weights.",
      reason = "Reported weights are rounded; native aggregates remain separate source context."))
  list(
    catch_reporting = catch_reporting,
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
