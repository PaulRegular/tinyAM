translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1983:2025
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
  catch_rows$transformation <- "Analysis only: sum first- and second-half catch numbers at the same year and age."

  m <- inputs[inputs$type == "M" & inputs$age %in% ages, ]
  m_rows <- annual_rows(m, stats::aggregate(value ~ year + age, m, sum))
  m_rows$basis <- "per_year"
  m_rows$unit <- "per year"
  m_rows$transformation <- "Analysis only: add the two integrated half-year M hazards at the same year and age."

  biology <- inputs[inputs$type %in% c("weight", "maturity") &
    inputs$season == "1" & inputs$age %in% ages, ]
  biology$season <- "annual"
  index <- inputs[inputs$type == "index" & inputs$age %in% ages, ]
  # These are scaled indices, not absolute fish counts to normalize to thousands.
  index$unit <- ifelse(index$survey == "Dredge", "native survey index (unit unresolved)",
    "source index scale per effort unit (RTM; absolute multiplier not stated)")
  translated_inputs <- rbind(catch_rows, m_rows, biology, index)
  obs <- .database_to_tam_obs(assessment_id, translated_inputs,
    years = years, ages = ages, sampling_times = c(Dredge = .9375, RTM = 0),
    surveys = c("Dredge", "RTM"), assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0

  effort <- inputs[inputs$type == "covariate" & inputs$measure == "effort" &
    inputs$season == "annual", ]
  stopifnot(!anyDuplicated(effort$year), setequal(effort$year, years), all(effort$value > 0))
  fishing <- obs$catch
  fishing$log_effort <- log(effort$value[match(fishing$year, effort$year)]) - mean(log(effort$value))
  period <- cut(fishing$year, c(1982, 1998, 2021, 2025), labels = c("early", "middle", "late"))
  fishing$F_mean_group <- interaction(period, pmin(fishing$age, 3), drop = TRUE)
  obs$catch <- fishing
  obs$catch$catch_sd_group <- factor(ifelse(obs$catch$age <= 2, "young", "old"))
  obs$index$index_sd_group <- factor(ifelse(obs$index$survey == "Dredge", "Dredge_1",
    ifelse(obs$index$age == 1, "RTM_1", "RTM_2_3")))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "iid", mu_form = ~0 + F_mean_group + log_effort, mean_ages = 1:2),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + catch_sd_group),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + index_sd_group)
  )
}

comparison <- function(source, spec) {
  catch_reporting <- .sandeel_catch_reporting(source$inputs, spec$ages)
  comparison_outputs <- source$outputs[!(source$outputs$measure == "fishing_mortality_at_age" &
    source$outputs$season != "annual"), ]
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_definitions <- list(
    N = list(status = "approximate", definition = "January abundance at ages 1-4+.",
      reason = "An annual model approximates the two-season assessment; July age-0 states are omitted."),
    F = list(status = "approximate", definition = "Annual integrated F at ages 1-4+.",
      reason = "The annual F mean uses effort and source age/period groups, with independent residual states."),
    F_bar = list(status = "approximate", definition = "January-N-weighted annual F over ages 1-2.",
      reason = "Recalculated from official annual F and January N, rather than comparing native arithmetic Fbar."),
    M = list(status = "matched", definition = "Sum of the supplied integrated half-year M hazards at each age.",
      reason = "Fixed-M input consistency only; M is not estimated in either fit."),
    M_bar = list(status = "approximate", definition = "January-N-weighted fixed annual M over ages 1-4+.",
      reason = "Any difference comes from N weights, not M estimation. This is not evidence of estimated-M agreement."),
    recruitment = list(status = "approximate", definition = "January age-1 abundance in the same calendar year.",
      reason = "Official January N at age 1 replaces native July age-0 recruitment for this comparison; no cohort-year shift."),
    ssb = list(status = "approximate", definition = "January SSB over ages 1-4+ under shared first-half biology.",
      reason = "Same timing and biology, but annual rather than seasonal population dynamics and rounded source inputs."),
    abundance = list(status = "approximate", definition = "January total abundance over ages 1-4+.",
      reason = "The later July age-0 recruits are not added to January abundance."),
    biomass = list(status = "approximate", definition = "January biomass over ages 1-4+ under shared first-half weights.",
      reason = "Reported weights are rounded; source native aggregates are retained separately."))
  list(
    catch_reporting = catch_reporting,
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
