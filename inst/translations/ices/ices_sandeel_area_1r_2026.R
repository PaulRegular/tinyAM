translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1983:2025
  ages <- 1:4
  inputs <- source$inputs

  index <- inputs[inputs$type == "index" & inputs$age %in% ages, ]
  # These are scaled indices, not absolute fish counts to normalize to thousands.
  index$unit <- ifelse(index$survey == "Dredge", "native survey index (unit unresolved)",
    "source index scale per effort unit (RTM; absolute multiplier not stated)")
  translated_inputs <- rbind(.sandeel_annual_inputs(inputs, ages), index)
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

comparison <- .sandeel_1r_2r_comparison
