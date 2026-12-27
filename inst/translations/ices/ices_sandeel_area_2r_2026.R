translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1983:2025
  ages <- 1:4
  inputs <- source$inputs

  index <- inputs[inputs$type == "index" & inputs$age %in% ages, ]
  # These are scaled indices, not absolute fish counts to normalize to thousands.
  index$unit <- "native survey index (unit unresolved)"
  translated_inputs <- rbind(.sandeel_annual_inputs(inputs, ages), index)
  obs <- .database_to_tam_obs(assessment_id, translated_inputs,
    years = years, ages = ages, sampling_times = c(Dredge = .9375),
    surveys = "Dredge", assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0

  effort <- inputs[inputs$type == "covariate" & inputs$measure == "effort" &
    inputs$season == "annual", ]
  stopifnot(!anyDuplicated(effort$year), setequal(effort$year, years), all(effort$value > 0))
  fishing <- obs$catch
  fishing$log_effort <- log(effort$value[match(fishing$year, effort$year)]) - mean(log(effort$value))
  period <- cut(fishing$year, c(1982, 1998, 2004, 2009, 2025),
    labels = c("early", "middle1", "middle2", "recent"))
  fishing$F_mean_group <- interaction(period, pmin(fishing$age, 3), drop = TRUE)
  obs$catch <- fishing
  obs$catch$catch_sd_group <- factor(ifelse(obs$catch$age <= 2, "young", "old"))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "iid", mu_form = ~0 + F_mean_group + log_effort, mean_ages = 1:2),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + catch_sd_group),
    index_settings = list(q_form = ~1, sd_form = ~1)
  )
}

comparison <- .sandeel_1r_2r_comparison
