translate <- function(source) {
  years <- 1981:2025
  ages <- 0:7
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("WCIBTS.Q1", "SCO.Q1", "SWC.Q4")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c(
      "WCIBTS.Q1" = 0.125,
      "SCO.Q1" = 0.125,
      "SWC.Q4" = 0.8530996
    ),
    assumptions = source$assumptions
  )

  obs$catch$sd_block <- factor(
    ifelse(obs$catch$age == 0, "age0",
      ifelse(obs$catch$age == 7, "age7_plus", "ages1_6")
    ),
    levels = c("age0", "ages1_6", "age7_plus")
  )

  obs$index$q_age <- ifelse(
    obs$index$survey == "SWC.Q4",
    ifelse(obs$index$age <= 5, paste0("age", obs$index$age), "age6_7"),
    ifelse(obs$index$age <= 4, paste0("age", obs$index$age), "age5_6")
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$relative_sd <- 1
  has_weight <- is.finite(obs$index$relative_precision_weight)
  obs$index$relative_sd[has_weight] <-
    1 / sqrt(obs$index$relative_precision_weight[has_weight])

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mean_ages = 1:3),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~0 + sd_block),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + survey,
      sd_supplied = ~relative_sd
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  list(comparison_outputs = comparison_outputs)
}
