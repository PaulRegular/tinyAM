# North Sea saithe, ICES 2026. Retain the source ages for the 8+ group.
translate <- function(source) {
  years <- 1967:2025
  ages <- 3:8
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = 3:10, surveys = "NS-IBTS Q3-Q4",
    sampling_times = c("NS-IBTS Q3-Q4" = 0.75),
    assumptions = source$assumptions
  )

  obs$catch$F_sd_group <- factor(pmin(obs$catch$age, 6L))
  obs$catch$sd_block <- cut_ages(obs$catch$age, c(3, 4, 6, 10))
  levels(obs$catch$sd_block) <- c("age3", "age4_5", "age6_plus")
  obs$index$q_age <- cut_ages(obs$index$age, c(3, 4, 5, 6, 8))

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "cor_rw", sd_form = ~ 0 + F_sd_group, mean_ages = 4:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_block, cor_str = "ar1"),
    index_settings = list(q_form = ~ mono(q_age), sd_form = ~ 1, cor_str = "ar1")
  )
}

comparison <- function(source, spec) {
  # SAM reports one fishing mortality for ages 9 and 10+. Represent it at both ages.
  comparison_outputs <- source$outputs
  f_plus <- comparison_outputs[
    comparison_outputs$type == "mortality" &
      comparison_outputs$measure == "fishing_mortality_at_age" &
      !is.na(comparison_outputs$age_group) &
      comparison_outputs$age_group == "9+", ,
    drop = FALSE
  ]
  f_plus$age <- 10L
  f_plus$age_group <- "10+"
  f_plus$notes <- paste(
    f_plus$notes,
    "The source model constrains ages 9 and 10+ to one F state; duplicated here only to align common comparison ages."
  )
  comparison_outputs <- rbind(comparison_outputs, f_plus)
  shared_f <- comparison_outputs$measure == "fishing_mortality_at_age" &
    comparison_outputs$age_group %in% "9+"
  comparison_outputs$age_group[shared_f] <- NA_character_
  comparison_outputs$notes[shared_f] <- paste(
    comparison_outputs$notes[shared_f],
    "The shared F state is displayed at age 9 and repeated at age 10+; it is not a pooled age-group rate."
  )
  list(comparison_outputs = comparison_outputs)
}
