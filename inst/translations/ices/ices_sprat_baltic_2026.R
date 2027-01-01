# Baltic sprat, ICES 2026. The 2026 recruitment estimate is outside this fit.
translate <- function(source) {
  years <- 1974:2025
  ages <- 1:8
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages,
    surveys = c(
      "BIAS_October_SD22_29_32_recent",
      "BIAS_October_SD22_29_early",
      "BASS_May_SD24_26_28",
      "BIAS_October_age0_shifted_to_age1"
    ),
    assumptions = source$assumptions
  )

  obs$index$sd_block <- factor(obs$index$survey)
  obs$maturity$spawn_time <- 0.4
  q_age <- as.character(cut_ages(obs$index$age, c(1:6, 8)))
  obs$index$q_key <- interaction(obs$index$survey, q_age,
    drop = TRUE, sep = "."
  )
  # WGBFAS 2026 Table 7.16 assigns a distinct power to age 1 in each survey.
  obs$index$q_power_group <- with(
    obs$index, ifelse(age == 1, as.character(survey), NA_character_)
  )

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "latent"),
    N_settings = list(process = "iid", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:7, 9), mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~ 0 + sd_block
    )
  )
}
