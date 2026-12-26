# North Sea plaice, ICES 2026. The advice forecast falls outside the fit.
translate <- function(source) {
  years <- 1957:2025
  ages <- 1:10
  surveys <- c("BTS-Isis", "BTS-IBTS Q3", "SNS1", "SNS2", "IBTS Q1")
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, surveys = surveys, assumptions = source$assumptions
  )
  obs$index$sd_block <- factor(obs$index$survey)
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE, sep = ".")

  # The last fishing mortality state applies to ages 9 and 10+.
  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:9, 11), mean_ages = 2:6
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_block)
  )
}
