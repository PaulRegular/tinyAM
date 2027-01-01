# Northeast Arctic cod, 2026. Keep biology to age 15 for the 12+ group.
translate <- function(source) {
  years <- 1946:2026
  ages <- 3:12
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = 3:15, assumptions = source$assumptions
  )
  obs$index$q_key <- interaction(
    obs$index$survey, pmin(obs$index$age, 11), drop = TRUE, lex.order = TRUE
  )

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "rw", mu_form = NULL, sd_form = ~ factor(age == 3)),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(cor_str = "ar1", q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)
  )
}
