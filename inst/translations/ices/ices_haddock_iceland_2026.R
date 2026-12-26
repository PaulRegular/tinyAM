# Icelandic haddock, ICES 2026. The final year includes the spring survey only.
translate <- function(source) {
  years <- 1979:2026
  ages <- 1:12
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, assumptions = source$assumptions
  )

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)
  )
}
