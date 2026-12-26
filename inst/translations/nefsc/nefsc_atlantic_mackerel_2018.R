translate <- function(source) {
  years <- 1968:2016
  ages <- 1:10
  surveys <- c("NEFSC Albatross spring trawl", "NEFSC Bigelow spring trawl")

  inputs <- source$inputs
  keep_index <- inputs$type == "index" &
    inputs$measure == "numbers_at_age" &
    inputs$survey %in% surveys &
    ((inputs$survey == surveys[[1L]] & inputs$age >= 3 & inputs$age <= 10) |
      (inputs$survey == surveys[[2L]] & inputs$age >= 3 & inputs$age <= 7))
  inputs <- inputs[inputs$type != "index" | keep_index, , drop = FALSE]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id[[1L]],
    inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c(
      "NEFSC Albatross spring trawl" = 95.7 / 365,
      "NEFSC Bigelow spring trawl" = 95.7 / 365
    ),
    assumptions = source$assumptions
  )

  obs$catch$age_factor <- factor(obs$catch$age, levels = ages)

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "cor_ar1", mu_form = ~ 0 + age_factor, mean_ages = 6:10),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 1)
  )
}
