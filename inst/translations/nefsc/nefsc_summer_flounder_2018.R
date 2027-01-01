translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1982:2016
  ages <- 0:7
  survey_names <- c("NEFSC Bigelow spring trawl", "NEFSC Bigelow fall trawl")

  inputs <- source$inputs
  inputs <- inputs[!(inputs$type == "catch" &
    inputs$measure == "numbers_at_age" &
    inputs$fleet != "Published total"), , drop = FALSE]
  obs <- .database_to_tam_obs(
    assessment_id, inputs,
    years = years, ages = ages,
    weight_survey = "", surveys = survey_names,
    assumptions = source$assumptions
  )

  # Table A40 reports zero for every spring age-0 index. Those rows
  # contribute no lognormal observations and cannot identify a separate q.
  spring_zero <- obs$index$survey == survey_names[1] & obs$index$age == 0
  if (!any(obs$index$obs[spring_zero] > 0, na.rm = TRUE)) {
    obs$index <- droplevels(obs$index[!spring_zero, ])
  }

  # SAW-66 F2018_BASE_V2 retains three selectivity periods. Use a common
  # reference at true age 4 to separate annual intensity from relative F at age.
  period <- cut(obs$catch$year, c(1981, 1994, 2007, 2017),
                labels = c("1982-94", "1995-2007", "2008-17"))
  obs$catch$F_shape <- stats::relevel(factor(ifelse(
    obs$catch$age == 4, "age4", paste(period, obs$catch$age)
  )), ref = "age4")

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "off", mu_form = ~ factor(year) + F_shape, mean_ages = 4),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 1)
  )
}
