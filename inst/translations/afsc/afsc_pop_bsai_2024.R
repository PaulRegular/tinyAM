# Bering Sea and Aleutian Islands Pacific ocean perch, Model 24.
translate <- function(source) {
  years <- 1960:2024
  ages <- 3:40
  inputs <- source$inputs

  # Retain the active biomass indices and age compositions.
  inputs <- inputs[!inputs$measure %in% c("frequency_at_length", "maturity_sample_size",
                                        "mature_sample_count") &
                     !(inputs$type == "index" & inputs$measure == "total_numbers"), ]

  # Recover maturity from the reported logistic coefficients.
  beta <- source$outputs$value[match(c("mat_beta1", "mat_beta2"), source$outputs$measure)]
  mat <- source$inputs[source$inputs$type == "weight", ]
  mat$type <- "maturity"
  mat$measure <- "maturity_at_age"
  mat$basis <- mat$unit <- "proportion"
  mat$value <- stats::plogis(beta[1] + beta[2] * mat$age)
  mat$value[mat$age == 46] <- mean(c(utils::tail(mat$value, 1), stats::plogis(beta[1] + beta[2] * 100)))
  mat$notes <- "Translation: fixed plug-in maturity from official fitted coefficients; not a supplied input."
  inputs <- rbind(inputs, mat)

  cw <- inputs[inputs$type == "catch_weight", ]
  inputs <- rbind(inputs[inputs$type != "catch_weight", ],
                  .translation_repeat_biology(cw, years, NULL, "Catch weights"))
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, maturity_multiplier = 0.5,
    sampling_times = c(AI_survey = 0.5, EBS_survey = 0.5),
    assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0.25
  obs$pop_covariates$rec_era <- factor(ifelse(obs$pop_covariates$year < 1990,
                                            "before_1990", "from_1990"))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ rec_era),
    F_settings = list(process = "rw"),
    M_settings = list(process = "off", mu_form = ~ 1, mu_supplied = NULL),
    catch_settings = list(sd_form = ~ age + I(age^2)),
    index_settings = list(q_form = ~ 0 + survey + logistic(age, by = survey),
                          sd_form = ~ 0 + survey)
  )
}
