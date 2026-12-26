# Northern Shelf haddock, ICES 2026. The final year has surveys only.
translate <- function(source) {
  years <- 1972:2026
  ages <- 0:8
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, assumptions = source$assumptions
  )

  # The SAM configuration assigns one observation SD per key, in age order.
  sd_key <- rbind(
    "Residual catch" = c(0, 1, 2, 2, 2, 2, 2, 2, 2),
    "delta-GAMNS-WCQ1" = c(NA, 3, 4, 4, 5, 5, 5, 6, 6),
    "delta-GAMNS-WCQ3+Q4" = c(7, 8, 9, 10, 10, 10, 11, 11, 11)
  )
  obs$catch$sd_key <- factor(sd_key["Residual catch", obs$catch$age + 1L])
  survey_row <- match(obs$index$survey, rownames(sd_key))
  obs$index$sd_key <- factor(sd_key[cbind(survey_row, obs$index$age + 1L)])
  power_key <- c(
    "delta-GAMNS-WCQ1.1" = "Q1 age 1",
    "delta-GAMNS-WCQ3+Q4.0" = "Q3+Q4 age 0",
    "delta-GAMNS-WCQ3+Q4.1" = "Q3+Q4 age 1"
  )
  obs$index$q_power_group <- unname(power_key[as.character(obs$index$q_key)])
  obs$pop_covariates$N_sd_key <- factor(ifelse(obs$pop_covariates$age == 8, "age8plus", "ages1to7"))

  # Supply catch weights separately. There is no catch in the 2026 fit year.
  catch_weights <- .translation_measure(source$inputs, "catch_weight", "weight_at_age")
  if (nrow(catch_weights) != (length(years) - 1L) * length(ages) ||
      any(catch_weights$unit != "kg") || anyDuplicated(catch_weights[c("year", "age")])) {
    cli::cli_abort("Expect one catch weight in kg per year and age for 1972-2025.")
  }
  obs$weight$type <- "stock"
  catch_weight_grid <- transform(obs$weight, type = "catch")
  catch_weight_grid$obs <- catch_weights$value[match(
    paste(pmin(catch_weight_grid$year, 2025L), catch_weight_grid$age),
    paste(catch_weights$year, catch_weights$age)
  )]
  obs$weight <- rbind(obs$weight, catch_weight_grid)

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "latent"),
    N_settings = list(process = "iid", init = "latent", sd_form = ~ 0 + N_sd_key),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 2:4),
    M_settings = list(process = "off", mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_key),
    index_settings = list(
      q_form = ~ 0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~ 0 + sd_key, sd_supplied = ~ relative_sd
    )
  )
}
