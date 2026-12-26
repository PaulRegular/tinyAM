# Northern cod (2J3KL), DFO 2025. Reproduce the curated age-2+ comparison.
translate <- function(source) {
  ## Observations ----
  years <- 1968:2024
  ages <- 2:14
  surveys <- c("DFO fall RV survey", "Smith Sound acoustic survey")
  inputs <- source$inputs

  # Smith Sound counts outside ages 1-13 were all zero. These sample bins
  # have no estimable catchability and must not enter the biomass conversion.
  unused <- inputs$survey %in% surveys[2] & inputs$unit %in% "fish_sampled" &
    inputs$age %in% c(0, 14:16)
  if (!isTRUE(all(inputs$value[unused] == 0))) {
    cli::cli_abort("Review the Smith Sound counts at ages 0 and 14-16 before excluding them.")
  }
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, inputs[!unused, ],
    years = years, ages = ages, surveys = surveys,
    # Retain the curated timing metadata. Neither juvenile index enters this fit.
    sampling_times = c("Fleming juvenile survey" = 9.5 / 12,
                       "Newman Sound juvenile survey" = 9 / 12),
    assumptions = source$assumptions
  )

  ## Natural mortality ----
  # The replication uses the median reported Mbar over the official series.
  # This calibration uses official outputs and is unsuitable for a hindcast
  # that withholds part of the same series.
  m <- source$outputs$value[source$outputs$measure %in% "Mbar"]
  baseline <- stats::median(m, na.rm = TRUE)
  if (!length(m) || !is.finite(baseline) || baseline <= 0) {
    cli::cli_abort("Northern cod requires a positive median Mbar in the SAIO outputs.")
  }
  obs$pop_covariates$M_assumption <- baseline

  ## Survey catchability ----
  # Share RV catchability from age 6. Estimate separate Smith Sound values
  # at each age. The availability adjustment applies only to the fall RV.
  index <- obs$index
  rv <- index$survey == surveys[1]
  index$q_key <- factor(ifelse(rv,
    ifelse(index$age <= 5, paste("RV age", index$age), "RV age 6+"),
    paste("Smith age", index$age)
  ))
  index$sd_key <- factor(index$survey)
  index$smith_sound_q_key <- cut_ages(pmax(index$age, 2), seq(2, 14, 2))
  levels(index$smith_sound_q_key) <- paste("age", levels(index$smith_sound_q_key))
  index$smith_sound_year <- as.integer(index$year %in% 1995:2007)
  obs$index <- index

  ## Arguments for fit_tam() ----
  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL, mean_ages = 5:14),
    M_settings = list(
      process = "cor_ar1", mu_form = NULL, mu_supplied = ~ M_assumption,
      first_dev_year = 1984, age_breaks = c(3, 5, 7, 9, 11, 14), mean_ages = 5:14
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ q_key + tinyAM::for_survey(
        "DFO fall RV survey", ~ 0 + smith_sound_year:smith_sound_q_key
      ),
      sd_form = ~ 0 + sd_key
    )
  )
}
