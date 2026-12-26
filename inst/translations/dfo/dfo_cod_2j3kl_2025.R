# Northern cod (2J3KL), DFO 2025. Reproduce the curated age-2+ comparison.
translate <- function(source, smith_sound = TRUE, juveniles = FALSE) {
  ## Observations ----
  if (!(isTRUE(smith_sound) || isFALSE(smith_sound)) ||
      !(isTRUE(juveniles) || isFALSE(juveniles))) {
    cli::cli_abort("Set {.arg smith_sound} and {.arg juveniles} to TRUE or FALSE.")
  }
  years <- 1968:2024
  ages <- if (juveniles) 0:14 else 2:14
  surveys <- c("DFO fall RV survey",
    if (smith_sound) "Smith Sound acoustic survey",
    if (juveniles) c("Fleming juvenile survey", "Newman Sound juvenile survey"))
  inputs <- source$inputs

  # Smith Sound counts outside ages 1-13 were all zero. These sample bins
  # have no estimable catchability and must not enter the biomass conversion.
  unused <- smith_sound & inputs$survey %in% "Smith Sound acoustic survey" &
    inputs$unit %in% "fish_sampled" &
    inputs$age %in% c(0, 14:16)
  if (!isTRUE(all(inputs$value[unused] == 0))) {
    cli::cli_abort("Review the Smith Sound counts at ages 0 and 14-16 before excluding them.")
  }
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, inputs[!unused, ],
    years = years, ages = ages, surveys = surveys,
    # Season midpoints for the optional juvenile surveys.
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
  juvenile <- grepl("juvenile", index$survey)
  q <- ifelse(index$age <= 5, paste("RV age", index$age), "RV age 6+")
  q[!rv] <- paste("Smith age", index$age[!rv])
  q[juvenile] <- paste("juvenile age", index$age[juvenile])
  index$q_key <- factor(q)
  index$sd_key <- factor(ifelse(juvenile, "juvenile", index$survey))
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
      sd_form = if (length(surveys) > 1L) ~ 0 + sd_key else ~ 1
    )
  )
}

comparison <- function(source, spec) {
  options <- attr(spec, "assessment_provenance")$recipe_options
  exclude_smith <- isFALSE(options$smith_sound)
  juveniles <- isTRUE(options$juveniles)
  settings <- list(comparison_scales = c(Z_bar = 1))

  if (exclude_smith || juveniles) {
    settings$background <- c(
      "### Sensitivity run", "",
      "This run changes the curated Northern cod model as follows.", "",
      if (exclude_smith) "- It excludes the Smith Sound acoustic index.",
      if (juveniles) paste(
        "- It extends the model to ages 0–14. The Fleming and Newman surveys share",
        "catchability by age. Survey times are approximate season midpoints",
        "(9.5/12 and 9/12). The model estimates fishing mortality at ages 0–1,",
        "where DFO fixes it at zero."
      ),
      ""
    )
  }
  settings
}
