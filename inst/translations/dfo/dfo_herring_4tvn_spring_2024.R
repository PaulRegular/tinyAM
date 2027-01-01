# Southern Gulf of St. Lawrence spring-spawning herring, DFO 2024.
translate <- function(source) {
  years <- 1978:2023
  ages <- 2:11
  inputs <- source$inputs

  ## Pool fixed-gear and mobile-gear catches ----
  catch <- inputs[
    inputs$type == "catch" & inputs$measure == "numbers_at_age" &
      inputs$season == "spring", ,
    drop = FALSE
  ]
  gear_catch <- catch[c("year", "age", "fleet", "value")]
  catch <- stats::aggregate(value ~ year + age, catch, sum)
  catch_rows <- data.frame(
    assessment_id = source$assessment$assessment_id,
    type = "catch", measure = "numbers_at_age", basis = "numbers",
    fleet = "", survey = "", sex = "", region = "", season = "spring",
    year = catch$year, year_basis = "calendar_year", age = catch$age,
    value = catch$value, unit = "thousand fish", sampling_time = NA_real_,
    source_type = "translation_assumption",
    source_reference = "DFO Research Document 2024/058, Tables 4 and 8",
    transformation = "Summed fixed- and mobile-gear catch-at-age for each year and age.",
    notes = "Combined stream for tinyAM; the source assessment models its catch observations differently.",
    stringsAsFactors = FALSE
  )

  ## Combine weights within ages before interpolating gaps ----
  gear_weights <- inputs[
    inputs$type == "catch_weight" & inputs$measure == "weight_at_age" &
      inputs$season == "spring" & inputs$value > 0, ,
    drop = FALSE
  ]
  gear_weights <- merge(
    gear_weights[c("year", "age", "fleet", "value")], gear_catch,
    by = c("year", "age", "fleet"), suffixes = c("_weight", "_catch")
  )
  combined_weights <- do.call(rbind, lapply(
    split(gear_weights, interaction(gear_weights$year, gear_weights$age)),
    function(x) {
      if (!nrow(x)) {
        return(NULL)
      }
      value <- if (sum(x$value_catch) > 0) {
        stats::weighted.mean(x$value_weight, x$value_catch)
      } else {
        mean(x$value_weight)
      }
      data.frame(year = x$year[1], age = x$age[1], value = value)
    }
  ))

  weight_grid <- expand.grid(year = years, age = ages)
  weight_grid <- merge(
    weight_grid, combined_weights,
    by = c("year", "age"), all.x = TRUE, sort = FALSE
  )
  weight_grid <- weight_grid[order(weight_grid$year, weight_grid$age), ]

  for (age in ages) {
    rows <- weight_grid$age == age
    observed <- rows & is.finite(weight_grid$value)
    weight_grid$value[rows] <- stats::approx(
      weight_grid$year[observed], weight_grid$value[observed],
      xout = weight_grid$year[rows], rule = 2
    )$y
  }

  source_weight <- matrix(
    weight_grid$value,
    nrow = length(years), byrow = TRUE,
    dimnames = list(year = years, age = ages)
  )
  stock_weight <- source_weight

  # Beginning-year weight is the geometric mean of adjacent cohort cells.
  # For the first year and youngest age, use the observed same-year weight.
  stock_weight[-1, -1] <- sqrt(
    source_weight[-length(years), -length(ages)] * source_weight[-1, -1]
  )

  weight_rows <- expand.grid(year = years, age = ages)
  weight_rows <- data.frame(
    assessment_id = source$assessment$assessment_id,
    type = "weight", measure = "weight_at_age", basis = "kg_per_fish",
    fleet = "", survey = "", sex = "", region = "", season = "spring",
    year = weight_rows$year, year_basis = "calendar_year",
    age = weight_rows$age,
    value = as.vector(stock_weight), unit = "kg per fish",
    sampling_time = NA_real_, source_type = "translation_assumption",
    source_reference = "DFO Research Document 2024/058, Tables 5 and 9; DFO Research Document 2022/068, p. 6",
    transformation = paste(
      "Catch-number-weighted arithmetic mean of available fixed/mobile weights",
      "by year-age (unweighted mean if both catches are zero); missing",
      "values interpolated within age. Beginning-year age a uses the geometric",
      "mean of age a-1 in year t-1 and age a in year t; age 2 and 1978 use",
      "same-year weights because earlier ages/years are unavailable."
    ),
    notes = "Fit-only stock-weight approximation; the official fitted weight surface and gear-combination rule are not published.",
    stringsAsFactors = FALSE
  )

  match_input_columns <- function(x) {
    x$observation_id <- ""
    for (name in setdiff(names(inputs), names(x))) {
      x[[name]] <- inputs[[name]][rep(NA_integer_, nrow(x))]
    }
    x[names(inputs)]
  }

  catch_rows <- match_input_columns(catch_rows)
  weight_rows <- match_input_columns(weight_rows)

  fit_inputs <- inputs[
    !(inputs$type == "catch" & inputs$measure == "numbers_at_age") &
      !(inputs$type == "weight" & inputs$measure == "weight_at_age"), ,
    drop = FALSE
  ]
  fit_inputs <- rbind(fit_inputs, catch_rows, weight_rows)

  ## Prepare survey indices ----
  sampling_times <- c("Spring fixed-gear CPUE" = 0.25, "4Tmno acoustic survey" = 0.75)
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    fit_inputs,
    years = years,
    ages = ages,
    sampling_times = sampling_times,
    surveys = names(sampling_times),
    assumptions = source$assumptions
  )

  # The SCA fits a narrower age range than the published index tables (DFO 2022/068, p. 11).
  obs$index <- droplevels(subset(obs$index,
    (survey == "Spring fixed-gear CPUE" & age %in% 4:10) |
      (survey == "4Tmno acoustic survey" & age %in% 4:8)
  ))

  obs$pop_covariates$M_process_center <- 0.2
  obs$pop_covariates$M_group <- cut_ages(obs$pop_covariates$age, c(2, 7, 11))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.5),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 6:8),
    M_settings = list(
      # The formula supplies both log-M walks, anchored at the 1978 level.
      process = "off",
      mu_supplied = ~ M_process_center,
      mu_form = ~ 0 + rw(year, by = M_group, sd = 0.075)
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + survey +
        mono(age, by = survey) +
        for_survey("Spring fixed-gear CPUE", ~ 0 + rw(year)),
      q_link = "log",
      sd_form = ~ 0 + survey
    )
  )
}

comparison <- function(source, spec) {
  comparison_age_groups <- list(M = list(`2-6` = 2:6, `7-11+` = 7:11))

  comparison_outputs <- source$outputs[
    source$outputs$measure %in% c(
      "numbers_at_age", "fishing_mortality_at_age", "natural_mortality_at_age",
      "biomass_at_age", "recruitment", "Fbar",
      "total_numbers", "total_biomass", "SSB",
      "mature_biomass_at_age"
    ) &
      !source$outputs$season %in% "April 1" &
      !(source$outputs$measure %in% c("total_numbers", "total_biomass") &
          !is.na(source$outputs$age_group)), ,
    drop = FALSE
  ]

  # Request the additional age-specific SSB comparison in the shared fish/kg calculation.
  comparison_scales <- c(S = .001)

  comparison_definitions <- list(
    ssb = list(
      status = "matched",
      definition = "January 1 mature biomass at ages 4-11+, derived from reported biomass-at-age and maturity",
      reason = "This common-definition comparison is not the official assessment's April 1 SSB. Source uncertainty is unavailable."
    )
  )
  list(
    comparison_age_groups = comparison_age_groups,
    comparison_outputs = comparison_outputs,
    comparison_scales = comparison_scales,
    comparison_definitions = comparison_definitions
  )
}
