# Mid-Atlantic and New England scup, NEFSC 2015 (S60_BASE_18).
translate <- function(source) {
  ## Observations ----
  years <- 1984:2014
  ages <- 0:7
  surveys <- c("NEFSC fall trawl survey", "CTDEEP fall trawl survey")
  inputs <- source$inputs

  # The CTDEEP 10+ bin contributes to the 7+ index. Exclude the all-age total.
  ctdeep <- inputs$type %in% "index" & inputs$survey %in% surveys[2]
  ctdeep_plus <- ctdeep & inputs$measure %in% "index_by_age_group" & inputs$age %in% 10
  inputs$measure[ctdeep_plus] <- "numbers_at_age"
  inputs <- inputs[!(ctdeep & inputs$measure %in% "total_numbers"), ]

  is_catch <- inputs$type %in% "catch" & inputs$measure %in% "numbers_at_age"
  catch <- inputs[is_catch, ]
  fleets <- c("Commercial landings", "Commercial discards",
              "Recreational landings", "Recreational discards")
  if (!setequal(catch$fleet, fleets) || !all(catch$unit %in% "thousand fish")) {
    cli::cli_abort("Scup requires four catch series in thousand fish. Check the fleet names and units.")
  }
  catch$value <- as.numeric(catch$value)

  ## Weight at age 7+ ----
  # Use numbers caught by all fleets before adjusting for discard mortality.
  weights <- .translation_measure(inputs, "weight", "weight_at_age")
  plus <- catch[as.numeric(catch$age) >= max(ages), ]
  i <- match(paste(plus$year, plus$age), paste(weights$year, weights$age))
  if (anyNA(weights$value[i])) {
    cli::cli_abort("Check the source weights for scup ages 7 and older.")
  }
  weight <- mapply(.translation_weight_to_kg, as.numeric(weights$value[i]), weights$unit[i])
  plus$weighted <- plus$value * weight
  totals <- stats::aggregate(cbind(value, weighted) ~ year, plus, sum)
  mean_weight <- totals$weighted / totals$value

  # No fish aged 7 or older were caught in 1999. Interpolate between adjacent years.
  ok <- is.finite(mean_weight)
  if (!all(ok)) {
    mean_weight[!ok] <- stats::approx(totals$year[ok], mean_weight[ok],
      xout = totals$year[!ok])$y
  }
  if (!all(is.finite(mean_weight)) || !all(years %in% totals$year)) {
    cli::cli_abort("Could not reconstruct the full scup 7+ weight series.")
  }

  ## Mortality of discarded fish ----
  # Commercial discards are fully mortal. Only 15% of recreational discards die.
  discards <- catch$fleet == "Recreational discards"
  catch$value[discards] <- 0.15 * catch$value[discards]

  # The shared converter takes one catch series. Supply total dead removals
  # for that step and restore the four individual series before fitting.
  removals <- stats::aggregate(value ~ year + age, catch, sum)
  pooled <- catch[rep(1L, nrow(removals)), ]
  pooled[c("year", "age", "value")] <- removals
  pooled$fleet <- "Total dead removals"
  pooled$source_type <- "reconstructed_source_input"

  nonpositive <- inputs$type %in% "index" & inputs$measure %in% "numbers_at_age" &
    as.numeric(inputs$value) <= 0
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, rbind(inputs[!is_catch & !nonpositive, ], pooled),
    years = years, ages = ages, surveys = surveys,
    sampling_times = stats::setNames(c(0.8, 0.75), surveys),
    assumptions = source$assumptions
  )
  oldest <- obs$weight$age == max(ages)
  obs$weight$obs[oldest] <- mean_weight[match(obs$weight$year[oldest], totals$year)]
  obs$maturity$spawn_time <- 0.5

  ## Fleet-specific catch ----
  catch$age <- pmin(as.integer(catch$age), max(ages))
  by_fleet <- stats::aggregate(value ~ year + age + fleet, catch, sum)
  if (nrow(by_fleet) != length(years) * length(ages) * length(fleets) ||
      !all(by_fleet$year %in% years) || !all(by_fleet$age %in% ages)) {
    cli::cli_abort("Each scup fleet requires a catch value for each year and age.")
  }
  obs$catch <- data.frame(
    year = as.integer(by_fleet$year), age = as.integer(by_fleet$age),
    fleet = by_fleet$fleet, obs = by_fleet$value, unit = "thousand fish"
  )
  translation <- attr(obs, "translation")
  translation$catch_method <- paste(
    "Keep numbers-at-age separate by source fleet, sum ages 7\u201310+ into age 7+,",
    "and apply 15% mortality to recreational discards."
  )
  translation$source_provenance <- rbind(
    .translation_source_provenance(catch, "catch", translation$catch_method),
    translation$source_provenance[translation$source_provenance$component != "catch", ]
  )
  attr(obs, "translation") <- translation
  obs$catch$age_factor <- factor(obs$catch$age, levels = ages)

  ## Arguments for fit_tam() ----
  # The converter assigns a separate catchability key to each survey and age.
  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(process = "cor_ar1", mu_form = ~ 0 + fleet:age_factor, mean_ages = 3:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)
  )
}

# Use the same weight, maturity and spawning time for both sets of estimates.
comparison <- function(source, spec) {
  years <- spec$years
  ages <- spec$ages
  obs <- spec$data

  source_age_series <- function(measure, name) {
    x <- source$outputs[
      !is.na(source$outputs$measure) & source$outputs$measure == measure,
      c("year", "age", "age_group", "value"), drop = FALSE
    ]
    x$year <- as.integer(x$year)
    x$age <- suppressWarnings(as.integer(x$age))
    plus <- !is.na(x$age_group) & grepl("^[0-9]+\\+$", x$age_group)
    x$age[plus] <- as.integer(sub("\\+$", "", x$age_group[plus]))
    x$value <- as.numeric(x$value)
    names(x)[names(x) == "value"] <- name
    x[c("year", "age", name)]
  }

  source_n <- source_age_series("numbers_at_age", "N")
  source_f <- source_age_series("fishing_mortality_at_age", "F")
  source_m_values <- source$inputs[
    source$inputs$type == "M" & source$inputs$measure == "natural_mortality_at_age",
    , drop = FALSE
  ]
  source_m <- data.frame(
    year = rep(years, each = length(ages)),
    age = rep(ages, times = length(years)),
    M = rep(as.numeric(source_m_values$value[match(ages, as.integer(source_m_values$age))]),
      times = length(years))
  )
  source_w <- obs$weight[c("year", "age", "obs")]
  names(source_w)[3L] <- "weight"
  source_p <- obs$maturity[c("year", "age", "obs")]
  names(source_p)[3L] <- "maturity"
  source_p$spawn_time <- obs$maturity$spawn_time
  source_biology <- Reduce(function(x, y) merge(x, y, by = c("year", "age")),
    list(source_n, source_f, source_m, source_w, source_p)
  )
  source_biology$biomass <- source_biology$N * source_biology$weight
  source_biology$ssb <- source_biology$biomass * source_biology$maturity *
    exp(-(source_biology$F + source_biology$M) * source_biology$spawn_time)

  derived_comparison_rows <- function(measure, value, notes) {
    rows <- source$outputs[rep(NA_integer_, nrow(source_biology)), , drop = FALSE]
    rows$assessment_id <- source$assessment$assessment_id[[1L]]
    rows$type <- "biomass"
    rows$measure <- measure
    rows$year <- source_biology$year
    rows$age <- as.character(source_biology$age)
    rows$age_group <- ifelse(source_biology$age == max(ages), paste0(max(ages), "+"), "")
    rows$value <- value
    rows$se <- rows$lwr <- rows$upr <- NA_real_
    rows$unit <- "metric tons"
    rows$source_type <- "derived_source_output"
    rows$source_reference <- paste(
      "Derived from NEFSC Reference Document 15-08, Tables A24, A55-A57,",
      "MAT3, and fixed M assumption"
    )
    rows$notes <- notes
    rows
  }

  comparison_outputs <- rbind(
    source$outputs,
    derived_comparison_rows(
      "biomass_at_age", source_biology$biomass,
      "Common-definition total biomass by age: January 1 source N times translated annual weight; age 7 uses the translated 7+ weight."
    ),
    derived_comparison_rows(
      "mature_biomass_at_age", source_biology$ssb,
      "Common-definition SSB by age: source N, translated weight and maturity, with source F and M survival to the June spawning midpoint."
    )
  )

  comparison_definitions <- list(
    M = list(
      status = "matched",
      definition = "Fixed M = 0.20 per year, checked against the supplied assessment input",
      reason = "This is an input consistency check, not an estimated model comparison."
    ),
    ssb = list(
      status = "approximate",
      definition = "Common-definition SSB by age using source N and F/M with translated weight and maturity inputs",
      reason = "The translated 7+ weight and June spawning midpoint are approximations; the reported aggregate official SSB remains available as a native output."
    ),
    biomass = list(
      status = "approximate",
      definition = "Total biomass calculated from source N-at-age and translated weights",
      reason = "Age 7+ weight is reconstructed from the source ages 7-10 and fishery catch numbers."
    ),
    B = list(
      status = "approximate",
      definition = "Age-specific biomass calculated from source N-at-age and translated weights",
      reason = "Age 7+ weight is reconstructed from the source ages 7-10 and fishery catch numbers."
    )
  )

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
