# British Columbia Canary Rockfish, DFO 2022, Run 24.01.
translate <- function(source) {
  years <- 1977:2022
  source_ages <- 1:60 # Keep the original sampled ages and biology.
  ages <- 1:40        # Pool older fish into 40+ for the population dynamics.

  inputs <- source$inputs
  catch <- .canary_female_numbers(inputs, "catch")
  index <- .canary_female_numbers(inputs, "index")

  # Select official sex-specific stock weight and effective reproductive weight.
  weight <- inputs[
    inputs$type == "weight" &
      inputs$sex == "female" &
      !is.na(inputs$season) &
      inputs$season == "begin_year", , drop = FALSE
  ]
  maturity <- inputs[
    inputs$measure == "maturity_fecundity_at_age" &
      inputs$sex == "female", , drop = FALSE
  ]
  maturity$value <- maturity$value /
    weight$value[match(maturity$age, weight$age)]
  maturity$type <- "maturity"
  maturity$measure <- "maturity_at_age"
  maturity$basis <- maturity$unit <- "proportion"
  maturity$notes <- paste(
    "Effective female maturity from source reproductive weights divided by",
    "January population weight; retains the executable age-10 spawning cutoff.",
    "Female abundance is modeled directly; no additional 0.5 factor."
  )

  # Match the official aggregate index log SDs by survey and year.
  precision <- inputs[
    inputs$type == "index" &
      inputs$measure == "log_index_sd" &
      inputs$survey %in% unique(index$survey) &
      inputs$year %in% years, , drop = FALSE
  ]
  if (!nrow(precision)) {
    cli::cli_abort("Missing native index log SDs for the retained Canary surveys.")
  }

  translation_inputs <- rbind(catch, index, weight, maturity, precision)
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    translation_inputs,
    years = years,
    ages = source_ages,              # Retain full biology for shortened plus group.
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0
  obs$pop_covariates$M_prior_group <- factor("female_stock")

  obs$index$age_group <- cut_ages(obs$index$age,
    c(seq(min(obs$index$age), 30, by = 5), max(obs$index$age)))

  # The log SDs describe aggregate survey observations.
  if (!"relative_sd" %in% names(obs$index) ||
      any(!is.finite(obs$index$relative_sd) | obs$index$relative_sd <= 0)) {
    cli::cli_abort("Source index log SDs were not matched to all reconstructed age rows.")
  }

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.9),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age)),
    M_settings = list(
      process = "off",
      mu_form = ~ 0 + iid(M_prior_group, sd = 0.3),
      mu_supplied = ~ I(0.06)
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(age, by = survey),
      q_link = "log",
      sd_form = ~ 0 + survey
    ),
    proj_settings = list(n_proj = 1)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_outputs <- source$outputs[source$outputs$sex == "female", ]
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "January 1 female mature biomass, ages 1-40+ (biology retained through 60+)",
      reason = paste(
        "Age 0 is immature; the 40+ group retains older biology internally.",
        "Official annual SSB uses the public 500-draw subset; tinyAM is likelihood-based."
      )
    ),
    M = list(
      status = "matched",
      definition = "Female constant instantaneous M, repeated across model ages/years",
      reason = paste(
        "One estimated female M is compared with one official posterior median,",
        "not independent age-year estimates. The natural-normal prior and",
        "full posterior integration are approximated."
      )
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}

# Stock-specific conversion: retain the joint-sex denominator before selecting females.
.canary_female_numbers <- function(inputs, type) {
  stopifnot(type %in% c("catch", "index"))
  p <- inputs[inputs$type == type & inputs$measure == "proportion_at_age", ]
  totals <- inputs[inputs$type == type & inputs$measure == "total_biomass", ]
  w <- inputs[inputs$type == if (type == "catch") "catch_weight" else "weight", ]
  out <- lapply(split(p, p$observation_id), function(sample) {
    year <- unique(sample$year)
    stream <- unique(if (type == "catch") sample$fleet else sample$survey)
    if (length(year) != 1L || length(stream) != 1L ||
      !setequal(sample$sex, c("female", "male")) ||
      any(sample$basis != "proportion_numbers") || anyDuplicated(paste(sample$sex, sample$age)) ||
      any(!is.finite(sample$value) | sample$value < 0) ||
      abs(sum(sample$value) - 1) > 1e-5) {
      cli::cli_abort("Canary conversion needs one valid joint-sex composition per sample.")
    }
    weights <- if (type == "catch") w[!is.na(w$fleet) & w$fleet == stream, ] else
      w[!is.na(w$survey) & w$survey == stream, ]
    key <- function(x) paste(x$sex, x$age)
    if (anyDuplicated(key(weights))) cli::cli_abort("Canary source weights have duplicate sex-age cells.")
    weight <- weights$value[match(key(sample), key(weights))]
    if (any(!is.finite(weight) | weight <= 0)) {
      cli::cli_abort("Canary conversion needs positive weights for every sex-age cell.")
    }
    total <- totals[totals$year == year, ]
    if (type == "index") total <- total[total$survey == stream, ]
    expected <- if (type == "catch") 2L else 1L
    if (nrow(total) != expected || any(total$unit != "t") ||
      (type == "catch" && !setequal(total$fleet, c("TRAWL_FISHERY", "OTHER_FISHERY"))) ||
      any(!is.finite(total$value) | total$value < 0)) {
      cli::cli_abort("Canary conversion needs matching original catch or survey biomass totals.")
    }
    sample$value <- .translation_numbers_from_biomass(
      1000 * sum(total$value), sample$value, weight
    )
    female <- sample[sample$sex == "female", ]
    female$measure <- "numbers_at_age"
    female$basis <- "numbers"
    female$unit <- "fish"
    if (type == "catch") female$fleet <- "POOLED_CATCH"
    female$source_type <- "derived_tinyAM_observation"
    female$transformation <- paste(
      "Biomass(t)*1000*p(female,age)/sum_over_both_sexes_and_all_source_ages(p*weight_kg).",
      if (type == "catch") "Pooled trawl+other biomass uses the sampled trawl joint-sex profile as an explicit allocation approximation." else
        "Use the matching survey biomass, joint-sex composition and source fleet weights.")
    female$notes <- paste(female$notes, female$transformation,
      "Only sampled years are converted; no composition, sample size or population state is invented.")
    female
  })
  do.call(rbind, out)
}
