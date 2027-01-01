# Gulf of Alaska Pacific cod, AFSC 2026, Model 24.0.
translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 2007:2025
  ages <- 1:10
  survey <- "NMFS bottom-trawl survey"

  inputs <- source$inputs
  outputs <- source$outputs
  inputs$fleet[is.na(inputs$fleet)] <- ""
  inputs$survey[is.na(inputs$survey)] <- ""

  ## Fleet-specific age shares
  age_key <- .goa_age_length_key(inputs, years)
  fishery_fleets <- unique(inputs$fleet[
    inputs$type == "catch" & inputs$measure == "proportion_at_length"
  ])
  catch_shares <- do.call(rbind, lapply(fishery_fleets, function(fleet) {
    .goa_age_shares(inputs, age_key, "catch", fleet, "", years, ages)
  }))
  index_shares <- .goa_age_shares(inputs, age_key, "index", "", survey, years, ages)

  ## Biological inputs
  # SS3 integrates maturity and weight over length. Recover the fraction of
  # stock weight that contributes to spawning before applying the female fraction.
  biology <- outputs[outputs$type == "biology" & outputs$year %in% years &
    outputs$age %in% ages, ]
  stock_weight <- biology[biology$measure == "weight_at_age", ]
  spawn_weight <- biology[biology$measure == "maturity_fecundity_at_age", ]
  catch_weight <- biology[biology$measure == "catch_weight_at_age", ]
  key <- function(x) paste(x$year, x$age)
  if (!nrow(stock_weight) || !nrow(spawn_weight) || !nrow(catch_weight)) {
    cli::cli_abort("Select a SAIO release containing the Model 24.0 weights for Gulf of Alaska Pacific cod.")
  }
  stopifnot(
    all(c(stock_weight$unit, spawn_weight$unit, catch_weight$unit) == "kg per fish"),
    !anyDuplicated(key(stock_weight)), !anyDuplicated(key(spawn_weight)),
    !anyDuplicated(paste(key(catch_weight), catch_weight$fleet)),
    all(stock_weight$value > 0), all(catch_weight$value > 0)
  )
  maturity <- spawn_weight$value[match(key(stock_weight), key(spawn_weight))] / stock_weight$value
  stopifnot(all(is.finite(maturity) & maturity >= 0 & maturity <= 1))

  ## Catch-at-age
  catch_totals <- inputs[
    inputs$type == "catch" & inputs$measure == "total_biomass" &
      inputs$year %in% years, , drop = FALSE
  ]
  if (anyDuplicated(paste(catch_totals$year, catch_totals$fleet))) {
    cli::cli_abort("GOA catch biomass has duplicate year-fleet totals.")
  }

  catch_rows <- do.call(rbind, lapply(seq_len(nrow(catch_totals)), function(i) {
    total <- catch_totals[i, , drop = FALSE]
    share <- catch_shares[
      catch_shares$year == total$year & catch_shares$fleet == total$fleet,
      , drop = FALSE
    ]
    if (!setequal(share$age, ages)) cli::cli_abort("GOA catch age shares are incomplete.")

    age_shares <- share$proportion[match(ages, share$age)]
    w <- catch_weight[catch_weight$year == total$year & catch_weight$fleet == total$fleet, ]
    weight <- w$value[match(ages, w$age)]
    if (any(!is.finite(weight))) {
      cli::cli_abort("Missing catch weights for {total$fleet} in {total$year}.")
    }
    mean_weight <- sum(age_shares * weight)
    if (!tolower(total$unit) %in% c("t", "kg")) {
      cli::cli_abort("Unsupported GOA catch biomass unit.")
    }
    biomass_kg <- .translation_biomass_to_kg(total$value, total$unit)
    numbers <- biomass_kg / mean_weight * age_shares
    data.frame(
      year = total$year, age = ages,
      numbers = numbers, kg = numbers * weight, fleet = total$fleet
    )
  }))
  catch_rows <- stats::aggregate(cbind(numbers, kg) ~ year + age, catch_rows, sum)
  catch_totals_by_year <- stats::aggregate(numbers ~ year, catch_rows, sum)

  ## Bottom-trawl index-at-age
  index_totals <- inputs[
    inputs$type == "index" & inputs$survey == survey &
      inputs$measure == "total_numbers" & inputs$year %in% years,
    , drop = FALSE
  ]
  if (anyDuplicated(index_totals$year)) {
    cli::cli_abort("GOA bottom-trawl index has duplicate annual totals.")
  }
  index_multiplier <- ifelse(
    grepl("thousand", index_totals$unit, ignore.case = TRUE), 1000,
    ifelse(grepl("fish", index_totals$unit, ignore.case = TRUE), 1, NA_real_)
  )
  if (any(!is.finite(index_multiplier))) {
    cli::cli_abort("Unsupported GOA survey-index unit.")
  }
  index_rows <- do.call(rbind, lapply(seq_len(nrow(index_totals)), function(i) {
    total <- index_totals[i, , drop = FALSE]
    share <- index_shares[index_shares$year == total$year, , drop = FALSE]
    if (nrow(share) != length(ages) || !setequal(share$age, ages)) {
      cli::cli_abort("GOA bottom-trawl age shares do not match an index year.")
    }
    data.frame(
      year = total$year, age = ages,
      numbers = total$value * index_multiplier[[i]] *
        share$proportion[match(ages, share$age)]
    )
  }))

  ## Natural mortality
  m_outputs <- outputs[
    outputs$type == "mortality" & outputs$measure == "natural_mortality_at_age",
    , drop = FALSE
  ]
  m_values <- m_outputs$value[match(
    paste(rep(years, each = length(ages)), rep(ages, times = length(years))),
    paste(m_outputs$year, m_outputs$age)
  )]

  ## Reconstructed input rows
  row <- function(type, measure, basis = "", fleet = "", survey = "",
                  year = NA_real_, age = NA_real_, value, unit,
                  sampling_time = NA_real_, source_reference, transformation, notes) {
    data.frame(
      assessment_id = assessment_id, type = type, measure = measure,
      basis = basis, fleet = fleet, survey = survey, sex = "", region = "",
      season = "", year = year,
      year_basis = ifelse(is.na(year), "", "calendar_year"),
      age = age, value = value, unit = unit, sampling_time = sampling_time,
      source_type = if (type %in% c("weight", "maturity", "M")) "derived_source_output" else "reconstructed_source_input",
      source_reference = source_reference,
      transformation = transformation, notes = notes, stringsAsFactors = FALSE
    )
  }
  pad <- function(rows) {
    out <- inputs[rep(NA_integer_, nrow(rows)), , drop = FALSE]
    rownames(out) <- NULL
    for (name in names(rows)) out[[name]] <- rows[[name]]
    out
  }
  references <- function(rows) paste(unique(rows$source_reference), collapse = "; ")

  catch_source <- inputs[
    inputs$type == "catch" & inputs$measure %in% c(
      "total_biomass", "proportion_at_length", "conditional_proportion_at_age"
    ), , drop = FALSE
  ]
  index_source <- inputs[
    inputs$type == "index" & inputs$survey == survey &
      inputs$measure %in% c(
        "total_numbers", "log_index_sd", "proportion_at_length",
        "conditional_proportion_at_age"
      ), , drop = FALSE
  ]
  catch_reference <- paste(references(catch_source), references(catch_weight))

  # Reconstruct input observations before fitting.
  reconstructed <- list(
    row(
      "catch", "total_numbers", year = catch_totals_by_year$year,
      age = NA_real_, value = catch_totals_by_year$numbers, unit = "fish",
      source_reference = catch_reference,
      transformation = "Biomass converted to fish using reconstructed age proportions and fleet-specific SS3 weights at age.",
      notes = paste(
        "Fleet catches are aggregated after applying fleet-specific pooled age-length keys;",
        "2025 uses the key pooled from observed ages 2007-2024."
      )
    ),
    row(
      "catch", "proportion_at_age", basis = "proportion_numbers",
      year = catch_rows$year, age = catch_rows$age,
      value = catch_rows$numbers / catch_totals_by_year$numbers[
        match(catch_rows$year, catch_totals_by_year$year)
      ],
      unit = "proportion", source_reference = catch_reference,
      transformation = paste(
        "P(length) multiplied by sample-size-weighted P(age|length),",
        "then normalized by year and fleet before fleet aggregation."
      ),
      notes = "Interpolate the pooled key at the centres of the marginal length bins. Original catch and composition rows remain unchanged."
    ),
    row(
      "index", "total_numbers", survey = survey, year = index_totals$year,
      age = NA_real_, value = index_totals$value, unit = index_totals$unit,
      sampling_time = index_totals$sampling_time,
      source_reference = references(index_source),
      transformation = "Native aggregate index retained before age allocation.",
      notes = "Only the age-sampled NMFS bottom-trawl survey is translated."
    ),
    row(
      "index", "proportion_at_age", basis = "proportion_numbers", survey = survey,
      year = index_rows$year, age = index_rows$age,
      value = index_rows$numbers / (
        index_totals$value[match(index_rows$year, index_totals$year)] *
          index_multiplier[match(index_rows$year, index_totals$year)]
      ),
      unit = "proportion", sampling_time = 0.5,
      source_reference = references(index_source),
      transformation = paste(
        "P(length) multiplied by the sample-size-weighted pooled",
        "P(age|length) interpolated at the marginal length-bin centres and normalized."
      ),
      notes = "Original SS3 composition likelihoods, ageing-error likelihood and covariance are not reproduced."
    ),
    row(
      "index", "log_index_sd", survey = survey,
      year = index_source$year[index_source$measure == "log_index_sd"],
      value = index_source$value[index_source$measure == "log_index_sd"],
      unit = "log scale", source_reference = references(index_source),
      transformation = "Native log-scale index SD retained for every age allocated from the aggregate survey index.",
      notes = "The same aggregate-index SD is applied to each reconstructed age row."
    ),
    row(
      "weight", "weight_at_age", basis = "kg_per_fish",
      year = stock_weight$year, age = stock_weight$age, value = stock_weight$value,
      unit = "kg per fish", source_reference = references(stock_weight),
      transformation = "Use SS3 January stock weights directly.",
      notes = "Combined sexes, with age 10 as the plus group."
    ),
    row(
      "maturity", "maturity_at_age", basis = "proportion",
      year = stock_weight$year, age = stock_weight$age, value = maturity,
      unit = "proportion mature", source_reference = paste(references(spawn_weight), references(stock_weight)),
      transformation = "Divide SS3 maturity times fecundity by January stock weight.",
      notes = "Weight-based maturity. The female SSB convention applies a 0.5 multiplier."
    ),
    row(
      "M", "natural_mortality_at_age", basis = "per_year",
      year = rep(years, each = length(ages)),
      age = rep(ages, times = length(years)),
      value = as.numeric(m_values), unit = "per year",
      source_reference = references(m_outputs),
      transformation = "Official age-invariant M estimates expanded over age and year.",
      notes = "The source estimates M; this approximation fixes its published 2014-2016 block estimates."
    )
  )
  translation_inputs <- do.call(rbind, lapply(reconstructed, pad))
  if (any(!is.finite(translation_inputs$value[translation_inputs$type == "M"]))) {
    cli::cli_abort("GOA official M does not cover the selected fit years and ages.")
  }

  ## Assemble observations
  obs <- .database_to_tam_obs(
    assessment_id, translation_inputs, years = years, ages = ages,
    weight_survey = "", index_weight_source = "stock",
    sampling_times = c("NMFS bottom-trawl survey" = 0.5),
    surveys = survey, maturity_multiplier = 0.5,
    assumptions = source$assumptions
  )

  # Weight each age by the reconstructed numbers caught in each fleet.
  obs$weight$type <- "stock"
  catch_grid <- transform(obs$weight, type = "catch")
  catch_grid$obs <- (catch_rows$kg / catch_rows$numbers)[match(key(catch_grid), key(catch_rows))]
  stopifnot(all(is.finite(catch_grid$obs) & catch_grid$obs > 0))
  obs$weight <- rbind(obs$weight, catch_grid)
  # Preserve the fitted common multiplier on the supplied annual survey SDs.
  obs$index$index_scale <- 1

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "rw", init = "free"),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ logistic(age),
      sd_form = ~ 0 + index_scale,
      sd_supplied = ~ relative_sd
    )
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  outputs <- source$outputs
  # The blank fleet identifies the sum of the three fleets' annual F at each age.
  # Keep age-0 recruitment and both published biomasses in the native reference.
  comparison_outputs <- outputs[
    outputs$year %in% years & (is.na(outputs$fleet) | outputs$fleet == "") &
      outputs$measure %in% c("SSB", "total_biomass", "recruitment", "numbers_at_age",
                             "fishing_mortality_at_age", "natural_mortality_at_age"),
    , drop = FALSE
  ]
  if (!any(comparison_outputs$measure == "SSB")) {
    cli::cli_abort("No GOA female SSB outputs are available for the selected comparison years.")
  }
  biomass_rows <- comparison_outputs$measure %in% c("SSB", "total_biomass")
  if (any(tolower(trimws(comparison_outputs$unit[biomass_rows])) != "t") ||
    any(tolower(trimws(comparison_outputs$unit[
      comparison_outputs$measure == "recruitment"
    ])) != "billion fish")) {
    cli::cli_abort("GOA aggregate biomass and recruitment outputs have unexpected units.")
  }

  comparison_definitions <- list(
    recruitment = list(
      status = "matched", definition = "Beginning-of-year numbers at age 1 in the same calendar year",
      reason = "The published recruitment series starts at age 0."
    ),
    abundance = list(
      status = "matched", definition = "Beginning-of-year abundance summed over ages 1–10+"
    ),
    F_bar = list(
      status = "matched", definition = "Abundance-weighted mean F across ages 1–10+",
      reason = "Each model supplies its own abundance weights. The official series uses total F at age across the three fisheries."
    ),
    ssb = list(
      status = "matched", definition = "January female SSB at ages 1–10+ with Model 24.0 spawning weights",
      reason = "Age 0 contributes zero spawning weight. The female fraction is 0.5."
    ),
    biomass = list(
      status = "matched", definition = "January biomass at ages 1–10+ with Model 24.0 stock weights",
      reason = "Both calculations omit age 0. The published aggregate retains age 0."
    )
  )

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}

# Pool conditional age-at-length samples by source fleet/survey and length bin.
.goa_age_length_key <- function(inputs, years) {
  age <- inputs[
    inputs$type %in% c("catch", "index") &
      inputs$measure == "conditional_proportion_at_age" &
      inputs$year %in% years, , drop = FALSE
  ]
  if (!nrow(age) || anyNA(age$sample_size) || any(age$sample_size <= 0)) {
    cli::cli_abort("GOA age-at-length records need positive supplied sample sizes.")
  }
  if (any(abs(stats::aggregate(value ~ observation_id, age, sum)$value - 1) > 0.001)) {
    cli::cli_abort("A GOA conditional age composition does not sum to one.")
  }

  dims <- c("type", "fleet", "survey", "length_bin_lower", "length_bin_upper")
  age$weighted <- age$value * age$sample_size
  key <- stats::aggregate(
    weighted ~ type + fleet + survey + length_bin_lower + length_bin_upper + age,
    age, sum
  )
  totals <- stats::aggregate(
    weighted ~ type + fleet + survey + length_bin_lower + length_bin_upper,
    key, sum
  )
  join_key <- function(x) do.call(paste, c(x[dims], sep = "\034"))
  key$age_given_length <- key$weighted /
    totals$weighted[match(join_key(key), join_key(totals))]
  key
}

# Combine each annual length composition with its fleet-specific pooled key.
.goa_age_shares <- function(inputs, key, type, fleet, survey, years, ages) {
  lengths <- inputs[
    inputs$type == type & inputs$measure == "proportion_at_length" &
      inputs$fleet == fleet & inputs$survey == survey & inputs$year %in% years,
    , drop = FALSE
  ]
  keys <- key[key$type == type & key$fleet == fleet & key$survey == survey, , drop = FALSE]
  if (!nrow(lengths) || !nrow(keys)) {
    cli::cli_abort("GOA length and age compositions do not overlap for this stream.")
  }

  bins <- stats::aggregate(value ~ year + length_bin, lengths, sum)
  p_key <- keys[c("length_bin_lower", "age", "age_given_length")]
  names(p_key)[names(p_key) == "length_bin_lower"] <- "length_bin"

  # Model 24.0 CompReport.sso places conditional label 64.5 at the
  # 64 cm population midpoint, but marginal bin 64.5 is centred at 67 cm.
  # Interpolate the pooled key once per stream, holding the endpoints.
  labels <- sort(unique(bins$length_bin))
  aligned <- vapply(ages, function(a) {
    z <- p_key[p_key$age == a, ]
    stats::approx(floor(z$length_bin), z$age_given_length,
      xout = labels + 2.5, rule = 2)$y
  }, numeric(length(labels)))
  aligned <- matrix(aligned, nrow = length(labels))

  shares_by_year <- lapply(sort(unique(bins$year)), function(year) {
    p_length <- bins[bins$year == year, c("length_bin", "value"), drop = FALSE]
    p_length$value <- p_length$value / sum(p_length$value)
    coverage <- sum(p_length$value[p_length$length_bin %in% p_key$length_bin])
    if (!is.finite(coverage) || coverage < 0.95) {
      cli::cli_abort("Pooled GOA age-at-length data cover less than 95% of a length composition.")
    }
    probs <- aligned[match(p_length$length_bin, labels), , drop = FALSE]
    shares <- as.numeric(crossprod(p_length$value, probs))
    shares <- shares / sum(shares)
    if (any(!is.finite(shares))) {
      cli::cli_abort("GOA age-length-key reconstruction does not cover every model age.")
    }
    data.frame(year = year, fleet = fleet, survey = survey,
      age = ages, proportion = shares)
  })
  do.call(rbind, shares_by_year)
}
