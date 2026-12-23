## Observations ----
assessment_id <- source$assessment$assessment_id[[1]]
years <- 2007:2025
ages <- 1:10
survey <- "NMFS bottom-trawl survey"

inputs <- source$inputs[source$inputs$assessment_id == assessment_id, , drop = FALSE]
outputs <- source$outputs[source$outputs$assessment_id == assessment_id, , drop = FALSE]
inputs$fleet[is.na(inputs$fleet)] <- ""
inputs$survey[is.na(inputs$survey)] <- ""

### Age-length keys

# Pool conditional age-at-length samples by source fleet/survey and length bin.
.goa_age_length_key <- function(inputs, years) {
  age <- inputs[
    inputs$type %in% c("catch", "index") &
      inputs$measure == "conditional_proportion_at_age" &
      inputs$year %in% years, , drop = FALSE
  ]
  if (!nrow(age) || anyNA(age$sample_size) || any(age$sample_size <= 0)) {
    stop("GOA age-at-length records need positive supplied sample sizes.", call. = FALSE)
  }
  if (any(abs(aggregate(value ~ observation_id, age, sum)$value - 1) > 0.001)) {
    stop("A GOA conditional age composition does not sum to one.", call. = FALSE)
  }

  dims <- c("type", "fleet", "survey", "length_bin_lower", "length_bin_upper")
  age$weighted <- age$value * age$sample_size
  key <- aggregate(
    weighted ~ type + fleet + survey + length_bin_lower + length_bin_upper + age,
    age, sum
  )
  totals <- aggregate(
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
    stop("GOA length and age compositions do not overlap for this stream.", call. = FALSE)
  }

  bins <- aggregate(value ~ year + length_bin, lengths, sum)
  p_key <- keys[c("length_bin_lower", "age", "age_given_length")]
  names(p_key)[names(p_key) == "length_bin_lower"] <- "length_bin"

  # Model 24.0 CompReport.sso places conditional label 64.5 at the
  # 64 cm population midpoint, but marginal bin 64.5 is centred at 67 cm.
  # Interpolate the pooled key once per stream, holding the endpoints.
  labels <- sort(unique(bins$length_bin))
  aligned <- vapply(ages, function(a) {
    z <- p_key[p_key$age == a, ]
    approx(floor(z$length_bin), z$age_given_length,
      xout = labels + 2.5, rule = 2)$y
  }, numeric(length(labels)))
  aligned <- matrix(aligned, nrow = length(labels))

  shares_by_year <- lapply(sort(unique(bins$year)), function(year) {
    p_length <- bins[bins$year == year, c("length_bin", "value"), drop = FALSE]
    p_length$value <- p_length$value / sum(p_length$value)
    coverage <- sum(p_length$value[p_length$length_bin %in% p_key$length_bin])
    if (!is.finite(coverage) || coverage < 0.95) {
      stop("Pooled GOA age-at-length data cover less than 95% of a length composition.", call. = FALSE)
    }
    probs <- aligned[match(p_length$length_bin, labels), , drop = FALSE]
    shares <- as.numeric(crossprod(p_length$value, probs))
    shares <- shares / sum(shares)
    if (any(!is.finite(shares))) {
      stop("GOA age-length-key reconstruction does not cover every model age.", call. = FALSE)
    }
    data.frame(year = year, fleet = fleet, survey = survey,
      age = ages, proportion = shares)
  })
  do.call(rbind, shares_by_year)
}

# Fleet-specific age shares; survey shares are derived separately.
age_key <- .goa_age_length_key(inputs, years)
fishery_fleets <- unique(inputs$fleet[
  inputs$type == "catch" & inputs$measure == "proportion_at_length"
])
catch_shares <- do.call(rbind, lapply(fishery_fleets, function(fleet) {
  .goa_age_shares(inputs, age_key, "catch", fleet, "", years, ages)
}))
index_shares <- .goa_age_shares(inputs, age_key, "index", "", survey, years, ages)

### Biological inputs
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

### Catch-at-age
catch_totals <- inputs[
  inputs$type == "catch" & inputs$measure == "total_biomass" &
    inputs$year %in% years, , drop = FALSE
]
if (anyDuplicated(paste(catch_totals$year, catch_totals$fleet))) {
  stop("GOA catch biomass has duplicate year-fleet totals.", call. = FALSE)
}

catch_rows <- do.call(rbind, lapply(seq_len(nrow(catch_totals)), function(i) {
  total <- catch_totals[i, , drop = FALSE]
  share <- catch_shares[
    catch_shares$year == total$year & catch_shares$fleet == total$fleet,
    , drop = FALSE
  ]
  if (!setequal(share$age, ages)) stop("GOA catch age shares are incomplete.", call. = FALSE)

  age_shares <- share$proportion[match(ages, share$age)]
  w <- catch_weight[catch_weight$year == total$year & catch_weight$fleet == total$fleet, ]
  weight <- w$value[match(ages, w$age)]
  if (any(!is.finite(weight))) {
    cli::cli_abort("Missing catch weights for {total$fleet} in {total$year}.")
  }
  mean_weight <- sum(age_shares * weight)
  if (!tolower(total$unit) %in% c("t", "kg")) {
    stop("Unsupported GOA catch biomass unit.", call. = FALSE)
  }
  biomass_kg <- .translation_biomass_to_kg(total$value, total$unit)
  numbers <- biomass_kg / mean_weight * age_shares
  data.frame(
    year = total$year, age = ages,
    numbers = numbers, kg = numbers * weight, fleet = total$fleet
  )
}))
catch_rows <- aggregate(cbind(numbers, kg) ~ year + age, catch_rows, sum)
catch_totals_by_year <- aggregate(numbers ~ year, catch_rows, sum)

### Bottom-trawl index-at-age
index_totals <- inputs[
  inputs$type == "index" & inputs$survey == survey &
    inputs$measure == "total_numbers" & inputs$year %in% years,
  , drop = FALSE
]
if (anyDuplicated(index_totals$year)) {
  stop("GOA bottom-trawl index has duplicate annual totals.", call. = FALSE)
}
index_multiplier <- ifelse(
  grepl("thousand", index_totals$unit, ignore.case = TRUE), 1000,
  ifelse(grepl("fish", index_totals$unit, ignore.case = TRUE), 1, NA_real_)
)
if (any(!is.finite(index_multiplier))) {
  stop("Unsupported GOA survey-index unit.", call. = FALSE)
}
index_rows <- do.call(rbind, lapply(seq_len(nrow(index_totals)), function(i) {
  total <- index_totals[i, , drop = FALSE]
  share <- index_shares[index_shares$year == total$year, , drop = FALSE]
  if (nrow(share) != length(ages) || !setequal(share$age, ages)) {
    stop("GOA bottom-trawl age shares do not match an index year.", call. = FALSE)
  }
  data.frame(
    year = total$year, age = ages,
    numbers = total$value * index_multiplier[[i]] *
      share$proportion[match(ages, share$age)]
  )
}))

### Natural mortality
m_outputs <- outputs[
  outputs$type == "mortality" & outputs$measure == "natural_mortality_at_age",
  , drop = FALSE
]
m_values <- m_outputs$value[match(
  paste(rep(years, each = length(ages)), rep(ages, times = length(years))),
  paste(m_outputs$year, m_outputs$age)
)]

### Reconstructed input rows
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

# These are translation-time reconstructions; no tinyAM-fitted quantities
# are used in constructing the observations.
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
    source_reference = references(outputs[
      outputs$type == "mortality" &
        outputs$measure == "natural_mortality_at_age", , drop = FALSE
    ]),
    transformation = "Official age-invariant M estimates expanded over age and year.",
    notes = "The source estimates M; this approximation fixes its published 2014-2016 block estimates."
  )
)
translation_inputs <- do.call(rbind, lapply(reconstructed, pad))
if (any(!is.finite(translation_inputs$value[translation_inputs$type == "M"]))) {
  stop("GOA official M does not cover the selected fit years and ages.", call. = FALSE)
}

### Assemble observations
obs <- database_to_tam_obs(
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

## Background and comparisons ----
# The blank fleet identifies the sum of the three fleets' annual F at each age.
# Keep age-0 recruitment and both published biomasses in the native reference.
comparison_outputs <- outputs[
  outputs$year %in% years & (is.na(outputs$fleet) | outputs$fleet == "") &
    outputs$measure %in% c("SSB", "total_biomass", "recruitment", "numbers_at_age",
                           "fishing_mortality_at_age", "natural_mortality_at_age"),
  , drop = FALSE
]
if (!any(comparison_outputs$measure == "SSB")) {
  stop("No GOA female SSB outputs are available for the selected comparison years.", call. = FALSE)
}
biomass_rows <- comparison_outputs$measure %in% c("SSB", "total_biomass")
if (any(tolower(trimws(comparison_outputs$unit[biomass_rows])) != "t") ||
  any(tolower(trimws(comparison_outputs$unit[
    comparison_outputs$measure == "recruitment"
  ])) != "billion fish")) {
  stop("GOA aggregate biomass and recruitment outputs have unexpected units.", call. = FALSE)
}

age_plus_group <- 10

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

background <- c(
  "### Gulf of Alaska Pacific cod: official 2026 update, Model 24.0", "", print_sources(source$assessment),
  "", "| Component | Official assessment | tinyAM representation | Reason for difference |", "|---|---|---|---|",
  "| Years | Model 24.0 covers 1977–2025. | Fit 2007–2025. | Fishery conditional age-at-length samples begin in 2007; the shorter window avoids extrapolating the reconstructed age–length relationship across earlier decades. |",
  "| Ages | Population ages 0–10+, with recruitment at age 0. | Ages 1–10+, with recruitment at age 1. | Compare January numbers at age 1 in the same year and sum ages 1–10+ for abundance. |",
  "| Recruitment | Beverton–Holt relationship with steepness fixed at 1 and annual recruitment deviations (source recruitment SD fixed at 0.44). | Default tinyAM log-recruitment random walk; first-year recruitment is a fixed anchor. | Recruitment enters at age 1 instead of age 0, and an RW is not the source's independent annual recruitment-deviation structure. |",
  "| N | Deterministic cohort survival given recruitment, F and M, with population initialization before the translated period. | Deterministic older-age survival (`process = 'off'`) and exponential initial abundance (`init = 'exp'`). | The shorter fit period and initialization cannot replicate SS3's history. Free initial states were less numerically reliable in earlier tests. |",
  "| F | Three fisheries have separate size-based selectivity and annual fishing mortality. | One fishery with correlated age-specific log-F random walks (`process = 'cor_rw'`). | Compare total F at each age across fisheries. Weight mean F by each model's January abundance at ages 1–10+. |",
  "| M | Age-constant M estimated in the source, with a higher block over 2014–2016. | Supply published M estimates as fixed values for each modeled year and age (`process = 'off'`). | tinyAM conditions on source estimates instead of estimating M or propagating its uncertainty. |",
  "| Catch | Three fishery biomass series, with length compositions and conditional age-at-length likelihoods. | Use fleet-specific weights and pooled age–length keys to reconstruct numbers at age. Combine the fisheries and fit catch at age with a common lognormal SD (`sd_form = ~1`). | Does not reproduce fleet-specific likelihoods, ageing error, length compositions or correlation; fitted catch-at-age is reconstructed rather than directly observed. |",
  "| Index | Bottom-trawl and longline survey indices with distinct catchability/selectivity and composition data. | Reconstruct bottom-trawl index-at-age from pooled age–length data. Estimate one trawl catchability and a logistic age curve across years (`~ logistic(age)`). | The longline survey is omitted because age composition is unavailable. The reconstructed index cannot reproduce the separate SS3 likelihoods for survey totals and compositions. |",
  "| Index error | The survey total and the compositions have separate observation errors. | Estimate a common multiplier on the supplied annual survey log SDs across ages and years. | The age rows share an estimated total, but tinyAM treats them as independent. |",
  "| Weights and maturity | Growth-based weight-at-length and length-logistic maturity; reported female SSB uses one-half of the native spawning output. | Use the model’s January weights and its maturity times fecundity divided by stock weight. Multiply by 0.5 for females. | These model estimates are held fixed. |",
  "| Biomass and SSB | Published biomass and female SSB include age 0. | Use ages 1–10+ for both models. | Both calculations use the same January weights. Age 0 contributes zero SSB. |",
  "", "The pooled age–length keys use samples from 2007 onward. Matching raw labels must cover at least 95% of each length composition. We interpolate age probabilities to the centres of the 5 cm marginal bins and use the nearest probabilities beyond the sampled range. The 2025 catch uses samples through 2024.",
  "", "SAIO recovered numbers and fishing mortality at age from the official Model 24.0 inputs and saved parameters. The age-specific estimates have no reported uncertainty. The published sum of apical F and the age-0 recruitment series are separate quantities."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ logistic(age),
      sd_form = ~ 0 + index_scale,
      sd_supplied = ~ relative_sd
    ),
    silent = silent
  )
}
