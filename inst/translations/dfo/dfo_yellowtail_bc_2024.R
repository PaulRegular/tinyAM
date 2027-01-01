# British Columbia Yellowtail Rockfish, DFO 2024.
translate <- function(source) {
  years <- 1979:2018
  ages <- 0:45
  fishery <- "TRAWL_FISHERY_BC"
  surveys <- c("NMFS_TRIENNIAL", "QCS_SYNOPTIC", "WCVI_SYNOPTIC")
  inputs <- source$inputs

  # The official model supplies fixed sex-specific weight schedules. Convert
  # biomass to numbers over the joint sample before summing the sexes by age.
  age_numbers <- function(composition, totals, weights, stream) {
    stream_year <- function(x) paste(x[[stream]], x$year)
    sex_age <- function(x) paste(x[[stream]], x$sex, x$age)
    total_key <- stream_year(totals)
    weight_key <- sex_age(weights)
    total_row <- match(stream_year(composition), total_key)
    w <- weights$value[match(sex_age(composition), weight_key)]
    stopifnot(nrow(composition) > 0L, !anyDuplicated(total_key), !anyDuplicated(weight_key),
      !anyDuplicated(paste(stream_year(composition), composition$sex, composition$age)),
      all(composition$basis == "proportion_numbers"), all(composition$unit == "proportion"),
      all(totals$unit == "t"), all(is.finite(totals$value) & totals$value > 0),
      all(grepl("^kg", weights$unit)), all(is.finite(w) & w > 0),
      all(is.finite(composition$value) & composition$value >= 0), !anyNA(total_row))
    groups <- split(seq_len(nrow(composition)), total_row)
    composition$numbers <- numeric(nrow(composition))
    for (i in groups) {
      stopifnot(
        length(i) == 2L * (length(ages) - 1L),
        setequal(composition$sex[i], c("female", "male")),
        setequal(composition$age[i], ages[-1L]),
        sum(composition$value[i] * w[i]) > 0
      )
      composition$numbers[i] <- .translation_numbers_from_biomass(
        totals$value[total_row[i[1L]]], composition$value[i], w[i]
      )
    }
    composition$tonnes <- composition$numbers * w
    composition$samp_time <- totals$sampling_time[total_row]
    composition
  }

  catch_total <- trawl_totals(inputs, years)
  catch_composition <- subset(inputs, type == "catch" & measure == "proportion_at_age" &
    fleet == fishery & year %in% years)
  trawl_weight <- subset(inputs, type == "catch_weight" & measure == "weight_at_age" &
    fleet == fishery & season == "mid_year")
  catch_numbers <- age_numbers(catch_composition, catch_total, trawl_weight, "fleet")
  catch_age <- stats::aggregate(cbind(numbers, tonnes) ~ year + age, catch_numbers, sum)
  catch <- expand.grid(year = years, age = ages, KEEP.OUT.ATTRS = FALSE)
  year_age <- function(x) paste(x$year, x$age)
  i <- match(year_age(catch), year_age(catch_age))
  catch$obs <- catch_age$numbers[i]
  catch$unit <- "thousand fish"

  index_total <- subset(inputs, type == "index" & measure == "total_biomass" &
    survey %in% surveys & year %in% years)
  index_composition <- subset(inputs, type == "index" & measure == "proportion_at_age" &
    survey %in% surveys & year %in% years)
  survey_weight <- subset(inputs, type == "weight" & measure == "weight_at_age" &
    survey %in% surveys & season == "mid_year")
  index_numbers <- age_numbers(index_composition, index_total, survey_weight, "survey")
  index <- stats::aggregate(numbers ~ year + age + survey + samp_time, index_numbers, sum)
  names(index)[names(index) == "numbers"] <- "obs"
  index$unit <- "thousand fish"
  index_sd <- subset(inputs, type == "index" & measure == "log_index_sd" &
    survey %in% surveys & year %in% years)
  survey_year <- function(x) paste(x$survey, x$year)
  stopifnot(!anyDuplicated(survey_year(index_sd)))
  # Preserve the native aggregate precision as metadata. The age-specific SDs
  # estimated below belong to the reconstructed indices.
  index$relative_sd <- index_sd$value[match(survey_year(index), survey_year(index_sd))]
  survey_time <- c(NMFS_TRIENNIAL = 0.5, QCS_SYNOPTIC = 0.5, WCVI_SYNOPTIC = 1 / 3)
  stopifnot(all(is.finite(index$relative_sd) & index$relative_sd > 0),
    all(abs(index$samp_time - survey_time[index$survey]) < 1e-12),
    all(abs(index_composition$sampling_time - survey_time[index_composition$survey]) < 1e-12))

  stock_weight <- subset(inputs, type == "weight" & measure == "weight_at_age" &
    season == "begin_year" & (is.na(survey) | !nzchar(survey)))
  female_reproductive_weight <- reproductive_weights(inputs)
  average_weight <- function(x) {
    stopifnot(nrow(x) == 2L * length(ages), !anyDuplicated(paste(x$age, x$sex)),
      setequal(x$age, ages), setequal(x$sex, c("female", "male")),
      all(grepl("^kg", x$unit)), all(is.finite(x$value) & x$value > 0))
    by_age <- tapply(x$value, x$age, mean)
    unname(by_age[as.character(catch$age)])
  }
  stock_kg <- average_weight(stock_weight)
  catch_kg <- average_weight(trawl_weight)
  positive <- which(is.finite(catch$obs) & catch$obs > 0)
  catch_kg[positive] <- catch_age$tonnes[i[positive]] / catch$obs[positive]
  stopifnot(nrow(female_reproductive_weight) == length(ages),
    setequal(female_reproductive_weight$age, ages),
    all(grepl("^kg", female_reproductive_weight$unit)))
  female_kg <- female_reproductive_weight$value[match(catch$age, female_reproductive_weight$age)]
  # Pooled abundance assumes half the fish at each age are female.
  obs <- as_tam_data(list(
    catch = catch,
    index = index,
    weight = rbind(
      transform(catch[c("year", "age")], obs = stock_kg, unit = "kg", type = "stock"),
      transform(catch[c("year", "age")], obs = catch_kg, unit = "kg", type = "catch")),
    maturity = transform(catch[c("year", "age")], obs = 0.5 * female_kg / stock_kg,
      spawn_time = 0),
    pop_covariates = transform(catch[c("year", "age")], M_prior_group = factor("stock"))
  ))

  # Match both moments of the natural-scale M prior on the log scale.
  M_log_sd <- sqrt(log1p((0.024 / 0.08)^2))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.9),
    F_settings = list(process = "off", mu_form = ~ logistic(age) + ar1(year), mean_ages = 9:20),
    M_settings = list(process = "off", mu_supplied = ~ I(0.08 / sqrt(1 + (0.024 / 0.08)^2)),
      mu_form = ~ 0 + iid(M_prior_group, sd = M_log_sd)),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + survey + logistic(age, by = survey),
      sd_form = ~ 0 + survey)
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  catch_total <- trawl_totals(source$inputs, years)
  weight <- subset(spec$data$weight, type == "catch")
  catch_reporting <- list(
    weights = data.frame(year = weight$year, age = weight$age, weight = weight$obs),
    totals = data.frame(year = catch_total$year, yield = 1000 * catch_total$value)
  )
  female_reproductive_weight <- reproductive_weights(source$inputs)
  source_history <- subset(source$outputs, year %in% years &
    measure %in% c("SSB", "numbers_at_age", "fishing_mortality_at_age", "natural_mortality_at_age"))
  # Use the source female numbers here so that the reference retains its native
  # sex ratio. Otherwise the reference builder applies the pooled fit's biology.
  source_ssb_at_age <- subset(source_history, measure == "numbers_at_age" & sex == "female")
  source_ssb_at_age$value <- source_ssb_at_age$value * female_reproductive_weight$value[
    match(source_ssb_at_age$age, female_reproductive_weight$age)]
  source_ssb_at_age$type <- "biomass"
  source_ssb_at_age$measure <- "mature_biomass_at_age"
  source_ssb_at_age$unit <- "t"
  source_ssb_at_age$source_type <- "derived_source_output"
  source_ssb_at_age$source_reference <- paste(source_ssb_at_age$source_reference,
    "and native effective reproductive weights at age")
  source_ssb_at_age$notes <- "Native January female numbers multiplied by native effective reproductive weight at age."
  native_ssb <- subset(source_history, measure == "SSB")
  ssb_sum <- tapply(source_ssb_at_age$value, source_ssb_at_age$year, sum)
  stopifnot(length(ssb_sum) == length(years), nrow(native_ssb) == length(years),
    all(abs(ssb_sum[as.character(native_ssb$year)] / native_ssb$value - 1) < 1e-5))
  comparison_outputs <- rbind(.pool_source_states(source_history, plus_age = max(spec$ages)),
    source_ssb_at_age)
  comparison_aggregates <- "abundance"
  comparison_definitions <- list(
    N = list(status = "approximate", reason = "Official N is summed over sexes."),
    F = list(status = "approximate", reason = "Official continuous F is weighted by numbers over sexes."),
    F_bar = list(status = "approximate", reason = "Both estimates average continuous F across ages 9–20, weighted by abundance."),
    ssb = list(status = "approximate", reason = paste(
      "Official January female SSB uses the native point fit.",
      "The tinyAM approximation assumes equal sex composition at each age."))
  )
  list(
    catch_reporting = catch_reporting,
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}

trawl_totals <- function(inputs, years) {
  subset(inputs, type == "catch" & measure == "total_biomass" &
    fleet == "TRAWL_FISHERY_BC" & year %in% years)
}

reproductive_weights <- function(inputs) {
  subset(inputs, type == "biology" & measure == "maturity_fecundity_at_age" &
    sex == "female" & season == "spawning")
}
