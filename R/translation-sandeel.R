# Sum catch numbers and integrated mortality hazards over both half-years.
# Use first-half weights and maturity for the January population.
.sandeel_annual_inputs <- function(inputs, ages) {
  x <- inputs[inputs$age %in% ages, ]
  annual_sum <- function(rows) {
    totals <- stats::aggregate(value ~ year + age, rows, sum)
    key <- function(z) paste(z$year, z$age)
    out <- rows[match(key(totals), key(rows)), ]
    out$value <- totals$value
    out$season <- "annual"
    out
  }
  catch <- annual_sum(x[x$type == "catch" & x$measure == "numbers_at_age", ])
  catch$transformation <- "Sum both half-year catches at each age and retain recorded zeros."
  m <- annual_sum(x[x$type == "M", ])
  m$basis <- "per_year"
  m$unit <- "per year"
  m$transformation <- "Sum both half-year natural mortality hazards at each age."
  biology <- x[x$type %in% c("weight", "maturity") & x$season == "1", ]
  biology$season <- "annual"
  rbind(catch, m, biology)
}

# ICES sandeel catches are reported in millions of fish and seasonal weights
# in grams. These annual weights (kg per fish) and totals (kg) are for reporting.
.sandeel_catch_reporting <- function(inputs, ages,
                                     zero_catch = c("error", "mean_weight", "check_landings")) {
  zero_catch <- match.arg(zero_catch)
  catch <- inputs[inputs$type == "catch" & inputs$measure == "numbers_at_age" & inputs$age %in% ages, ]
  cw <- inputs[inputs$type == "catch_weight" & inputs$age %in% ages, ]
  key <- function(x) paste(x$year, x$age, x$season)
  catch$weight <- cw$value[match(key(catch), key(cw))] / 1000
  catch$biomass_kg <- catch$value * 1e6 * catch$weight

  annual_catch <- stats::aggregate(value ~ year + age, catch, sum)
  mass <- stats::aggregate(biomass_kg ~ year + age, catch, sum)
  year_age <- function(x) paste(x$year, x$age)
  count <- annual_catch$value[match(year_age(mass), year_age(annual_catch))] * 1e6
  positive <- count > 0
  if (zero_catch == "error") {
    stopifnot(all(is.finite(mass$biomass_kg)), all(positive))
    weight <- mass$biomass_kg / count
  } else {
    # At zero catch, give the two equal-duration seasons equal weight.
    mean_weight <- stats::aggregate(weight ~ year + age, catch, mean)
    weight <- mean_weight$weight[match(year_age(mass), year_age(mean_weight))]
    weight[positive] <- mass$biomass_kg[positive] / count[positive]
    if (zero_catch == "mean_weight") {
      stopifnot(all(is.finite(weight)), all(weight > 0), all(mass$biomass_kg[!positive] == 0))
    }
  }

  totals <- stats::setNames(stats::aggregate(biomass_kg ~ year, mass, sum), c("year", "yield"))
  if (zero_catch == "check_landings") {
    # In Area 4, zero-coded age arrays can coincide with positive landings.
    landings <- inputs[inputs$type == "catch" & inputs$measure == "total_biomass", ]
    totals <- totals[totals$yield > 0 | landings$value[match(totals$year, landings$year)] == 0, ]
  }
  list(weights = data.frame(year = mass$year, age = mass$age, weight = weight), totals = totals)
}

# Compare annual integrated F and retain the native seasonal estimates in SAIO.
.sandeel_comparison <- function(source, spec, definitions, zero_catch = "error") {
  outputs <- source$outputs
  seasonal_f <- outputs$measure == "fishing_mortality_at_age" & outputs$season != "annual"
  list(
    catch_reporting = .sandeel_catch_reporting(source$inputs, spec$ages, zero_catch),
    comparison_outputs = outputs[!seasonal_f, ],
    comparison_aggregates = c("abundance", "biomass", "ssb"),
    comparison_definitions = definitions
  )
}

# Areas 1r and 2r share the same definitions and effort-based F model.
.sandeel_1r_2r_comparison <- function(source, spec) {
  comparison_definitions <- list(
    N = list(status = "approximate", definition = "January abundance at ages 1-4+.",
      reason = "An annual model approximates the two-season assessment; July age-0 states are omitted."),
    F = list(status = "approximate", definition = "Annual integrated F at ages 1-4+.",
      reason = "The annual F mean uses effort and source age/period groups, with independent residual states."),
    F_bar = list(status = "approximate", definition = "January-N-weighted annual F over ages 1-2.",
      reason = "Recalculated from official annual F and January N, rather than comparing native arithmetic Fbar."),
    M = list(status = "matched", definition = "Sum of the supplied integrated half-year M hazards at each age.",
      reason = "Fixed-M input consistency only; M is not estimated in either fit."),
    M_bar = list(status = "approximate", definition = "January-N-weighted fixed annual M over ages 1-4+.",
      reason = "Any difference comes from N weights, not M estimation. This is not evidence of estimated-M agreement."),
    recruitment = list(status = "approximate", definition = "January age-1 abundance in the same calendar year.",
      reason = "Official January N at age 1 replaces native July age-0 recruitment for this comparison; no cohort-year shift."),
    ssb = list(status = "approximate", definition = "January SSB over ages 1-4+ under shared first-half biology.",
      reason = "Same timing and biology, but annual rather than seasonal population dynamics and rounded source inputs."),
    abundance = list(status = "approximate", definition = "January total abundance over ages 1-4+.",
      reason = "The later July age-0 recruits are not added to January abundance."),
    biomass = list(status = "approximate", definition = "January biomass over ages 1-4+ under shared first-half weights.",
      reason = "Reported weights are rounded; source native aggregates are retained separately."))
  .sandeel_comparison(source, spec, comparison_definitions)
}
