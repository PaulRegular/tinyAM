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
