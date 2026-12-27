# Each fit already reports its own population totals and weighted mean rates.
# Preserve those estimates and compare only like definitions.
.compare_fitted_estimates <- function(fit, reference) {
  a <- fit$dat
  b <- reference$dat
  years <- intersect(a$years[!a$is_proj], b$years[!b$is_proj])
  ages <- intersect(a$ages, b$ages)
  # A terminal age can include older fish even when its label is just a number.
  if (max(a$ages) != max(b$ages) || !setequal(a$plus_ages, b$plus_ages)) {
    ages <- setdiff(ages, c(max(a$ages), max(b$ages)))
  }
  same_ages <- setequal(ages, a$ages) && setequal(ages, b$ages)
  spawning <- function(dat) {
    time <- .ssb_timing_table(dat)
    time$spawn_time[time$year %in% years]
  }
  kinds <- c(ssb = "mass", recruitment = "numbers", N = "numbers", F = "rate",
    M = "rate", abundance = "numbers", biomass = "mass", B = "mass",
    F_bar = "rate", M_bar = "rate")
  units <- c(numbers = "thousand fish", mass = "tonnes", rate = "per year")

  rows <- lapply(names(kinds), function(metric) {
    kind <- kinds[[metric]]
    unit <- units[[kind]]
    by_age <- metric %in% c("N", "F", "M", "B")
    definition <- paste(metric, "at matching ages")
    omit <- function(reason, status = "non_equivalent") {
      data.frame(metric, year = NA_integer_, age = NA_integer_, source = NA_real_,
        tinyAM = NA_real_, unit, comparison_status = status, definition, reason,
        figure_derived = NA)
    }
    if (by_age) {
      if (!length(ages)) return(omit("The fits share no equivalent age groups."))
    } else if (metric == "recruitment") {
      if (min(a$ages) != min(b$ages) || !min(a$ages) %in% ages) {
        return(omit("Recruitment ages differ."))
      }
      definition <- paste("Recruitment at age", min(ages))
    } else if (metric %in% c("F_bar", "M_bar")) {
      rate <- substr(metric, 1, 1)
      setting <- paste0(rate, "_settings")
      mean_ages <- a[[setting]]$mean_ages
      if (!setequal(mean_ages, b[[setting]]$mean_ages) || !all(mean_ages %in% ages)) {
        return(omit("Mortality averaging ages or plus groups differ."))
      }
      definition <- paste("N-weighted", rate, "over ages", paste(mean_ages, collapse = ","))
    } else {
      if (!same_ages) return(omit("Modeled ages or plus groups differ."))
      if (metric == "ssb" && !identical(spawning(a), spawning(b))) {
        return(omit("Spawning times differ over the shared historical years."))
      }
      definition <- paste(metric, "over ages", paste(range(ages), collapse = "-"))
    }

    keys <- if (by_age) c("year", "age") else "year"
    series <- function(model) {
      x <- model$pop[[metric]]
      if (is.null(x) || is.null(x$unit)) return(NULL)
      keep <- x$year %in% years & !x$is_proj & is.finite(x$est)
      if (by_age) keep <- keep & x$age %in% ages
      x <- x[keep, c(keys, "est", "unit"), drop = FALSE]
      if (anyDuplicated(x[keys])) {
        cli::cli_abort("Check for duplicate historical estimates of {.val {metric}}.")
      }
      x <- .convert_report_units(x, unit, kind)
      if (!all(x$unit %in% unit)) return(NULL)
      x[c(keys, "est")]
    }
    source <- series(reference)
    tiny <- series(fit)
    if (is.null(source) || is.null(tiny)) {
      return(omit("Estimates or compatible units are unavailable.", "unavailable"))
    }
    pairs <- merge(source, tiny, by = keys)
    if (!nrow(pairs)) return(omit("No shared historical estimates.", "unavailable"))
    data.frame(metric, year = pairs$year, age = if (by_age) pairs$age else NA_integer_,
      source = pairs$est.x, tinyAM = pairs$est.y, unit, comparison_status = "matched",
      definition, reason = "", figure_derived = FALSE)
  })
  .bind_rows(rows)
}
