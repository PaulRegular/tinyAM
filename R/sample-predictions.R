# Evaluate all predictions on one tape, preserving the retained iteration and chain.
.sample_reports <- function(fit, states) {
  dat <- fit$dat
  obj <- .conditional_objective(fit, report = TRUE)
  tape <- RTMB::GetTape(obj)
  index <- obj$env$ADreportIndex()
  annual <- index[names(.annual_reports)]
  expected <- length(dat$years) - (names(annual) %in% .production_reports)
  if (any(lengths(annual) != expected) ||
      length(index$pred) != nrow(dat$obs_map)) {
    cli::cli_abort("The model reports do not match the years and observations.")
  }
  pars <- matrix(states, ncol = length(obj$par))
  reports <- vapply(seq_len(nrow(pars)), function(i) tape(pars[i, ]),
    numeric(sum(lengths(index))))
  invalid <- !is.finite(reports)
  if (any(invalid)) {
    # Only the production rate can be missing when starting biomass is zero.
    rate <- index$production_rate
    start <- index$B_total[seq_along(rate)]
    invalid[rate, ] <- invalid[rate, ] & reports[start, ] != 0
    if (any(invalid)) cli::cli_abort("Non-finite predictions in the sampled states.")
  }

  # Each column is one complete state. Sum before converting to draw arrays.
  as_draws <- function(x, labels = list(row = NULL)) {
    dims <- dimnames(states)[1:2]
    if (is.null(dims)) dims <- list(NULL, NULL)
    array(t(x), c(dim(states)[1:2], nrow(x)), dimnames = c(dims, labels))
  }
  population <- lapply(annual, function(i) {
    as_draws(reports[i, , drop = FALSE], list(year = as.character(dat$years[seq_along(i)])))
  })
  names(population) <- unname(.annual_reports)

  map <- dat$obs_map
  metadata <- dat$obs[c("catch", "index")]
  fields <- intersect(c("family", "delta_type", "is_observed", "is_structural"), names(map))
  predictions <- list()
  for (name in names(metadata)) {
    rows <- map$type == name
    metadata[[name]][fields] <- map[rows, fields, drop = FALSE]
    predictions[[name]] <- as_draws(reports[index$pred[rows], , drop = FALSE])
  }
  mass <- .population_unit(dat, "total_yield_pred")
  metadata$total_yield_pred <- data.frame(year = dat$years, is_proj = dat$is_proj, unit = mass)
  predictions$total_yield_pred <- as_draws(reports[index$total_yield_pred, , drop = FALSE])
  if (dat$has_fleet) {
    keys <- expand.grid(year = dat$years, fleet = dat$fleets, KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE)
    keys$is_proj <- dat$is_proj
    keys$unit <- mass
    metadata$total_yield_pred_by_fleet <- keys
    predictions$total_yield_pred_by_fleet <- as_draws(reports[index$total_yield_pred_by_fleet, , drop = FALSE])
  }
  # Sparse surveys have their own sets of years and sampled ages.
  survey <- metadata$index
  if (nrow(survey)) {
    group <- interaction(survey$survey, survey$year, drop = TRUE)
    fields <- intersect(c("survey", "year", "is_proj", "unit"), names(survey))
    metadata$total_index_pred <- survey[!duplicated(group), fields, drop = FALSE]
    by_age <- reports[index$pred[map$type == "index"], , drop = FALSE]
    predictions$total_index_pred <- as_draws(rowsum(by_age, group, reorder = FALSE))
  }
  list(population = population, predictions = predictions, prediction_metadata = metadata)
}
