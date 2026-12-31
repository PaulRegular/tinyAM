# Natural-scale measurements are prepared once per series and year. Both
# likelihood and simulation use the process scale, including in missing years.
.covariate_process <- function(par, dat, simulate = FALSE) {
  "[<-" <- RTMB::ADoverload("[<-")
  combine <- RTMB::ADoverload("c")
  specs <- dat$covariates
  years <- dat$years
  states <- innovations <- matrix(NA_real_, length(years), length(specs),
    dimnames = list(year = years, covariate = names(specs)))
  process_nll <- observation_nll <- 0
  parameters <- list()
  for (j in seq_along(specs)) {
    spec <- specs[[j]]
    sd <- if (is.null(spec[["sd"]])) exp(par[[spec$sd_par]]) else spec[["sd"]]
    phi <- 0
    if (spec$process == "ar1") {
      phi <- if (is.null(spec[["phi"]])) tanh(par[[spec$phi_par]]) else spec[["phi"]]
    }
    rw <- spec$process == "rw"
    x <- par[[spec$state_par]]
    if (rw) {
      x <- combine(par[[spec$mean_par]], x)
      rows <- seq_along(years)[-1L]
      if (simulate) x[rows] <- x[1L] + cumsum(stats::rnorm(length(rows), 0, sd))
      deviations <- .covariate_deviations(x, sd)
    } else {
      mu <- if (is.null(spec[["mean"]])) par[[spec$mean_par]] else spec[["mean"]]
      # With phi = tanh(theta), the stationary SD is sd * cosh(theta).
      # This stays finite when floating-point tanh has rounded to one.
      first_sd <- if (spec$process == "ar1" && is.null(spec[["phi"]])) {
        theta <- par[[spec$phi_par]]
        sd * exp(RTMB::logspace_add(theta, -theta) - log(2))
      } else sd / sqrt((1 - phi) * (1 + phi))
      rows <- seq_along(years)[-1L]
      if (simulate) {
        x[1L] <- stats::rnorm(1L, mu, first_sd)
        for (t in rows) x[t] <- stats::rnorm(1L, mu + phi * (x[t - 1L] - mu), sd)
      }
      deviations <- .covariate_deviations(x, sd, mu, phi, first_sd)
    }
    innovations[deviations$rows, j] <- deviations$value / deviations$sd
    process_nll <- process_nll - sum(RTMB::dnorm(deviations$value, 0, deviations$sd, log = TRUE))
    states[, j] <- x
    measured <- which(is.finite(spec$y))
    observation_nll <- observation_nll -
      sum(RTMB::dnorm(spec$y[measured], x[measured], spec$se[measured], log = TRUE))
    if (simulate) {
      draw <- par[[spec$state_par]]
      draw[] <- if (rw) x[-1L] else x
      parameters[[spec$state_par]] <- draw
    }
  }
  list(state = states, innovation = innovations, process_nll = process_nll,
    observation_nll = observation_nll, parameters = parameters)
}

.draw_covariate_observations <- function(state, dat) {
  out <- state
  out[] <- NA_real_
  for (j in seq_along(dat$covariates)) {
    spec <- dat$covariates[[j]]
    measured <- which(is.finite(spec$y))
    y <- stats::rnorm(length(measured), state[measured, j], spec$se[measured])
    out[measured, j] <- if (spec$process_scale == "log") exp(y) else y
  }
  out
}

# Only the power response can separate log(C / B) into two additive effects.
.covariate_predictor <- function(component, par, dat, state, size) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- numeric(size)
  for (term in dat$covariate_terms[[component]]) {
    if (term$kind %in% .density_quantities || identical(term$response, "saturating")) next
    spec <- dat$covariates[[term$name]]
    rows <- term$rows
    x <- state[term$year, term$name]
    if (term$kind == "value" && spec$process_scale == "log") x <- exp(x)
    out[rows] <- out[rows] + par$beta_cov[term$coef] * x
  }
  out
}

.mortality_density_terms <- function(dat) {
  Filter(function(term) term$kind %in% c(.density_quantities, "ratio"), dat$covariate_terms$M)
}

.survey_density_terms <- function(dat) {
  Filter(function(term) term$kind %in% .density_quantities, dat$covariate_terms$q)
}

.survey_density_rows <- function(dat) {
  rows <- rep(FALSE, nrow(dat$obs$index))
  for (term in .survey_density_terms(dat)) rows[term$rows] <- TRUE
  rows
}

# Group by January stock quantity so each total is computed once per year.
# Power terms can share a slope, but each saturating term has its own scale.
.mortality_density_responses <- function(par, dat) {
  responses <- list()
  for (term in .mortality_density_terms(dat)) {
    kind <- if (term$kind == "ratio") "B_total" else term$kind
    spec <- responses[[kind]]
    if (is.null(spec)) spec <- list(power = 0, saturating = list())
    b <- par$beta_cov[term$coef]
    if (identical(term$response, "saturating")) {
      H <- if (is.null(term$x50)) par$log_M_x50[term$midpoint] else log(term$x50)
      spec$saturating[[length(spec$saturating) + 1L]] <- list(b = b, log_x50 = H, numerator = term$name)
    } else {
      # The log numerator of a power ratio already entered .covariate_predictor().
      spec$power <- spec$power + if (term$kind == "ratio") -b else b
    }
    responses[[kind]] <- spec
  }
  responses
}

.mortality_density_effect <- function(spec, log_stock, state, y) {
  effect <- spec$power * log_stock
  for (term in spec$saturating) {
    log_x <- if (is.null(term$numerator)) log_stock else state[y, term$numerator] - log_stock
    effect <- effect + term$b * .saturating_fraction(log_x, term$log_x50)
  }
  effect
}

# Each row represents the whole stock at one date. The shift keeps the
# calculation stable on the log scale for both abundance and weighted sums.
.log_stock_totals <- function(log_numbers, weights = NULL) {
  shift <- apply(log_numbers, 1L, max)
  scaled <- exp(log_numbers - shift)
  if (!is.null(weights)) scaled <- scaled * weights
  shift + log(rowSums(scaled))
}

.survey_density_effect <- function(par, terms, log_N, Z, W, time, index) {
  "[<-" <- RTMB::ADoverload("[<-")
  effect <- numeric(length(time))
  for (term in terms) {
    rows <- term$rows
    year <- term$year
    density <- if (term$kind == "B") {
      focal <- index[rows, , drop = FALSE]
      log_N[focal] - Z[focal] * time[rows] + log(W[focal])
    } else {
      log_numbers <- log_N[year, , drop = FALSE] - Z[year, , drop = FALSE] * time[rows]
      weights <- if (term$kind == "B_total") W[year, , drop = FALSE]
      .log_stock_totals(log_numbers, weights)
    }
    effect[rows] <- par$beta_cov[term$coef] * density
  }
  effect
}
