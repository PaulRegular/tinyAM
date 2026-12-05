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
      residual <- x[rows] - x[rows - 1L]
      innovations[rows, j] <- residual / sd
      process_nll <- process_nll - sum(RTMB::dnorm(residual, 0, sd, log = TRUE))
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
      residual <- x[rows] - (mu + phi * (x[rows - 1L] - mu))
      innovations[1L, j] <- (x[1L] - mu) / first_sd
      innovations[rows, j] <- residual / sd
      process_nll <- process_nll - RTMB::dnorm(x[1L], mu, first_sd, log = TRUE) -
        sum(RTMB::dnorm(residual, 0, sd, log = TRUE))
    }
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

# Ordinary effects use the measured quantity's native scale. log(x) and the
# numerator of a biomass ratio use the latent log value directly.
.covariate_predictor <- function(component, par, dat, state, size) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- numeric(size)
  for (term in dat$covariate_terms[[component]]) {
    if (term$kind == "biomass") next
    spec <- dat$covariates[[term$name]]
    rows <- term$rows
    x <- state[term$year, term$name]
    if (term$kind == "value" && spec$process_scale == "log") x <- exp(x)
    out[rows] <- out[rows] + par$beta_cov[term$coef] * x
  }
  out
}

# The biomass part is evaluated only after January abundance and terminal
# weight are known. An unlinked covariate never enters this calculation.
.biomass_slopes <- function(par, dat) {
  "[<-" <- RTMB::ADoverload("[<-")
  terms <- Filter(function(term) term$kind %in% c("biomass", "ratio"), dat$covariate_terms$M)
  if (!length(terms)) return(NULL)
  slope <- matrix(0, length(dat$years), length(dat$ages),
    dimnames = list(year = dat$years, age = dat$ages))
  for (term in terms) {
    rows <- term$rows
    sign <- if (term$kind == "ratio") -1 else 1
    slope[rows] <- slope[rows] + sign * par$beta_cov[term$coef]
  }
  slope
}
