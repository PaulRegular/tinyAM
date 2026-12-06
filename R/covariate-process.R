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

# Ordinary effects use the measured quantity's native scale. log(x) and the
# numerator of a biomass ratio use the latent log value directly.
.covariate_predictor <- function(component, par, dat, state, size) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- numeric(size)
  for (term in dat$covariate_terms[[component]]) {
    if (term$kind %in% c("abundance", "biomass")) next
    spec <- dat$covariates[[term$name]]
    rows <- term$rows
    x <- state[term$year, term$name]
    if (term$kind == "value" && spec$process_scale == "log") x <- exp(x)
    out[rows] <- out[rows] + par$beta_cov[term$coef] * x
  }
  out
}

.mortality_density_terms <- function(dat) {
  Filter(function(term) term$kind %in% c("abundance", "biomass", "ratio"), dat$covariate_terms$M)
}

# These slopes multiply January stock quantities in the annual population
# calculation. The covariate part of a ratio has already entered its predictor.
.mortality_density_slopes <- function(par, dat) {
  slopes <- list()
  for (term in .mortality_density_terms(dat)) {
    beta <- par$beta_cov[term$coef]
    if (term$kind == "abundance") {
      slopes$abundance <- beta
    } else {
      if (is.null(slopes$biomass)) slopes$biomass <- 0
      if (term$kind == "ratio") beta <- -beta
      slopes$biomass <- slopes$biomass + beta
    }
  }
  slopes
}
