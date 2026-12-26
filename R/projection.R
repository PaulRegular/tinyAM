# Keep future assumptions separate from the historical observations.
.projection_inputs <- function(data) {
  future <- list()
  for (nm in names(data)) {
    x <- data[[nm]]
    if (!is.data.frame(x) || !"is_proj" %in% names(x)) next
    if (!is.logical(x$is_proj) || anyNA(x$is_proj)) {
      cli::cli_abort("{nm}$is_proj must be TRUE for projections and FALSE for historical rows.")
    }
    if (any(x$is_proj)) future[[nm]] <- x[x$is_proj, , drop = FALSE]
  }
  future
}

.historical_inputs <- function(data) {
  for (nm in names(data)) {
    x <- data[[nm]]
    if (!is.data.frame(x) || !"is_proj" %in% names(x)) next
    x <- x[!x$is_proj, , drop = FALSE]
    x$is_proj <- NULL
    data[[nm]] <- x
  }
  data
}

.projection_keys <- function(x, nm) {
  c("year", "age", switch(nm, catch = intersect("fleet", names(x)),
    index = "survey", weight = intersect(c("type", "fleet"), names(x))))
}

.projection_key <- function(x, keys) {
  do.call(paste, c(lapply(x[keys], function(z) ifelse(is.na(z), "<shared>", as.character(z))), sep = "\r"))
}

.check_projection_input <- function(d, history, nm) {
  keys <- .projection_keys(d, nm)
  if (any(!is.finite(d$year)) || any(d$year != trunc(d$year)) ||
      any(!is.finite(d$age)) || any(d$age != trunc(d$age))) {
    cli::cli_abort("Projection years and ages in {nm} must be finite whole numbers.")
  }
  if (anyDuplicated(d[keys])) {
    cli::cli_abort("Duplicate projection rows in {nm}. Supply one row per {paste(keys, collapse = ', ')}.")
  }
  if (any(!.projection_key(d, keys[-1L]) %in% .projection_key(history, keys[-1L]))) {
    cli::cli_abort("Projection rows in {nm} must use historical combinations of {paste(keys[-1L], collapse = ', ')}.")
  }
  if (nm %in% c("catch", "index") && any(!is.na(d$obs))) {
    cli::cli_abort("Set {nm}$obs to NA in projection rows. Future observations cannot enter the fit.")
  }
  for (field in names(d)) {
    x <- d[[field]]
    if (is.numeric(x) && any(is.nan(x) | is.infinite(x))) {
      cli::cli_abort("Projection values in {nm}${field} must be finite or NA.")
    }
  }
  if (nm == "weight" && any(d$obs < 0, na.rm = TRUE)) {
    cli::cli_abort("Projected weights must be non-negative.")
  }
  fractions <- switch(nm, maturity = c("obs", "spawn_time"), index = "samp_time")
  for (field in intersect(fractions, names(d))) {
    if (any(d[[field]] < 0 | d[[field]] > 1, na.rm = TRUE)) {
      cli::cli_abort("Projection values in {nm}${field} must be between 0 and 1.")
    }
  }
}

.projection_predictors <- function(dat, nm) {
  forms <- switch(nm,
    pop_covariates = list(dat$N_settings$mu_form, dat$R_settings$mu_form,
      dat$M_settings$mu_form, dat$M_settings$mu_supplied),
    catch = dat$catch_settings[c("sd_form", "sd_supplied")],
    index = dat$index_settings[c("q_form", "sd_form", "sd_supplied")])
  unique(unlist(lapply(forms, .formula_input_variables), use.names = FALSE))
}

# A sparse survey can be absent in the last assessment year. Use the last
# historical row for that survey and age as the default for a requested row.
.extend_survey_projection <- function(x, d, keys) {
  history <- x[!x$is_proj, , drop = FALSE]
  history <- history[order(history$year, decreasing = TRUE), , drop = FALSE]
  rows <- match(.projection_key(d, keys[-1L]), .projection_key(history, keys[-1L]))
  if (anyNA(rows)) cli::cli_abort("Projected survey and age must occur in the fitted historical data.")
  template <- history[rows, , drop = FALSE]
  template$year <- d$year
  template$obs <- NA_real_
  template$is_proj <- TRUE
  x <- rbind(x, template)
  x[order(x$age, x$year), , drop = FALSE]
}

.apply_projection_inputs <- function(dat) {
  latent <- names(dat$covariate_settings)
  if (length(latent)) latent <- c(latent, paste0(latent, "_sd"))
  for (nm in names(dat$projection_inputs)) {
    d <- dat$projection_inputs[[nm]]
    if (any(!d$year %in% dat$proj_years)) {
      cli::cli_abort("Projection rows in {nm} must fall within {min(dat$proj_years)}-{max(dat$proj_years)}. Check years and proj_settings$n_proj.")
    }
    x <- dat$obs[[nm]]
    keys <- .projection_keys(x, nm)
    key <- .projection_key(d, keys)
    target <- .projection_key(x, keys)
    missing <- !key %in% target
    if (nm == "index" && any(missing)) {
      x <- .extend_survey_projection(x, d[missing, , drop = FALSE], keys)
      target <- .projection_key(x, keys)
    }
    rows <- match(key, target)
    if (anyNA(rows) || anyDuplicated(target[target %in% key])) {
      cli::cli_abort("Each projection row in {nm} must match one modeled row. Use the plus age for predictors and native ages for weight and maturity.")
    }
    fields <- setdiff(names(d), c(keys, "is_proj"))
    fields <- fields[vapply(d[fields], function(z) any(!is.na(z)), logical(1))]
    if (any(fields %in% latent)) {
      cli::cli_abort("Remove future values of {intersect(fields, latent)}. Registered latent covariates follow their fitted processes.")
    }
    if (nm == "catch") {
      fixed <- intersect(fields, .formula_input_variables(dat$F_settings$mu_form))
      if (length(fixed)) {
        cli::cli_inform("Fishing mortality projections retain terminal selectivity. Future values of {fixed} do not affect projected fishing mortality.")
      }
    }
    predictors <- .projection_predictors(dat, nm)
    for (field in fields) {
      keep <- !is.na(d[[field]])
      value <- d[[field]][keep]
      i <- rows[keep]
      past <- x[[field]][!x$is_proj]
      if (field == "unit" && any(value != x[[field]][i])) {
        cli::cli_abort("Projection units must match historical units in {nm}.")
      }
      if ((is.factor(value) || is.character(value)) && any(!value %in% past)) {
        cli::cli_abort("Use historical levels for {nm}${field} in projection rows.")
      }
      if (is.numeric(value) && field %in% predictors && any(is.finite(past))) {
        bounds <- range(past, finite = TRUE)
        if (any(value < bounds[1L] | value > bounds[2L])) {
          cli::cli_warn("Projected {nm}${field} values extend outside the historical range ({bounds[1L]} to {bounds[2L]}). Check the extrapolation.")
        }
      }
      x[[field]][i] <- value
    }
    dat$obs[[nm]] <- x
  }
  dat
}

# Projection controls retain calendar-year names after preparation.
.projection_vector <- function(x, years, label) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)) || any(x < 0)) {
    what <- if (label == "F_mult") "multipliers" else "catch biomass values"
    cli::cli_abort("proj_settings${label} must contain finite, non-negative {what}.")
  }
  if (!is.null(names(x))) {
    if (anyDuplicated(names(x)) || !setequal(names(x), as.character(years))) {
      cli::cli_abort("Named proj_settings${label} must identify every projection year exactly once.")
    }
    x <- x[as.character(years)]
  } else if (length(x) == 1L) {
    x <- rep(x, length(years))
  }
  if (length(x) != length(years)) cli::cli_abort("length(proj_settings${label}) must equal n_proj, or be one for a constant projection.")
  stats::setNames(x, years)
}

# A vector always controls the whole fishery. Named lists and matrices
# explicitly identify fleets, even when the years and fleets have numeric names.
.projection_control <- function(dat, control) {
  x <- dat$proj_settings[[control]]
  years <- dat$proj_years
  if (is.null(dim(x)) && !is.list(x)) {
    values <- .projection_vector(x, years, control)
    if (control == "F_mult" && any(values == 0)) {
      cli::cli_warn("Zero F multiplier is approximated by 1e-12; use catch = 0 for exactly zero projected removals.")
      values[values == 0] <- 1e-12
    }
    return(values)
  }
  if (!dat$has_fleet) {
    cli::cli_abort("Fleet controls require a fleet column in the catch table.")
  }
  if (is.matrix(x) && is.numeric(x)) {
    if (is.null(rownames(x)) || anyDuplicated(rownames(x)) ||
        !setequal(rownames(x), as.character(years))) {
      cli::cli_abort("Rows of proj_settings${control} must name every projection year exactly once.")
    }
    x <- stats::setNames(lapply(seq_len(ncol(x)), function(i) {
      x[, i]
    }), colnames(x))
  } else if (!is.list(x) || !is.null(dim(x))) {
    cli::cli_abort("Supply a named list or numeric year-by-fleet matrix for fleet-specific {control}.")
  }
  if (is.null(names(x)) || anyDuplicated(names(x)) || !setequal(names(x), dat$fleets)) {
    cli::cli_abort("Fleet-specific {control} must name every fleet exactly once. Expected {paste(dat$fleets, collapse = ', ')}.")
  }
  values <- vapply(dat$fleets, function(f) {
    .projection_vector(x[[f]], years, paste0(control, "[[", f, "]]"))
  }, numeric(length(years)))
  matrix(values, nrow = length(years), dimnames = list(year = years, fleet = dat$fleets))
}

.projection_closed <- function(dat) {
  closed <- base::matrix(FALSE, length(dat$years), length(dat$fleets),
    dimnames = list(year = dat$years, fleet = dat$fleets))
  if (any(dat$is_proj)) {
    values <- dat$proj_settings$catch
    if (is.null(values)) values <- dat$proj_settings$F_mult
    closed[dat$is_proj, ] <- values == 0
  }
  closed
}

# The continuous Baranov fraction includes its limit at zero total mortality.
.baranov_fraction <- function(Z) {
  if (inherits(Z, "advector")) return(-expm1(-Z) / Z)
  out <- rep(1, length(Z))
  positive <- Z != 0
  out[positive] <- -expm1(-Z[positive]) / Z[positive]
  out
}

.catch_biomass <- function(k, N, W, F_ref, M) {
  F <- k * F_ref
  sum(N * W * F * .baranov_fraction(F + M))
}

.solve_catch <- function(target, N, W, F_ref, M, year, active = NULL) {
  if (target == 0) return(0)
  if (is.null(active)) active <- if (inherits(F_ref, "advector")) rep(TRUE, length(F_ref)) else F_ref > 0
  biomass <- sum(N[active] * W[active])
  ad <- inherits(biomass, "advector") || inherits(F_ref, "advector") || inherits(M, "advector")
  if (!ad && (!is.finite(biomass) || target >= biomass || !any(active) || any(F_ref < 0))) {
    cli::cli_abort("Catch projection for {year} is infeasible: target {signif(target, 6)} must be below vulnerable biomass {signif(biomass, 6)} with positive terminal F.")
  }
  # RTMB root bounds are data, not AD parameters. Use a wide finite bracket;
  # an unresolved root is an error, never a capped fishing mortality.
  upper <- 1e8
  residual <- function(k) .catch_biomass(k, N, W, F_ref, M) - target
  if (!ad && residual(upper) <= 0) cli::cli_abort("Could not bracket catch projection for {year}; target was not changed.")
  # A log multiplier gives relative accuracy across catch/abundance scales.
  f <- function(log_k) residual(exp(log_k)) / target
  root <- RTMB::uniroot(f, lower = -700, upper = log(upper), tol = 1e-10, maxiter = 200)$root
  k <- exp(root)
  if (ad) {
    # The taped root can miss the requested tolerance for small catch targets.
    # Refine log(k) once using the Baranov derivative d(catch)/d(log k).
    F <- k * F_ref
    Z <- F + M
    g <- .baranov_fraction(Z)
    slope <- sum(N * W * F * (M * g + F * exp(-Z)) / Z)
    # Bound the step at infeasible trial values during optimization.
    step <- (sum(N * W * F * g) - target) / (slope + target * .Machine$double.eps^2)
    k <- k * exp(-tanh(step))
  }
  if (!ad && (!is.finite(k) || abs(residual(k)) > 1e-8 * max(1, target))) {
    cli::cli_abort("Catch projection solver did not converge for {year}; requested catch was not changed.")
  }
  k
}
