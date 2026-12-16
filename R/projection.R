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

# Projection controls retain calendar-year names after preparation.
.projection_vector <- function(x, years, label) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)) || any(x < 0)) {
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
  if (!ad && (!is.finite(k) || abs(residual(k)) > 1e-8 * max(1, target))) {
    cli::cli_abort("Catch projection solver did not converge for {year}; requested catch was not changed.")
  }
  k
}
