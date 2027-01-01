# Keep total-stock contributions at one row per year, even when ages share M.
.density_unit <- function(dat, term) {
  if (term$kind != "ratio") return(.population_unit(dat, term$kind))
  mass <- .population_unit(dat, "B_total")
  if (is.na(mass)) NA_character_ else paste(term$name, "units /", mass)
}

.mortality_density_tables <- function(fit, interval = NULL) {
  d <- fit$dat
  terms <- Filter(function(t) identical(t$response, "saturating"), .mortality_density_terms(d))
  if (!length(terms)) return(NULL)
  p <- .tam_parameter_summary(fit, "Estimate")
  sdr <- fit[["sdrep"]]
  effects <- curves <- list()
  for (term in terms) {
    x <- .mortality_log_input(term, log(fit$rep$N), fit$rep$W, fit$rep$covariate_state)
    age <- if (term$kind %in% c("N", "B")) d$ages else NA_integer_
    b <- unname(p$beta_cov[term$coef])
    free <- !is.null(term$midpoint)
    h <- if (free) unname(p$log_M_x50[term$midpoint]) else log(term$x50)
    metadata <- data.frame(term = term$label, effect = b, x50 = exp(h),
      x50_estimated = free, unit = .density_unit(d, term))
    years <- unique(term$year)
    log_x <- as.vector(x[years, , drop = FALSE])
    effect <- b * .saturating_fraction(log_x, h)
    history <- data.frame(year = rep(d$years[years], length(age)),
      age = rep(age, each = length(years)), is_proj = rep(d$is_proj[years], length(age)),
      input = exp(log_x), log_effect = effect, multiplier = exp(effect))
    effects[[term$label]] <- data.frame(metadata, history)
    if (is.null(interval)) next

    # Hold X fixed. The derivatives of log(multiplier) are f and -b f (1-f).
    limits <- range(log_x[!history$is_proj])
    if (any(!is.finite(limits))) next
    grid <- seq(limits[1] + log(.8), limits[2] + log(1.2), length.out = 100L)
    f <- .saturating_fraction(grid, h)
    se <- rep(NA_real_, length(grid))
    if (isTRUE(sdr$pdHess)) {
      i <- which(names(sdr$par.fixed) == "beta_cov")[term$coef]
      J <- matrix(f, ncol = 1L)
      if (free) {
        i <- c(i, which(names(sdr$par.fixed) == "log_M_x50")[term$midpoint])
        J <- cbind(J, -b * f * .saturating_fraction(h, grid))
      }
      V <- sdr$cov.fixed[i, i, drop = FALSE]
      if (all(is.finite(V))) se <- sqrt(pmax(0, rowSums((J %*% V) * J)))
    }
    margin <- stats::qnorm(.5 + interval / 2) * se
    curves[[term$label]] <- data.frame(metadata, input = exp(grid),
      est = exp(b * f), lwr = exp(b * f - margin), upr = exp(b * f + margin),
      se = se, se_scale = "log", extrapolated = grid < limits[1] | grid > limits[2])
  }
  list(mortality_density = do.call(rbind, unname(effects)),
       mortality_response = do.call(rbind, unname(curves)))
}

.density_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  add <- function(issue, detail) out <<- rbind(out, data.frame(issue = issue, detail = detail))
  support <- function(label, year, x, H, b) {
    ok <- is.finite(x) & x > 0
    if (!any(ok) || !is.finite(H) || H <= 0 || !is.finite(b)) {
      add("density_scale", paste(label, "has a non-finite effect or an invalid midpoint or input."))
      return()
    }
    if (length(unique(year[ok & x < H])) < 3L || length(unique(year[ok & x > H])) < 3L) {
      add("density_midpoint", paste(label,
        "has fewer than three historical years on at least one side of the midpoint. Examine sensitivity to fixed midpoints."))
    }
    span <- abs(b) * diff(range(.saturating_fraction(log(x[ok]), log(H))))
    if (span < log(1.05)) add("density_contrast", paste(label,
      "changes its multiplier by less than 5% across historical inputs. A free midpoint may be weakly identified."))
  }
  d <- fit$dat
  curve <- d$rec$curve
  if (identical(curve$variant, "saturating")) {
    p <- .tam_parameter_summary(fit, "Estimate")
    H <- if (is.null(curve$x50)) exp(p$log_sr_x50) else curve$x50
    years <- d$rec$eligible
    keep <- !d$is_proj[years]
    support("Recruitment", d$years[years[keep]], exp(fit$rep$rec_log_parent[keep]), H, p$sr_effect)
    # The minimum elasticity of effective SSB for a negative coefficient is 1 + b/4.
    if (isTRUE(p$sr_effect < -4)) add("nonmonotone_spawners",
      "Effective SSB decreases near the midpoint as actual SSB increases. Check the fitted recruitment response.")
  }
  m <- .mortality_density_tables(fit)$mortality_density
  if (!is.null(m)) {
    for (label in unique(m$term)) {
      rows <- m[m$term == label & !m$is_proj, ]
      support(label, rows$year, rows$input, rows$x50[1L], rows$effect[1L])
    }
  }
  out
}
