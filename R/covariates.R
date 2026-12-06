# Each registered covariate has one state per calendar year. Extract its
# measurements before age aggregation or construction of projection rows.
.prepare_covariates <- function(data, years, is_proj, settings) {
  series <- lapply(names(settings), function(name) {
    spec <- settings[[name]]
    if (!identical(make.names(name), name) || name %in% c("year", "age", "obs",
        "N", "B", "ssb", "SSB", "fleet", "survey", "is_proj")) {
      cli::cli_abort("Use a non-reserved R column name for covariate {.val {name}}.")
    }
    fields <- c("process", "process_scale", "mean", "sd", "phi")
    if (!is.list(spec) || is.null(spec$process) || anyDuplicated(names(spec)) ||
        length(setdiff(names(spec), fields))) {
      cli::cli_abort("Covariate {.val {name}} needs a named process setting and accepts process_scale, mean, sd, and phi.")
    }
    spec$process <- match.arg(spec$process, c("iid", "rw", "ar1"))
    if (is.null(spec$process_scale)) spec$process_scale <- "identity"
    spec$process_scale <- match.arg(spec$process_scale, c("identity", "log"))
    for (key in c("sd", "phi", "mean")) {
      v <- spec[[key]]
      if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || !is.finite(v))) {
        cli::cli_abort("Covariate {.val {name}} requires a finite scalar {.arg {key}}.")
      }
    }
    if (!is.null(spec$sd) && spec$sd <= 0) cli::cli_abort("Covariate innovation sd must be positive.")
    if (!is.null(spec$phi) && (spec$process != "ar1" || abs(spec$phi) >= 1)) {
      cli::cli_abort("Covariate phi requires an AR1 process and must lie strictly between -1 and 1.")
    }
    if (spec$process == "rw" && !is.null(spec$mean)) {
      cli::cli_abort("A covariate random walk estimates its initial level. Omit mean.")
    }
    source <- names(Filter(function(d) name %in% names(d), data))
    if (length(source) != 1L) {
      cli::cli_abort("Covariate {.val {name}} must occur in exactly one input table; found {length(source)}.")
    }
    d <- data[[source]]
    sd_name <- paste0(name, "_sd")
    if (!sd_name %in% names(d)) {
      cli::cli_abort("Add {.field {sd_name}} to {.field {source}} for the observation SD of {.val {name}}.")
    }
    d <- d[d$year %in% years[!is_proj], c("year", name, sd_name), drop = FALSE]
    value <- d[[name]]; error <- d[[sd_name]]
    if (!is.numeric(value) || !is.numeric(error) || any(is.nan(value)) ||
        any(!is.na(value) & (!is.finite(value) | !is.finite(error) | error <= 0))) {
      cli::cli_abort("Observed {.val {name}} values must be finite with a positive, finite {.field {sd_name}}.")
    }
    d <- unique(d[!is.na(value), , drop = FALSE])
    if (anyDuplicated(d$year)) {
      cli::cli_abort("Replicated {.val {name}} values and SDs must agree within each year. Supply one annual measurement.")
    }
    required <- if (spec$process == "ar1" && is.null(spec$phi)) 3L else if (is.null(spec$sd)) 2L else 1L
    if (nrow(d) < required) cli::cli_abort("Covariate {.val {name}} needs at least {required} measured year(s) for these process settings.")
    i <- match(years, d$year)
    spec$obs <- spec$y <- d[[name]][i]
    spec$obs_sd <- spec$se <- d[[sd_name]][i]
    if (spec$process_scale == "log") {
      if (any(spec$obs <= 0, na.rm = TRUE)) cli::cli_abort("Log-scale covariate {.val {name}} requires positive observations.")
      spec$y <- log(spec$obs)
      spec$se <- spec$obs_sd / spec$obs
    }
    if (any(!is.finite(spec$se[!is.na(spec$obs)]) | spec$se[!is.na(spec$obs)] <= 0)) {
      cli::cli_abort("Observation SDs of {.val {name}} must remain finite and positive on the process scale.")
    }
    spec$name <- name
    spec$source <- source
    # Keep explicit NULL entries to prevent partial matching of mean_par, etc.
    for (key in c("sd", "mean", "phi")) if (!key %in% names(spec)) spec[key] <- list(NULL)
    spec$state_par <- paste0("cov_state_", name)
    spec$mean_par <- paste0("cov_mean_", name)
    spec$sd_par <- paste0("log_cov_sd_", name)
    spec$phi_par <- paste0("atanh_cov_phi_", name)
    spec
  })
  stats::setNames(series, names(settings))
}

.covariate_parameters <- function(dat) {
  out <- list()
  for (s in dat$covariates) {
    observed <- which(is.finite(s$y))
    initial <- if (length(observed) == 1L) rep(s$y[observed], length(dat$years)) else
      stats::approx(observed, s$y[observed], seq_along(dat$years), rule = 2)$y
    names(initial) <- dat$years
    rw <- s$process == "rw"
    out[[s$state_par]] <- if (rw) initial[-1L] else initial
    if (is.null(s$mean)) out[[s$mean_par]] <- unname(if (rw) initial[1L] else mean(s$y[observed]))
    if (is.null(s$sd)) {
      increments <- diff(s$y[observed]) / sqrt(diff(observed))
      scale <- if (rw) sqrt(mean(increments^2)) else stats::sd(s$y[observed])
      out[[s$sd_par]] <- log(max(scale, stats::median(s$se[observed]) / 2, 1e-8))
    }
    if (s$process == "ar1" && is.null(s$phi)) out[[s$phi_par]] <- 0
  }
  terms <- unlist(dat$covariate_terms, recursive = FALSE, use.names = FALSE)
  if (length(terms)) out$beta_cov <- stats::setNames(numeric(length(terms)),
    vapply(terms, `[[`, character(1), "label"))
  out
}

# Replace dynamic additive terms before building ordinary R design matrices.
# The tapes evaluate their annual values and slopes; the user-facing settings
# retain the original formulas for reporting and refitting.
.prepare_covariate_forms <- function(dat) {
  components <- c(N = "N_settings", R = "R_settings", F = "F_settings",
                  M = "M_settings", q = "index_settings")
  registered <- names(dat$covariates)
  for (setting in c(unname(components), "catch_settings")) {
    for (key in setdiff(names(dat[[setting]]), c("mu_form", "q_form"))) {
      value <- dat[[setting]][[key]]
      forms <- if (inherits(value, "formula")) list(value) else if (key == "cor_form" && is.list(value)) value
      for (f in forms) {
        if (!inherits(f, "formula")) next
        if (.formula_has_call(f, "density_dependent") ||
            (length(registered) && any(.formula_input_variables(f) %in% registered))) {
          cli::cli_abort("Latent covariates and density_dependent() are unavailable in {setting}${key}. Use a mean or survey catchability formula.")
        }
      }
    }
  }
  dat$covariate_terms <- setNames(vector("list", length(components)), names(components))
  dat$covariate_formulas <- list()
  next_coef <- 0L
  for (component in names(components)) {
    setting <- components[[component]]
    key <- if (component == "q") "q_form" else "mu_form"
    f <- dat[[setting]][[key]]
    if (is.null(f) || !inherits(f, "formula")) next
    if (!.formula_has_call(f, "density_dependent") &&
        (!length(registered) || !any(.formula_input_variables(f) %in% registered))) next
    data <- switch(component, F = dat$F_data, q = dat$obs$index,
      R = data.frame(year = dat$years), dat$pop_data)
    terms <- list()
    record <- function(kind, name, expr, scope) {
      rows <- rep(TRUE, nrow(data))
      if (!is.null(scope)) rows <- rows & as.character(data[[scope$type]]) == scope$name
      if (component == "N") rows <- rows & data$year > dat$years[1L] & data$age > dat$ages[1L]
      # Recruitment RW increments include the change from the first year's mean.
      if (kind %in% c("abundance", "biomass", "ratio")) rows <- rows & data$year > dat$years[1L]
      rows <- which(rows)
      supported <- if (component == "q") dat$is_observed[dat$obs_map$type == "index"] else rep(TRUE, nrow(data))
      if (!any(supported[rows] & data$year[rows] %in% dat$years[!dat$is_proj])) {
        cli::cli_abort("No eligible historical rows support {component} term {.code {deparse1(expr)}}.")
      }
      label <- paste(c(component, scope$id, deparse1(expr)), collapse = ":")
      if (any(vapply(terms, function(t) identical(t$label, label), logical(1)))) cli::cli_abort("Repeated latent covariate term {label}.")
      next_coef <<- next_coef + 1L
      terms[[length(terms) + 1L]] <<- list(kind = kind, name = name, label = label,
        coef = next_coef, rows = rows, year = match(data$year[rows], dat$years))
      NULL
    }
    strip <- function(x, env, scope = NULL) {
      if (is.symbol(x) && as.character(x) %in% registered) return(record("value", as.character(x), x, scope))
      if (!is.call(x)) return(x)
      op <- .formula_call_name(x)
      if (op == "(") return(strip(x[[2L]], env, scope))
      if (op == "+") {
        parts <- Filter(Negate(is.null), lapply(as.list(x)[-1L], strip, env = env, scope = scope))
        if (!length(parts)) return(NULL)
        return(Reduce(function(a, b) call("+", a, b), parts))
      }
      if (op == "-" && length(x) == 3L && identical(x[[3L]], 1)) {
        left <- strip(x[[2L]], env, scope)
        return(if (is.null(left)) 0 else call("-", left, 1))
      }
      if (op %in% c("for_fleet", "for_survey")) {
        spec <- .scope_spec(x, env)
        if ((spec$type == "fleet" && component != "F") || (spec$type == "survey" && component != "q")) {
          cli::cli_abort("{op}() is unavailable for {component}.")
        }
        if (!spec$name %in% as.character(data[[spec$type]])) cli::cli_abort("Unknown {spec$type} {.val {spec$name}}.")
        inner <- spec$formula
        value <- strip(inner[[2L]], environment(inner), spec)
        inner[[2L]] <- if (is.null(value)) 1 else value
        return(call(op, spec$name, inner))
      }
      if (op == "log" && length(x) == 2L && is.symbol(x[[2L]]) && as.character(x[[2L]]) %in% registered) {
        name <- as.character(x[[2L]])
        if (dat$covariates[[name]]$process_scale != "log") cli::cli_abort("log({name}) requires a positive latent covariate with process_scale = 'log'.")
        return(record("log", name, x, scope))
      }
      if (op == "density_dependent") {
        args <- as.list(match.call(density_dependent, x))[-1L]
        value <- args$x
        if (component == "q" && identical(value, quote(N))) {
          if (any(all.vars(args$by) %in% registered)) {
            cli::cli_abort("The grouping column in density_dependent(N, by = ...) must contain fixed group labels.")
          }
          x[[1L]] <- quote(q_power)
          return(x)
        }
        if (component != "M" || !is.null(args$by)) cli::cli_abort("Use density_dependent(N) in index_settings$q_form, or an ungrouped density_dependent(N), density_dependent(B) or density_dependent(covariate / B) in M_settings$mu_form.")
        if (identical(value, quote(N))) return(record("abundance", NULL, x, scope))
        if (identical(value, quote(B))) return(record("biomass", NULL, x, scope))
        if (is.call(value) && identical(value[[1L]], quote(`/`)) && is.symbol(value[[2L]]) && identical(value[[3L]], quote(B))) {
          name <- as.character(value[[2L]])
          if (!name %in% registered || dat$covariates[[name]]$process_scale != "log") {
            cli::cli_abort("density_dependent({name} / B) requires {.val {name}} in covariate_settings with process_scale = 'log'.")
          }
          return(record("ratio", name, x, scope))
        }
        cli::cli_abort("Use density_dependent(N), density_dependent(B) or density_dependent(covariate / B) for M.")
      }
      if (any(all.vars(x) %in% registered) || .formula_has_call(x, "density_dependent")) {
        cli::cli_abort("Unsupported latent covariate expression {.code {deparse1(x)}}. Use an additive name, log(name), or density_dependent() term.")
      }
      x
    }
    value <- strip(f[[2L]], environment(f))
    # A common slope plus all group-specific slopes contains one redundant
    # direction, even when the actual covariate values are still unknown.
    if (length(terms) > 1L) {
      groups <- split(terms, vapply(terms, function(t) paste(t$kind, t$name, sep = "/"), character(1)))
      for (group in groups[lengths(groups) > 1L]) {
        masks <- vapply(group, function(t) seq_len(nrow(data)) %in% t$rows, logical(nrow(data)))
        if (qr(masks)$rank < length(group)) {
          cli::cli_abort("Redundant {component} covariate slopes. Use one shared coefficient or independent group-specific coefficients.")
        }
      }
    }
    dat$covariate_formulas[[setting]] <- f
    f[[2L]] <- if (is.null(value)) 1 else value
    dat[[setting]][[key]] <- f
    dat$covariate_terms[[component]] <- terms
  }
  dat
}

.finish_covariate_forms <- function(dat) {
  for (setting in names(dat$covariate_formulas)) {
    key <- if (setting == "index_settings") "q_form" else "mu_form"
    dat[[setting]][[key]] <- dat$covariate_formulas[[setting]]
  }
  dat$covariate_formulas <- NULL
  kinds <- vapply(.mortality_density_terms(dat), `[[`, character(1), "kind")
  if ("abundance" %in% kinds && dat$M_settings$process != "off" &&
      anyDuplicated(dat$M_settings$age_blocks)) {
    cli::cli_abort(c(
      "density_dependent(N) requires a separate M state for each active age.",
      "i" = "Shared M age blocks impose the same mortality on ages with different abundances. Use single-age M_settings$age_breaks or process = 'off'."
    ))
  }
  if (any(kinds %in% c("biomass", "ratio"))) {
    w <- dat$W
    if (!is.null(dat$plus_ages)) w <- cbind(w[, -ncol(w), drop = FALSE], dat$W_plus_input)
    if (any(rowSums(w > 0)[-1L] == 0L)) cli::cli_abort("Density-dependent M requires positive stock biomass weights in each year after initialization.")
    if (!is.null(dat$rec$curve) && dat$rec$curve$lag == 0L &&
        (any(dat$spawn_time * dat$W * dat$P > 0) ||
         (!is.null(dat$plus_ages) && any(dat$spawn_time_plus * dat$W_plus_input * dat$P_plus_input > 0)))) {
      cli::cli_abort("Density-dependent M with spawning-time SSB and zero recruitment lag is circular. Use a positive stock-recruit lag.")
    }
  }
  dat
}
