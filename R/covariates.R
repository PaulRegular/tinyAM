# Each registered covariate has one state per calendar year. Extract its
# measurements before age aggregation or construction of projection rows.
.prepare_covariates <- function(data, years, is_proj, settings) {
  series <- lapply(names(settings), function(name) {
    spec <- settings[[name]]
    if (!identical(make.names(name), name) || name %in% c("year", "age", "obs",
        "N", "B", "ssb", "SSB", "fleet", "survey", "is_proj")) {
      cli::cli_abort("Use a non-reserved R column name for covariate {.val {name}}.")
    }
    fields <- .model_feature_choices$covariate_settings
    if (!is.list(spec) || is.null(spec$process) || anyDuplicated(names(spec)) ||
        length(setdiff(names(spec), fields))) {
      cli::cli_abort("Covariate {.val {name}} needs a named process setting and accepts process_scale, mean, sd, and phi.")
    }
    spec$process <- match.arg(spec$process, .model_feature_choices$covariate_process)
    if (is.null(spec$process_scale)) spec$process_scale <- "identity"
    spec$process_scale <- match.arg(spec$process_scale, .model_feature_choices$covariate_scale)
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
  for (term in dat$covariate_terms$M) {
    if (!identical(term$response, "saturating")) next
    # At zero effect the midpoint has no influence on the likelihood.
    out$beta_cov[term$coef] <- -.1
    if (!is.null(term$midpoint)) {
      out$log_M_x50[term$label] <- 0
    }
  }
  out
}

.stock_quantity_name <- function(x) {
  if (!is.symbol(x)) return(NULL)
  name <- as.character(x)
  alias <- match(name, .population_summary_names)
  if (is.na(alias)) name else names(.population_summary_names)[alias]
}

.density_quantities <- c("N", "B", "N_total", "B_total")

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
  next_midpoint <- 0L
  for (component in names(components)) {
    setting <- components[[component]]
    key <- if (component == "q") "q_form" else "mu_form"
    f <- dat[[setting]][[key]]
    if (is.null(f) || !inherits(f, "formula")) next
    if (component %in% c("N", "M", "R") && length(registered)) {
      check_smooth <- function(x) {
        if (!is.call(x)) return(invisible(NULL))
        if (.formula_call_name(x) %in% c("s", "t2", "te", "ti") &&
            any(all.vars(x) %in% registered)) {
          cli::cli_abort(c(
            "{setting}${key} smooths require observed predictors, not registered latent covariates.",
            "i" = "Use the observed input column without registering it in covariate_settings, or use an additive latent-covariate term."
          ))
        }
        invisible(lapply(as.list(x)[-1L], check_smooth))
      }
      check_smooth(f[[2L]])
    }
    if (!.formula_has_call(f, "density_dependent") &&
        (!length(registered) || !any(.formula_input_variables(f) %in% registered))) next
    data <- switch(component, F = dat$F_data, q = dat$obs$index,
      R = data.frame(year = dat$years), dat$pop_data)
    terms <- list()
    in_scope <- function(scope) {
      if (is.null(scope)) rep(TRUE, nrow(data)) else as.character(data[[scope$type]]) == scope$name
    }
    record <- function(kind, name, expr, scope, rows = in_scope(scope), group = NULL,
                       response = NULL, x50 = NULL) {
      if (component == "N") rows <- rows & data$year > dat$years[1L] & data$age > dat$ages[1L]
      if (component == "M" && .initial_density_circular(dat, kind)) {
        rows <- rows & data$year > dat$years[1L]
      }
      rows <- which(rows)
      supported <- if (component == "q") dat$is_observed[dat$obs_map$type == "index"] else rep(TRUE, nrow(data))
      if (!any(supported[rows] & data$year[rows] %in% dat$years[!dat$is_proj])) {
        cli::cli_abort("No eligible historical rows support {component} term {.code {deparse1(expr)}}.")
      }
      if (identical(response, "saturating")) {
        expr$type <- response
        if (!is.null(x50)) expr$x50 <- x50
      }
      label <- paste(c(component, scope$id, deparse1(expr), group), collapse = ":")
      if (any(vapply(terms, function(t) identical(t$label, label), logical(1)))) cli::cli_abort("Repeated latent covariate term {label}.")
      next_coef <<- next_coef + 1L
      term <- list(kind = kind, name = name, label = label,
        coef = next_coef, rows = rows, year = match(data$year[rows], dat$years))
      if (!is.null(response)) term$response <- response
      if (identical(response, "saturating")) {
        term["x50"] <- list(x50)
        if (is.null(x50)) {
          next_midpoint <<- next_midpoint + 1L
          term$midpoint <- next_midpoint
        }
      }
      terms[[length(terms) + 1L]] <<- term
      invisible(NULL)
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
        args <- tryCatch(as.list(match.call(density_dependent, x))[-1L],
          error = function(e) cli::cli_abort("Invalid density_dependent() arguments: {conditionMessage(e)}"))
        response <- if ("type" %in% names(args)) {
          tryCatch(eval(args$type, env), error = function(e) NULL)
        } else "power"
        if (!is.character(response) || length(response) != 1L ||
            !response %in% c("power", "saturating")) {
          cli::cli_abort("Use type = 'power' or 'saturating' in density_dependent().")
        }
        response <- unname(response)
        if (response == "power" && "x50" %in% names(args)) {
          cli::cli_abort("x50 is only available with type = 'saturating' in M_settings$mu_form.")
        }
        value <- args[["x"]]
        quantity <- .stock_quantity_name(value)
        if (component == "q") {
          if (response != "power") {
            cli::cli_abort("Survey density_dependent() only supports type = 'power'. Use 'saturating' in M_settings$mu_form.")
          }
          if (length(quantity) && !quantity %in% .density_quantities) {
            cli::cli_abort("In q_form, use density_dependent(N), density_dependent(B), density_dependent(N_total) or density_dependent(B_total).")
          }
          if (is.null(quantity)) {
            cli::cli_abort("In q_form, supply a single model quantity to density_dependent().")
          }
          if (!is.null(args$by) &&
              (!(is.symbol(args$by) || is.character(args$by)) ||
               length(args$by) != 1L || !as.character(args$by) %in% names(data) ||
               as.character(args$by) %in% registered)) {
            cli::cli_abort("The grouping column in density_dependent(..., by = ...) must be an index column with fixed group labels.")
          }
          if (quantity == "N") {
            args$type <- NULL
            return(as.call(c(list(quote(q_power)), args)))
          }
          if (dat$index_settings$q_link != "log") {
            cli::cli_abort("density_dependent() requires index_settings$q_link = 'log'.")
          }
          by <- if (!is.null(args$by)) as.character(args$by)
          rows <- in_scope(scope)
          group_data <- data[rows, , drop = FALSE]
          attr(group_data, "observation_support") <- dat$is_observed[dat$obs_map$type == "index"][rows]
          groups <- .make_q_power(list(by = by), group_data, "density_dependent()")
          expr <- call("density_dependent", as.name(quantity))
          if (!is.null(by)) expr <- as.call(c(as.list(expr), list(by = as.name(by))))
          for (id in seq_along(groups$levels)) {
            selected <- rows
            selected[rows] <- groups$index == id
            record(quantity, NULL, expr, scope, selected,
              group = if (!is.null(by)) groups$levels[id], response = response)
          }
          return(NULL)
        }
        if (component != "M" || !is.null(args$by)) {
          cli::cli_abort("Use density_dependent() in index_settings$q_form or without by in M_settings$mu_form.")
        }
        x50 <- .response_control(args$x50, env, "x50")
        if (length(quantity) && quantity %in% .density_quantities) {
          return(record(quantity, NULL, call("density_dependent", as.name(quantity)), scope,
            response = response, x50 = x50))
        }
        if (is.call(value) && length(value) == 3L && identical(value[[1L]], quote(`/`)) && is.symbol(value[[2L]])) {
          if (!identical(.stock_quantity_name(value[[3L]]), "B_total")) {
            cli::cli_abort("Use B_total or biomass as the denominator in a density_dependent() ratio.")
          }
          name <- as.character(value[[2L]])
          if (!name %in% registered || dat$covariates[[name]]$process_scale != "log") {
            cli::cli_abort("density_dependent({name} / B_total) requires {.val {name}} in covariate_settings with process_scale = 'log'.")
          }
          expr <- call("density_dependent", call("/", value[[2L]], quote(B_total)))
          return(record("ratio", name, expr, scope, response = response, x50 = x50))
        }
        cli::cli_abort("For M, use N, B, N_total, B_total, or a positive annual covariate divided by B_total in density_dependent().")
      }
      if (component == "R" && op %in% .recruitment_markers) return(x)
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
  q_terms <- .survey_density_terms(dat)
  q_rows <- unlist(lapply(q_terms, `[[`, "rows"), use.names = FALSE)
  if (anyDuplicated(q_rows) || any(dat$q_power$index[q_rows] > 0L)) {
    cli::cli_abort("Use one density_dependent() or q_power() term per survey observation.")
  }
  if (any(kinds %in% c("N", "B")) && dat$M_settings$process != "off" &&
      anyDuplicated(dat$M_settings$age_blocks)) {
    cli::cli_abort(c(
      "Density dependence at age requires a separate M state for each active age.",
      "i" = "Shared M age blocks impose the same mortality on ages with different densities. Use single-age M_settings$age_breaks or process = 'off'."
    ))
  }
  if (any(kinds %in% c("N_total", "B_total", "ratio"))) {
    if (!is.null(dat$rec$curve) && dat$rec$curve$lag == 0L &&
        (any(dat$spawn_time * dat$W * dat$P > 0) ||
         (!is.null(dat$plus_ages) && any(dat$spawn_time_plus * dat$W_plus_input * dat$P_plus_input > 0)))) {
      cli::cli_abort("Density-dependent M with spawning-time SSB and zero recruitment lag is circular. Use a positive stock-recruit lag.")
    }
  }
  .check_density_weights(dat, kinds, q_terms)
  dat
}

# An exponential age structure needs Z before totals are known. A split
# plus group's initial weight needs terminal Z unless all its weights agree.
.initial_density_circular <- function(dat, kind) {
  split <- !is.null(dat$plus_ages) && length(unique(dat$W_plus_input[1L, ])) > 1L
  (dat$N_settings$init == "exp" & kind %in% c("N_total", "B_total", "ratio")) |
    (split & kind %in% c("B", "B_total", "ratio"))
}

.check_density_weights <- function(dat, mortality_kinds, q_terms) {
  q_biomass <- Filter(function(term) term$kind %in% c("B", "B_total"), q_terms)
  if (!any(mortality_kinds %in% c("B", "B_total", "ratio")) && !length(q_biomass)) return(invisible(NULL))
  positive <- dat$W > 0
  if (!is.null(dat$plus_ages)) positive[, ncol(positive)] <- rowSums(dat$W_plus_input > 0) > 0L
  any_at_age <- rowSums(positive) > 0L
  used <- function(kind) seq_along(dat$years) > as.integer(.initial_density_circular(dat, kind))
  if ("B" %in% mortality_kinds && any(!positive[used("B"), , drop = FALSE])) {
    cli::cli_abort("Density-dependent M using B requires positive stock weights at every modeled age in each year of feedback.")
  }
  if (any(mortality_kinds %in% c("B_total", "ratio")) && any(!any_at_age[used("B_total")])) {
    cli::cli_abort("Density-dependent M requires positive stock biomass weights in each year of feedback.")
  }
  for (term in q_biomass) {
    valid <- if (term$kind == "B") {
      age <- match(dat$obs$index$age[term$rows], dat$ages)
      positive[cbind(term$year, age)]
    } else {
      any_at_age[term$year]
    }
    if (any(!valid)) cli::cli_abort("Survey density term {term$label} requires positive stock biomass at its sampling ages and years.")
  }
  invisible(NULL)
}
