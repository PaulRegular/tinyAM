#' Check numerical convergence and model diagnostics
#'
#' @description
#' Review one or more fitted models' optimization, uncertainty, formula designs and
#' residual patterns. Numerical convergence, known structural problems and
#' advisory findings are reported separately. A converged model can still have
#' weakly estimated parameters or unsuitable biological assumptions.
#'
#' @details
#' ### Numerical convergence
#'
#' Numerical checks require optimizer success, finite estimates and predictions,
#' a sufficiently small gradient, and successful uncertainty calculation with a
#' positive-definite Hessian. At an active parameter bound, the gradient is
#' adjusted for the direction in which the parameter is allowed to move. Both
#' raw and adjusted gradients are retained.
#' Stock-recruit models also require positive, finite parent spawning
#' biomass for each historical recruitment year.
#'
#' ### Structure and advisory findings
#'
#' Structural checks look for redundant formula coefficients. Passing these
#' checks does not prove that abundance, mortality and catchability are
#' distinguishable from the available data. Advisory findings include strong
#' parameter correlations, variance or correlation boundaries, sparse data and
#' standardized residual patterns. These do not change numerical convergence.
#' Residual summaries use historical observations with finite standardized
#' residuals. Sampled zeros contribute to Tweedie summaries. In delta models,
#' zeros inform the occurrence model, but only positive observations have
#' standardized residuals. These residuals depend on fitted states and their
#' shrinkage, so they do not independently test the observation distribution.
#'
#' By default the function uses information already available in the fit and
#' does not refit the model. `detailed = TRUE` also examines covariance
#' eigenvalues to identify weakly estimated combinations of fixed parameters. Profiles,
#' one-step residuals, simulations and retrospectives are separate investigations.
#' Mortality-mean advisories highlight jointly estimated M mean/residual
#' variation and F/M mean variation. Formula-effect advisories flag 95% AR1
#' correlation intervals wider than 0.5 and process-SD intervals spanning more
#' than a factor of ten, including catchability effects. With M random slopes,
#' these interval checks also cover the residual M SD and age-block/year AR1
#' correlations. Catchability groups
#' with fewer than five observed effect levels are flagged when process SD or
#' correlation is estimated. Observation-specific IID effects with estimated
#' observation SD receive a caution under the logit link; exact log-link
#' variance aliases are rejected before fitting.
#' Logistic curves are flagged when the fitted midpoint is outside the observed
#' age/size range and its 95% interval is wider than that range.
#' Saturating recruitment and mortality responses are flagged if fewer than
#' three historical years contribute inputs on either side of their midpoint,
#' or their multiplier changes by less than 5% over the historical range.
#' These are screening rules. A recruitment coefficient below -4 also triggers
#' an advisory because effective SSB then decreases near the midpoint.
#' Stock-recruit advisories flag limited parent-SSB contrast, wide curve or AR1
#' intervals, and absolute correlation above 0.5 between adjacent recruitment
#' innovations when at least 15 historical innovations are available. The first
#' stationary AR1 residual is excluded. When estimating Beverton-Holt shape,
#' the checks flag fewer than three historical parent years below the fitted
#' half-saturation biomass. This is a descriptive check of low-biomass support.
#' Innovations depend on fitted states;
#' this check can reveal an unsuitable residual process but does not establish
#' or rule out a biological stock-recruit relationship.
#' These descriptive thresholds identify imprecise estimates; they do not prove
#' a structural problem or change the convergence criteria.
#'
#' Supply fitted models individually, as in `check_tam(base, alternative)`, or
#' use a named `model_list`. Models are checked separately, without ranking or
#' requiring matching observations. An omitted `grad_tol` uses each model's own
#' stored tolerance. A supplied tolerance and `detailed` apply to every model.
#'
#' @param fit A fitted `tam_fit` object. May be omitted when supplying models
#'   through named `...` arguments or `model_list`.
#' @param ... Additional fitted `tam_fit` objects. Names label the models;
#'   unnamed models use their expression names. Unused by the print methods.
#' @param model_list Optional named list of fitted `tam_fit` objects. Supply
#'   this or individual models, not both.
#' @param grad_tol Positive gradient tolerance. `NULL` uses the tolerance stored
#'   in the fit.
#' @param detailed Examine covariance eigenvalues and weak parameter directions?
#' @return For one individual model, a `tam_check` list with `is_converged`, `numerical`, `structural`,
#'   `structural_status`, `advisories`, `residuals`, `data`, and `curvature`.
#'   `numerical` records pass, fail or not-assessed status for each check.
#'   Calling this function does not modify the fit or emit warnings; its print
#'   method displays the findings.
#'   Multiple models, or an explicit `model_list` (even with one model), return
#'   a `tam_checks` named list of these results. Its print method shows each
#'   model's findings under its name. Access a model with `checks[["Base"]]`.
#' @examples
#' \dontrun{
#' checks <- check_tam(fit)
#' checks$is_converged
#' checks$residuals
#' check_tam(fit, detailed = TRUE)
#' check_tam(fit, alternative)
#' checks <- check_tam(model_list = list(Base = fit, Alternative = alternative))
#' checks$Base$is_converged
#' }
#' @seealso [fit_tam()], [check_laplace()], [sim_tam()], [fit_retro()], [tidy_obs_pred()]
#' @export
check_tam <- function(fit, ..., grad_tol = NULL, detailed = FALSE, model_list = NULL) {
  dots <- list(...)
  if (!missing(fit) && !length(dots) && is.null(model_list)) {
    return(.check_tam_fit(fit, grad_tol = grad_tol, detailed = detailed))
  }
  expressions <- as.list(substitute(list(...)))[-1L]
  if (!missing(fit)) {
    dots <- c(list(fit), dots)
    expressions <- c(list(substitute(fit)), expressions)
  }
  models <- .dots_or_list(dots, expressions, model_list = model_list)$fits
  checks <- lapply(models, .check_tam_fit, grad_tol = grad_tol, detailed = detailed)
  if (is.null(model_list) && length(checks) == 1L) return(checks[[1L]])
  structure(checks, class = c("tam_checks", "list"))
}

.check_tam_fit <- function(fit, grad_tol = NULL, detailed = FALSE) {
  fit <- .require_tam_fit(fit, arg = "fit")
  if (is.null(grad_tol)) grad_tol <- fit$grad_tol
  if (!is.numeric(grad_tol) || length(grad_tol) != 1L ||
    !is.finite(grad_tol) || grad_tol <= 0) {
    cli::cli_abort("{.arg grad_tol} must be one positive finite number.")
  }
  if (!is.logical(detailed) || length(detailed) != 1L || is.na(detailed)) {
    cli::cli_abort("{.arg detailed} must be TRUE or FALSE.")
  }

  opt <- if (is.list(fit$opt)) fit$opt else NULL
  sdr <- if (is.list(fit[["sdrep"]]) && !inherits(fit[["sdrep"]], "try-error")) fit[["sdrep"]] else NULL
  gradient <- if (!is.null(sdr$gradient.fixed)) sdr$gradient.fixed else fit$gradient
  parameters <- if (!is.null(opt$par)) opt$par else sdr$par.fixed
  bounds <- fit$bounds
  if (is.null(bounds) && !is.null(parameters)) {
    lower <- rep(-Inf, length(parameters))
    lower[names(parameters) %in% c("dq", "dmu_f")] <- 0
    bounds <- list(lower = lower, upper = rep(Inf, length(parameters)))
  }
  projected <- .project_gradient(gradient, parameters, bounds)
  max_gradient <- function(x) {
    if (is.null(x)) {
      return(NA_real_)
    }
    if (any(!is.finite(x))) {
      return(Inf)
    }
    if (length(x)) max(abs(x)) else 0
  }
  raw_max <- max_gradient(gradient)
  adjusted_max <- max_gradient(projected$gradient)
  status <- function(value) {
    if (length(value) != 1L || is.na(value)) "not_assessed" else if (value) "pass" else "fail"
  }
  row <- function(check, value, detail) {
    data.frame(
      check = check, status = status(value), detail = detail,
      stringsAsFactors = FALSE
    )
  }
  finite_parameters <- if (is.null(parameters)) NA else all(is.finite(parameters))
  if (!is.null(sdr$par.random)) {
    finite_parameters <- isTRUE(finite_parameters) &&
      all(is.finite(sdr$par.random))
  }
  covariance <- sdr$cov.fixed
  uncertainty_ok <- if (is.null(sdr)) {
    NA
  } else {
    if (is.null(covariance)) {
      NA
    } else {
      all(is.finite(covariance)) &&
        all(diag(covariance) >= 0)
    }
  }
  numerical <- rbind(
    row(
      "optimizer", if (is.null(opt$convergence)) NA else opt$convergence == 0,
      if (is.null(opt)) {
        "Optimizer result unavailable."
      } else {
        paste0("Code ", opt$convergence, ": ", opt$message)
      }
    ),
    row(
      "objective", if (is.null(opt$objective)) NA else is.finite(opt$objective),
      paste("Objective:", if (is.null(opt$objective)) "unavailable" else signif(opt$objective, 7))
    ),
    row("parameters", finite_parameters, "Fixed estimates and available random states must be finite."),
    row(
      "gradient", if (is.na(adjusted_max)) {
        NA
      } else {
        is.finite(adjusted_max) && adjusted_max <= grad_tol
      },
      sprintf(
        "Adjusted maximum %s; raw maximum %s; tolerance %s.",
        signif(adjusted_max, 3), signif(raw_max, 3), grad_tol
      )
    ),
    row("uncertainty", uncertainty_ok, if (!is.null(fit$sdreport_error)) {
      fit$sdreport_error
    } else {
      "Fixed-parameter covariance must be available and finite."
    }),
    row(
      "hessian", if (is.null(sdr$pdHess)) NA else isTRUE(sdr$pdHess),
      "The Hessian must be positive definite."
    ),
    row(
      "predictions", if (is.null(fit$rep$log_pred) || is.null(fit$rep$sd_obs)) {
        NA
      } else {
        valid <- is.finite(fit$rep$log_pred)
        map <- fit$dat$obs_map
        if (!is.null(map$is_structural) && nrow(map) == length(valid)) {
          zero <- map$type == "catch" & map$is_structural
          valid[zero] <- fit$rep$log_pred[zero] %in% -Inf
        }
        all(valid) && all(is.finite(fit$rep$sd_obs) & fit$rep$sd_obs > 0)
      },
      "Log predictions and positive observation SDs must be finite, except structurally unfished ages and deliberately zero projected catches."
    )
  )
  if (!is.null(fit$dat$rec$curve)) {
    parent <- .rec_parent_ssb(fit)
    numerical <- rbind(numerical, row("parent_ssb", parent$valid,
      if (parent$valid) {
        "Historical parent SSB is positive and finite."
      } else if (!length(parent$ssb)) {
        "No historical parent SSB estimates are available for the stock-recruit curve."
      } else {
        sprintf("Invalid parent SSB in %d of %d historical recruitment years. Stock-recruit curve unavailable.",
          parent$invalid, length(parent$ssb))
      }))
  }
  structural <- .check_tam_structure(fit$dat, fit$parameter_map)
  structural_status <- if (!nrow(structural) || all(structural$status == "not_assessed")) {
    "not_assessed"
  } else if (any(structural$status == "fail")) "issues" else "no_known_issues"
  residuals <- .check_tam_residuals(fit$obs_pred)
  data <- .check_tam_data_summary(fit$dat)
  advisories <- .check_tam_advisories(fit, projected$active, residuals, data)
  curvature <- if (detailed) .check_tam_curvature(covariance, names(parameters)) else NULL
  structure(list(
    is_converged = all(numerical$status == "pass"),
    numerical = numerical, max_gradient = adjusted_max, raw_max_gradient = raw_max,
    grad_tol = grad_tol, optimizer_code = opt$convergence,
    optimizer_message = opt$message, pd_hessian = sdr$pdHess,
    active_bounds = projected$active, structural = structural,
    structural_status = structural_status, advisories = advisories,
    residuals = residuals, data = data, curvature = curvature
  ), class = "tam_check")
}

.project_gradient <- function(gradient, parameters, bounds) {
  active <- rep(FALSE, length(gradient))
  if (!is.null(gradient) && !is.null(parameters) &&
    length(gradient) == length(parameters) && !is.null(bounds)) {
    at_lower <- is.finite(bounds$lower) & !is.na(parameters) & parameters == bounds$lower
    at_upper <- is.finite(bounds$upper) & !is.na(parameters) & parameters == bounds$upper
    active <- at_lower | at_upper
    lower <- at_lower & is.finite(gradient)
    upper <- at_upper & is.finite(gradient)
    gradient[lower] <- pmin(gradient[lower], 0)
    gradient[upper] <- pmax(gradient[upper], 0)
  } else if (!is.null(gradient) && !is.null(parameters) && length(gradient) != length(parameters)) {
    gradient[] <- NA_real_
  }
  list(gradient = gradient, active = active)
}

.check_tam_structure <- function(dat, parameter_map = list()) {
  out <- data.frame(check = character(), status = character(), detail = character())
  designs <- c(
    q_modmat = "index", sd_index_modmat = "index",
    sd_catch_modmat = "catch", N_modmat = "population", F_modmat = "F_data", M_modmat = "population"
  )
  parameters <- c(
    q_modmat = if (identical(dat$index_settings$q_link, "logit")) "logit_q" else "log_q",
    sd_index_modmat = "log_sd_index", sd_catch_modmat = "log_sd_catch",
    N_modmat = "mu_n", F_modmat = "log_mu_f", M_modmat = "mu_m"
  )
  for (nm in names(designs)) {
    x <- dat[[nm]]
    d <- if (designs[[nm]] == "population") dat$pop_data else if (designs[[nm]] == "F_data") dat$F_data else dat$obs[[designs[[nm]]]]
    if (!is.null(d) && designs[[nm]] == "population") d$is_proj <- dat$is_proj[match(d$year, dat$years)]
    if (!is.matrix(x) || is.null(d)) next
    mapped <- parameter_map[[parameters[[nm]]]]
    if (!is.null(mapped)) x <- x[, !is.na(mapped), drop = FALSE]
    historical <- if (is.null(d$is_proj)) rep(TRUE, nrow(d)) else !d$is_proj
    if (nm == "q_modmat" && !is.null(dat$obs_map)) {
      historical <- historical & dat$is_observed[dat$obs_map$type == "index"]
    } else if (nm %in% c("sd_index_modmat", "sd_catch_modmat") && !is.null(dat$obs_map)) {
      historical <- historical & .obs_dispersion_support(dat, designs[[nm]])
    } else if (nm %in% c("q_modmat", "sd_index_modmat", "sd_catch_modmat")) {
      historical <- historical & is.finite(d$obs) & d$obs > 0
    }
    if (nm == "F_modmat") historical <- historical & .f_state_rows(dat)
    if (nm == "N_modmat") historical <- historical & .n_state_rows(dat)
    x <- x[historical, , drop = FALSE]
    if (nm == "q_modmat" && !is.null(dat$q_mono_modmat)) {
      x <- cbind(x, dat$q_mono_modmat[historical, , drop = FALSE])
    }
    if (ncol(x) && ((nm == "F_modmat" && dat$F_settings$process %in% c("rw", "cor_rw")) ||
                    (nm == "N_modmat" && .process_type(dat$N_settings$process) == "rw"))) {
      x <- .rw_mean_increments(x, d$year[historical])
    }
    assessable <- nrow(x) > 0L && all(is.finite(x))
    rank <- if (!ncol(x)) {
      0L
    } else if (assessable) {
      scale <- sqrt(colSums(x^2))
      scale[scale == 0] <- 1
      qr(sweep(x, 2, scale, "/"))$rank
    } else {
      NA_integer_
    }
    out <- rbind(out, data.frame(
      check = nm,
      status = if (!assessable) "not_assessed" else if (rank == ncol(x)) "pass" else "fail",
      detail = if (!assessable) {
        "No finite informative design available."
      } else {
        sprintf("Rank %d of %d fitted columns.", rank, ncol(x))
      }
    ))
  }
  out
}

.check_tam_residuals <- function(obs_pred) {
  out <- data.frame(
    type = character(), survey = character(), fleet = character(), age = numeric(),
    n = integer(), mean = numeric(), sd = numeric(),
    max_abs = numeric(), lag1 = numeric()
  )
  for (type in c("catch", "index")) {
    d <- obs_pred[[type]]
    if (is.null(d) || !all(c("std_res", "year", "age") %in% names(d))) next
    historical <- if (is.null(d$is_proj)) rep(TRUE, nrow(d)) else !d$is_proj
    observed <- if (!is.null(d$is_observed)) d$is_observed %in% TRUE else if (is.null(d$obs)) {
      rep(TRUE, nrow(d))
    } else is.finite(d$obs) & d$obs > 0
    d <- d[historical & observed & is.finite(d$std_res), , drop = FALSE]
    if (!nrow(d)) next
    if (is.null(d$survey)) d$survey <- ""
    if (is.null(d$fleet)) d$fleet <- ""
    groups <- split(d, interaction(d$survey, d$fleet, d$age, drop = TRUE))
    for (z in groups) {
      z <- z[order(z$year), , drop = FALSE]
      adjacent <- which(diff(z$year) == 1L)
      lag1 <- if (length(adjacent) >= 5L &&
        stats::sd(z$std_res[adjacent]) > 0 &&
        stats::sd(z$std_res[adjacent + 1L]) > 0) {
        stats::cor(z$std_res[adjacent], z$std_res[adjacent + 1L])
      } else {
        NA_real_
      }
      out <- rbind(out, data.frame(
        type = type, survey = as.character(z$survey[1]), fleet = as.character(z$fleet[1]),
        age = z$age[1], n = nrow(z), mean = mean(z$std_res), sd = stats::sd(z$std_res),
        max_abs = max(abs(z$std_res)), lag1 = lag1
      ))
    }
  }
  out
}

.check_tam_data_summary <- function(dat) {
  out <- data.frame(
    type = character(), survey = character(), fleet = character(), observed = integer(),
    zero = integer(), missing = integer(),
    years = integer()
  )
  for (type in c("catch", "index")) {
    d <- dat$obs[[type]]
    if (is.null(d) || !all(c("obs", "year") %in% names(d))) next
    if (!is.null(d$is_proj)) d <- d[!d$is_proj, , drop = FALSE]
    if (is.null(d$survey)) d$survey <- ""
    if (is.null(d$fleet)) d$fleet <- ""
    for (z in split(d, interaction(d$survey, d$fleet, drop = TRUE))) {
      observed <- is.finite(z$obs) & z$obs > 0
      out <- rbind(out, data.frame(
        type = type, survey = as.character(z$survey[1]), fleet = as.character(z$fleet[1]),
        observed = sum(observed), zero = sum(z$obs == 0, na.rm = TRUE),
        missing = sum(is.na(z$obs)),
        years = length(unique(z$year[observed]))
      ))
    }
  }
  out
}

.q_process_advisories <- function(dat) {
  out <- data.frame(issue = character(), detail = character())
  if (!length(dat$q_terms)) {
    return(out)
  }
  d <- dat$obs$index
  if (!is.data.frame(d)) {
    return(out)
  }
  observed <- if (is.null(dat$obs_map)) !d$is_proj & is.finite(d$obs) & d$obs > 0 else
    dat$is_observed[dat$obs_map$type == "index"]
  for (term in dat$q_terms) {
    if (.is_selectivity_curve(term) || term$type == "smooth") next
    if (!is.null(term$sd_parameter) || !is.null(term$phi_parameter)) {
      for (group in term$groups) {
        rows <- group$rows[observed[group$rows] & term$multiplier[group$rows] != 0]
        levels <- length(unique(d[[term$variable]][rows]))
        if (levels < 5L) {
          out <- rbind(out, data.frame(
            issue = "q_effect_support",
            detail = paste0(
              term$id, ", group ", group$group, ": ", length(rows),
              " observations cover only ", levels, " effect levels. This group's effect has limited observed support; inspect its uncertainty or consider a simpler grouping/formula or an externally supported SD."
            )
          ))
        }
      }
    }
    independent <- term$type == "iid" || (term$type == "ar1" && identical(term$phi, 0))
    if (!independent || is.null(term$sd_parameter) ||
      !identical(dat$index_settings$q_link, "logit")) {
      next
    }
    z <- .q_term_design(term, nrow(d))[observed, , drop = FALSE]
    z <- z[, colSums(abs(z)) > 0, drop = FALSE]
    s <- dat$sd_index_modmat[observed, , drop = FALSE]
    active <- rowSums(abs(z)) > 0
    if (ncol(z) && all(colSums(z != 0) == 1L) && ncol(s) &&
      any(s[active, , drop = FALSE] != 0)) {
      out <- rbind(out, data.frame(
        issue = "q_variance_separation",
        detail = paste0(term$id, ": each effect level has only one informative observation, and observation SD is also estimated. The logit link does not guarantee that these sources of variation can be separated. Use replicated levels, simplify the effect or supply one SD.")
      ))
    }
  }
  out
}

.formula_uncertainty_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  sdr <- fit[["sdrep"]]
  if (!length(.formula_terms(fit$dat)) || !is.list(sdr) || !isTRUE(sdr$pdHess)) {
    return(out)
  }
  p <- sdr$par.fixed
  covariance <- sdr$cov.fixed
  if (!is.matrix(covariance) || nrow(covariance) != length(p)) {
    return(out)
  }
  variance <- diag(covariance)
  variance[!is.finite(variance) | variance < 0] <- NA_real_
  half_width <- stats::qnorm(.975) * sqrt(variance)
  wide_sd <- character()
  for (component in c("q", "F", "M", "sd_catch", "sd_index")) {
    terms <- fit$dat[[paste0(component, "_terms")]]
    if (!length(terms)) next
    M_slopes <- component == "M" && .M_ar1_random_slope(fit$dat)
    sd_names <- c(
      unlist(lapply(terms, `[[`, "sd_parameter")),
      if (component %in% c("F", "M") &&
        (identical(fit$dat[[paste0(component, "_settings")]]$process, "iid") || M_slopes)) {
        paste0("log_sd_", tolower(component))
      }
    )
    for (term in terms) {
      i <- match(term$phi_parameter, names(p))
      if (!length(i) || is.na(i) || !is.finite(half_width[i]) || !is.finite(p[i])) next
      width <- diff(stats::plogis(p[i] + c(-1, 1) * half_width[i]))
      if (width > .5) {
        out <- rbind(out, data.frame(
          issue = "formula_AR1_uncertainty",
          detail = paste0(
            term$id, ": the 95% AR1 correlation interval spans more than 0.5. ",
            "Persistence is weakly estimated; compare with IID/RW effects or a scientifically supported fixed phi before interpreting it."
          )
        ))
      }
    }
    if (M_slopes) {
      indices <- which(names(p) %in% c("logit_rho_m", "logit_phi_m"))
      axes <- ifelse(names(p)[indices] == "logit_rho_m", "age-block", "year")
      for (j in seq_along(indices)) {
        i <- indices[j]
        if (!is.finite(half_width[i]) || !is.finite(p[i])) next
        width <- diff(stats::plogis(p[i] + c(-1, 1) * half_width[i]))
        if (width > .5) out <- rbind(out, data.frame(
          issue = "formula_AR1_uncertainty", detail = paste0(
            "M residual ", axes[j], ": the 95% AR1 correlation interval spans more than 0.5. ",
            "Persistence is weakly estimated; compare a simpler M model before interpreting it.")))
      }
    }
    i <- match(sd_names, names(p))
    i <- i[!is.na(i)]
    wide <- is.finite(half_width[i]) & is.finite(p[i]) & 2 * half_width[i] > log(10)
    wide_sd <- c(wide_sd, names(p)[i[wide]])
  }
  if (length(wide_sd)) {
    out <- rbind(out, data.frame(
      issue = "formula_SD_uncertainty",
      detail = paste0(
        "95% intervals span more than tenfold for ", paste(unique(wide_sd), collapse = ", "),
        ". These variance components are weakly estimated; compare simpler formulas or use externally supported process SDs."
      )
    ))
  }
  for (term in Filter(.is_selectivity_curve, c(fit$dat$q_terms, fit$dat$F_terms))) {
    is_F <- startsWith(term$id, "F_")
    d <- if (is_F) .mean_formula_data(fit$dat, "F") else fit$dat$obs$index
    locations <- unlist(term[c("a50_parameter", "a50_up_parameter", "a50_down_parameter", "peak_parameter")],
      use.names = FALSE)
    for (location in locations) {
    indices <- which(names(p) == location)
    if (length(indices) != length(term$groups)) next
    for (g in seq_along(term$groups)) {
      group <- term$groups[[g]]
      rows <- group$rows[!d$is_proj[group$rows] & is.finite(d$obs[group$rows]) & d$obs[group$rows] > 0]
      if (!length(rows)) next
      support <- range(d[[term$variable]][rows])
      i <- indices[g]
      if (is.finite(p[i]) && is.finite(half_width[i]) &&
        (p[i] < support[1] || p[i] > support[2]) && 2 * half_width[i] > diff(support)) {
        out <- rbind(out, data.frame(
          issue = if (term$type == "logistic") "logistic_support" else "selectivity_support",
          detail = paste0(
            term$id, ", group ", group$group,
            ": the fitted ", if (term$type == "normal") "peak" else "midpoint",
            " lies outside the observed range (", paste(support, collapse = " to "),
            "), and its 95% interval is wider than that range. The data may not distinguish the baseline ",
            if (is_F) "F" else "catchability",
            " from the age/size curve. Consider a simpler curve or observations covering more of its shape."
          )
        ))
      }
    }
    }
  }
  out
}

.check_tam_advisories <- function(fit, active, residuals, data) {
  out <- rbind(
    .mean_process_advisories(fit$dat), .q_process_advisories(fit$dat),
    .sd_process_advisories(fit$dat),
    .rec_process_advisories(fit$dat), .rec_fit_advisories(fit), .density_advisories(fit),
    .formula_uncertainty_advisories(fit), .age_correlation_advisories(fit), .q_power_advisories(fit),
    .process_sd_advisories(fit$dat), .process_sd_fit_advisories(fit),
    .smooth_design_advisories(fit$dat), .smooth_fit_advisories(fit),
    .y50_advisories(fit), .tweedie_advisories(fit)
  )
  add <- function(issue, detail) {
    out <<- rbind(out, data.frame(issue = issue, detail = detail))
  }
  if (any(active)) {
    add("active_bounds", paste(
      sum(active),
      "parameter(s) at a bound; symmetric uncertainty intervals may be inappropriate."
    ))
  }
  sdr <- fit[["sdrep"]]
  p <- if (is.list(sdr)) sdr$par.fixed else NULL
  if (!is.null(p)) {
    small_sd <- startsWith(names(p), "log_sd_") & exp(p) < 1e-6
    high_phi <- startsWith(names(p), "logit_phi_") & stats::plogis(p) > .98
    if (any(small_sd)) add("small_process_sd", "One or more SD estimates are below 1e-6; examine support for those variance components.")
    if (any(high_phi)) add("high_process_correlation", "One or more AR1 correlations exceed 0.98; examine the mean and temporal process together.")
  }
  covariance <- if (is.list(sdr)) sdr$cov.fixed else NULL
  if (is.matrix(covariance) && all(is.finite(covariance)) &&
    all(diag(covariance) > 0) && nrow(covariance) > 1L) {
    correlation <- stats::cov2cor(covariance)
    pairs <- which(upper.tri(correlation) & abs(correlation) > .95, arr.ind = TRUE)
    if (nrow(pairs)) {
      add("parameter_correlation", paste(
        nrow(pairs),
        "fixed-parameter pair(s) have absolute correlation above 0.95; inspect detailed checks."
      ))
    }
  }
  if (identical(fit$dat$index_settings$q_link, "logit") &&
    any(fit$obs_pred$index$q > 1 - 1e-6, na.rm = TRUE)) {
    add("q_boundary", "Some q estimates are within 1e-6 of one; inspect their uncertainty and information at those ages.")
  }
  if (nrow(data) && any(data$years < 5L)) {
    add("sparse_series", "Some observation series have fewer than five observed years.")
  }
  if (isTRUE(fit$dat$N_settings$init %in% c("mono", "capped")) &&
    any(.tam_parameter_summary(fit, "Estimate")$d_n0 < 1e-6)) {
    add("initial_abundance_boundary", "Some initial-abundance decrements are at zero. Wald intervals use local curvature and may be unreliable at this constraint boundary.")
  }
  supported <- residuals$n >= 10L
  if (any(supported & abs(residuals$mean) > .5)) {
    add("residual_location", "Some age/series groups have mean standardized residuals outside -0.5 to 0.5.")
  }
  if (any(supported & (residuals$sd < .5 | residuals$sd > 1.5), na.rm = TRUE)) {
    add("residual_spread", "Some age/series groups have standardized residual SDs outside 0.5 to 1.5; fitted-state shrinkage also affects spread.")
  }
  if (any(residuals$max_abs > 3)) add("residual_outliers", "Some standardized residuals exceed three SDs in absolute value.")
  if (any(abs(residuals$lag1) > .5, na.rm = TRUE)) {
    add("residual_correlation", "Some age/series groups have absolute adjacent-year residual correlation above 0.5.")
  }
  out
}

.check_tam_curvature <- function(covariance, labels) {
  if (!is.matrix(covariance) || !nrow(covariance) || any(!is.finite(covariance))) {
    return(list(status = "not_assessed"))
  }
  eig <- eigen(covariance, symmetric = TRUE)
  if (any(eig$values <= 0)) {
    return(list(status = "fail", covariance_eigenvalues = eig$values))
  }
  if (is.null(labels)) labels <- paste0("parameter_", seq_len(nrow(covariance)))
  labels <- make.unique(labels)
  correlation <- stats::cov2cor(covariance)
  pairs <- which(upper.tri(correlation) & abs(correlation) > .95, arr.ind = TRUE)
  combinations <- data.frame(parameter = labels, loading = eig$vectors[, 1])
  combinations <- combinations[order(abs(combinations$loading), decreasing = TRUE), , drop = FALSE]
  list(
    status = "pass", hessian_condition = max(eig$values) / min(eig$values),
    hessian_eigenvalues = 1 / eig$values,
    weak_direction = utils::head(combinations, 5L),
    correlations = data.frame(
      parameter1 = labels[pairs[, 1]],
      parameter2 = labels[pairs[, 2]], correlation = correlation[pairs]
    )
  )
}


#' @rdname check_tam
#' @param x A `tam_check` or `tam_checks` object.
#' @export
print.tam_check <- function(x, ...) {
  inform <- function(text, symbol = "i") {
    cli::cli_inform(stats::setNames("{text}", symbol))
  }
  symbol <- function(check) {
    status <- x$numerical$status[x$numerical$check == check]
    if (length(status) != 1L || is.na(status)) {
      return("i")
    }
    if (status == "pass") "v" else if (status == "fail") "x" else "i"
  }

  inform(
    paste("Numerical convergence:", if (x$is_converged) "passed" else "not passed"),
    if (x$is_converged) "v" else "x"
  )
  inform(
    paste0(
      "Optimizer: ", if (is.null(x$optimizer_code)) "unavailable" else x$optimizer_code,
      if (!is.null(x$optimizer_message)) paste0(" (", x$optimizer_message, ")")
    ),
    symbol("optimizer")
  )
  inform(
    sprintf(
      "Max |gradient|: %s adjusted; %s raw (tolerance %s)",
      signif(x$max_gradient, 3), signif(x$raw_max_gradient, 3), x$grad_tol
    ),
    symbol("gradient")
  )
  inform(
    paste("Positive-definite Hessian:", if (is.null(x$pd_hessian)) "not assessed" else if (isTRUE(x$pd_hessian)) "yes" else "no"),
    symbol("hessian")
  )
  inform(
    paste("Model structure:", switch(x$structural_status,
      no_known_issues = "no redundant model terms detected",
      issues = "issues detected",
      not_assessed = "not assessed"
    )),
    if (x$structural_status == "no_known_issues") "v" else if (x$structural_status == "issues") "x" else "i"
  )

  failures <- x$numerical[
    x$numerical$status != "pass" &
      !x$numerical$check %in% c("objective", "optimizer", "gradient", "hessian"), ,
    drop = FALSE
  ]
  for (i in seq_len(nrow(failures))) {
    inform(
      failures$detail[i],
      if (failures$status[i] == "fail") "x" else "i"
    )
  }
  for (detail in x$structural$detail[x$structural$status == "fail"]) inform(detail, "x")

  cat(sprintf("\nAdvisory findings (%d):\n", nrow(x$advisories)))
  if (nrow(x$advisories) == 0L) {
    cat("None.\n")
  } else {
    for (detail in x$advisories$detail) inform(detail)
  }

  invisible(x)
}

#' @rdname check_tam
#' @export
print.tam_checks <- function(x, ...) {
  for (name in names(x)) {
    cli::cli_h1("{name}")
    print(x[[name]], ...)
  }
  invisible(x)
}
