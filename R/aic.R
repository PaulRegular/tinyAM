#' Compare fitted models using information criteria
#'
#' Compare models fitted to the same catch, survey and covariate observations.
#' Smaller values indicate a better balance between fit and model complexity.
#' Marginal AIC assesses the model after integrating over its random effects.
#' Conditional AIC (cAIC) assesses new observations sharing the fitted population
#' and other random effects. Neither replaces hindcast evaluation of forecasting
#' skill.
#' A declared latent covariate contributes its measurements even in a model
#' without a covariate effect. Compare effects on the same measurement scale
#' and with the same supplied measurement SDs. Each annual measurement counts
#' once, irrespective of how many input rows carry it.
#'
#' @param object A fitted [fit_tam()] model.
#' @param ... Additional `tam_fit` models. For `logLik()`, currently unused.
#' @param k Penalty per parameter for marginal AIC; the usual AIC uses `2`.
#' @param details Return a table including conditional log-likelihood, parameter
#'   counts and effective degrees of freedom (EDF)?
#'
#' @details
#' **Likelihood scale.** Lognormal densities are evaluated on log observations
#' without a natural-scale Jacobian. Gamma and generalized gamma densities
#' use the same log-observation scale. Delta and Tweedie likelihoods include
#' the probability of zero and evaluate the positive component on log
#' observations. Both criteria can compare different families when they use
#' the same included catch and survey records, values, sampling times and units. A positive-only
#' fit that omits recorded zeros uses different observations from a delta or
#' Tweedie fit that includes them. Use [fit_hindcast()] to compare predictions
#' on common held-out observations in that case.
#'
#' **Marginal AIC.** `logLik()` returns the optimized Laplace approximation to
#' the marginal log-likelihood. Its `df` counts all estimated outer parameters,
#' including process SDs and correlations, after parameter maps are applied.
#' Integrated latent states are not included in that count.
#'
#' **Conditional AIC.** Equation 6 of Zheng, Cadigan and Thorson (2026) gives
#' \deqn{\mathrm{cAIC}=-2\ell_c+2p_c+2q-2\mathrm{tr}(H_j^{-1}H_r).}
#' Here \eqn{\ell_c} is the observation log-likelihood at the fitted conditional
#' mode, \eqn{q} is the number of integrated random coordinates, and \eqn{H_j}
#' and \eqn{H_r} are random-coordinate Hessians of the joint and process/prior
#' negative log-likelihoods. RTMB supplies derivatives; sparse Cholesky solves
#' calculate the trace without forming a dense inverse.
#'
#' `edf_fixed` is \eqn{p_c}, the number of estimated outer parameters entering
#' the conditional observation likelihood, identified using structural
#' dependencies of observation predictions, dispersion, correlation, and
#' family-specific parameters such as detection scale, shape, and power.
#' Process-only parameters count toward `n_fixed` but are excluded from
#' `edf_fixed`. The supplementary Gaussian
#' example similarly excludes a prior-only parameter. This differs from the
#' all-outer-parameter convention currently used by sdmTMB and WHAM.
#' Counting follows tinyAM's fitted coordinates. Reparameterizations that move
#' variance parameters into observation predictions can change this approximation.
#'
#' `edf_random` equals \eqn{q-\mathrm{tr}(H_j^{-1}H_r)} and `EDF` equals
#' `edf_fixed + edf_random`. Random EDF is partitioned by fitted coordinates:
#' recruitment (`log_r`), N (`log_n` and `eta_n_proj`), F (`log_f`), M (`log_m`),
#' and other coordinates, including latent initial abundance, Gaussian formula
#' effects, penalized smooth coefficients and measured-covariate states.
#' These contributions sum to `edf_random`. Their allocation depends on the
#' parameterization; they are accounting contributions rather than independent
#' measures of support. Unusual contributions are warned about, not truncated.
#'
#' **Limitations.** Intrinsic F/M/N random walks and latent initial abundance
#' have unpenalized directions. Criteria are returned with warnings: marginal
#' likelihood normalization is arbitrary, and comparisons between different
#' unpenalized structures are particularly uncertain. Recruitment and formula
#' random walks anchored at a fixed starting value are not intrinsically
#' improper. Equation 6 assumes jointly Gaussian random effects; nonlinear
#' stock-recruit, density-dependent mortality and active cohort-survival constructions can violate this
#' assumption despite Gaussian innovations. Their cAIC is an exploratory local
#' approximation. Parameter boundaries and poor numerical convergence also
#' limit the usual approximations. A singular or indefinite joint random
#' Hessian prevents cAIC calculation; a singular process Hessian alone does not.
#'
#' @return `logLik()` returns a `logLik` object with `df` and `nobs` attributes.
#'   `AIC()` returns a number for one fit, or a standard `df`/`AIC` table for
#'   multiple fits. `cAIC()` returns a number for one fit, or a table sorted by
#'   increasing cAIC with `EDF`, `cAIC` and `delta`. With `details = TRUE`, it
#'   also includes conditional `logLik`, `n_fixed`, `n_random`, `edf_fixed`,
#'   `edf_rec`, `edf_N`, `edf_F`, `edf_M`, `edf_other` and `edf_random`.
#'   Single-model detailed output has `delta = 0`.
#'
#' @references
#' Zheng, N., Cadigan, N. G. and Thorson, J. T. (2026).
#' A unifying theory for the evaluation of conditional Akaike information for
#' mixed-effects models. *Journal of Statistical Computation and Simulation*.
#' \doi{10.1080/00949655.2026.2736799}. Equation 6 and supplementary R/TMB code.
#'
#' @seealso [check_tam()], [fit_hindcast()]
#'
#' @examples
#' \dontrun{
#' fit <- fit_tam(cod_obs, years = 1983:2024, ages = 2:14)
#' alternative <- update(fit, F_settings = list(process = "ar1", mu_form = ~1))
#' AIC(fit, alternative)
#' cAIC(fit, alternative)
#' cAIC(fit, details = TRUE)
#' }
#' @name information_criteria
NULL

.aic_validate_fit <- function(object) {
  if (!inherits(object, "tam_fit") || !is.list(object$opt) ||
      length(object$opt$objective) != 1L || !is.finite(object$opt$objective)) {
    cli::cli_abort("Information criteria require a fitted {.cls tam_fit} with a finite optimized likelihood.")
  }
  invisible(TRUE)
}

.has_unpenalized_states <- function(dat) {
  intrinsic <- vapply(c("N", "F", "M"), function(x) {
    dat[[paste0(x, "_settings")]]$process %in% c("rw", "cor_rw")
  }, logical(1))
  any(intrinsic) || identical(dat$N_settings$init, "latent") ||
    identical(dat$R_settings$init, "latent")
}

.aic_warnings <- function(object, conditional = FALSE) {
  dat <- object$dat
  if (.has_unpenalized_states(dat)) {
    cli::cli_warn(c("Information criterion uses an improper process distribution.",
      "i" = "Unpenalized process levels or latent initial abundances make marginal normalization arbitrary; cAIC is exploratory. Comparisons across different unpenalized structures are uncertain."
    ))
  }
  if (conditional && (!is.null(dat$rec$curve) || dat$N_settings$process != "off" ||
      length(.mortality_density_terms(dat)) > 0L)) {
    cli::cli_warn(c("cAIC is exploratory for this nonlinear latent-state distribution.",
      "i" = "Gaussian process errors do not guarantee the jointly Gaussian random effects assumed by Equation 6."
    ))
  }
  if (!isTRUE(object$is_converged)) {
    cli::cli_warn("Information criterion is based on a fit that has not passed numerical convergence checks; inspect {.code check_tam(fit)}.")
  }
  lower <- object$bounds$lower
  upper <- object$bounds$upper
  if (length(lower) && any(object$opt$par <= lower + 1e-7 | object$opt$par >= upper - 1e-7)) {
    cli::cli_warn("Estimated parameters are on a bound; ordinary information-criterion penalties are approximate.")
  }
}

.aic_observations <- function(object) {
  dat <- object$dat
  cols <- c("type", "survey", "fleet", "year", "age", "samp_time", "unit")
  d <- dat$obs_map[dat$is_observed, intersect(cols, names(dat$obs_map)), drop = FALSE]
  for (nm in setdiff(cols, names(d))) d[[nm]] <- NA_character_
  d <- d[, cols, drop = FALSE]
  d[] <- lapply(d, as.character)
  d$observed <- as.numeric(dat$obs_values[dat$is_observed])
  d <- d[do.call(order, c(unname(d[cols]), list(na.last = TRUE))), , drop = FALSE]
  rownames(d) <- NULL
  d
}

.aic_covariates <- function(dat) {
  pieces <- lapply(sort(names(dat$covariates)), function(name) {
    spec <- dat$covariates[[name]]
    take <- which(is.finite(spec$obs) & !dat$is_proj)
    data.frame(name = name, year = dat$years[take], observed = spec$obs[take],
      measurement_sd = spec$obs_sd[take], scale = spec$process_scale,
      row.names = NULL)
  })
  do.call(rbind, pieces)
}

.aic_models <- function(object, dots, labels) {
  models <- c(list(object), dots)
  if (any(!vapply(models, inherits, logical(1), "tam_fit"))) {
    cli::cli_abort("All models must be fitted {.cls tam_fit} objects.")
  }
  lapply(models, .aic_validate_fit)
  reference <- .aic_observations(object)
  covariates <- .aic_covariates(object$dat)
  for (model in models[-1L]) {
    if (!identical(reference, .aic_observations(model))) {
      cli::cli_abort("Models must use the same included catch and survey observations, including their identities, values, sampling times, and units.")
    }
    if (!identical(covariates, .aic_covariates(model$dat))) {
      cli::cli_abort("Models must use the same annual covariate measurements, years, measurement scales and supplied SDs. Retain covariate_settings in the null model.")
    }
  }
  names(models) <- make.unique(labels)
  models
}

#' @rdname information_criteria
#' @export
logLik.tam_fit <- function(object, ...) {
  .aic_validate_fit(object)
  .aic_warnings(object)
  structure(-as.numeric(object$opt$objective), df = length(object$opt$par),
    nobs = sum(object$dat$is_observed) +
      sum(vapply(object$dat$covariates, function(s) sum(is.finite(s$obs) & !object$dat$is_proj), integer(1))),
    class = "logLik")
}

#' @rdname information_criteria
#' @export
AIC.tam_fit <- function(object, ..., k = 2) {
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k)) cli::cli_abort("{.arg k} must be one finite number.")
  expressions <- as.list(substitute(list(object, ...)))[-1L]
  models <- .aic_models(object, list(...), vapply(expressions, function(x) paste(deparse(x), collapse = ""), character(1)))
  ll <- lapply(models, stats::logLik)
  result <- data.frame(df = vapply(ll, attr, numeric(1), "df"),
    AIC = vapply(ll, function(x) -2 * as.numeric(x) + k * attr(x, "df"), numeric(1)),
    row.names = names(models))
  if (length(models) == 1L) result$AIC else result
}

# Solve in column batches so memory does not grow as a dense q-by-q inverse.
# This covers the entire prior pattern, including entries outside the joint
# Hessian's stored sparsity pattern.
.aic_trace <- function(joint, prior) {
  n <- nrow(joint)
  if (!n) return(numeric())
  if (!identical(dim(joint), dim(prior)) ||
      any(!is.finite(joint@x)) || any(!is.finite(prior@x))) {
    cli::cli_abort("cAIC requires finite, aligned joint and process Hessians.")
  }
  tryCatch({
    factor <- Matrix::Cholesky(joint, LDL = FALSE)
    pivots <- Matrix::diag(Matrix::expand(factor)$L)
    if (min(pivots) < 1e-6 * max(pivots)) {
      cli::cli_warn("Joint-Hessian Cholesky pivots differ greatly; cAIC may be numerically sensitive. Inspect poorly supported random effects.")
    }
    contribution <- numeric(n)
    for (start in seq.int(1L, n, by = 64L)) {
      cols <- seq.int(start, min(n, start + 63L))
      solution <- Matrix::solve(factor, prior[, cols, drop = FALSE], system = "A")
      contribution[cols] <- solution[cbind(cols, seq_along(cols))]
    }
    if (any(!is.finite(contribution))) cli::cli_abort("cAIC sparse solves produced non-finite values.")
    contribution
  }, error = function(e) {
    cli::cli_abort(c("Cannot calculate cAIC: the joint random-effect Hessian must be positive definite and numerically usable.",
      "i" = "Inspect check_tam(fit), poorly supported effects and unidentifiable states.",
      "x" = conditionMessage(e)))
  })
}


.aic_conditional_count <- function(object, component, random) {
  dat <- object$dat
  dat$.likelihood_component <- "design"
  parameters <- component$env$parList(par = object$parameter_values)
  design_object <- RTMB::MakeADFun(function(p) {
    aic_predictors <- nll_fun(p, dat)
    RTMB::ADREPORT(aic_predictors)
    0
  }, parameters, map = object$parameter_map, ADreport = TRUE, silent = TRUE)
  tape <- RTMB::GetTape(design_object)
  design <- methods::as(tape$jacfun(sparse = TRUE)(object$parameter_values), "CsparseMatrix")
  # Stored entries include structural dependencies whose derivatives are zero
  # at this particular mode. Never test the numerical values to count them.
  dependencies <- which(diff(design@p) > 0L)
  sum(!random[dependencies])
}

.caic_fit <- function(object) {
  .aic_warnings(object, conditional = TRUE)
  mode <- object$parameter_values
  random <- object$obj$env$lrandom()
  if (length(mode) != length(random) || any(!is.finite(mode))) {
    cli::cli_abort("Stored fitted parameters are unavailable or inconsistent. Refit the model before calculating cAIC.")
  }
  process <- .fitted_objective(object, "process")
  observation <- .fitted_objective(object, "observation")
  if (!isTRUE(all.equal(process$env$last.par, mode, check.attributes = FALSE)) ||
      !identical(names(process$env$last.par), names(mode))) {
    cli::cli_abort("Mapped parameter ordering differs from the fitted objective; cAIC cannot align the random effects.")
  }
  if (any(random)) {
    # Serialized RTMB fits can have stale derivative pointers. Rebuild the
    # joint objective at the fitted mode, as for its separate components.
    joint <- .fitted_objective(object)
    joint_hessian <- joint$env$spHess(mode, random = TRUE)
    prior_hessian <- process$env$spHess(mode, random = TRUE)
    negative_edf <- .aic_trace(joint_hessian, prior_hessian)
  } else {
    negative_edf <- numeric()
  }
  categories <- c(log_r = "rec", log_n = "N", eta_n_proj = "N", log_f = "F", log_m = "M")
  group <- unname(categories[names(mode)[random]])
  group[is.na(group)] <- "other"
  edf <- vapply(c("rec", "N", "F", "M", "other"), function(x) {
    sum(1 - negative_edf[group == x])
  }, numeric(1))
  if (any(edf < -1e-6) || any(1 - negative_edf > 1 + 1e-6)) {
    cli::cli_warn("cAIC has unusual random-effect EDF contributions; inspect model curvature and applicability. Contributions have not been truncated.")
  }
  fixed <- .aic_conditional_count(object, process, random)
  ll <- -as.numeric(observation$env$f(mode))
  result <- data.frame(logLik = ll, n_fixed = length(object$opt$par), n_random = sum(random),
    edf_fixed = fixed, edf_rec = edf["rec"], edf_N = edf["N"], edf_F = edf["F"],
    edf_M = edf["M"], edf_other = edf["other"], edf_random = sum(edf),
    EDF = fixed + sum(edf), row.names = NULL)
  result$cAIC <- -2 * ll + 2 * result$EDF
  if (any(!is.finite(unlist(result)))) cli::cli_abort("cAIC calculation produced non-finite likelihood or EDF values.")
  result
}

#' @rdname information_criteria
#' @export
cAIC <- function(object, ..., details = FALSE) {
  if (!is.logical(details) || length(details) != 1L || is.na(details)) cli::cli_abort("{.arg details} must be TRUE or FALSE.")
  expressions <- as.list(substitute(list(object, ...)))[-1L]
  models <- .aic_models(object, list(...),
    vapply(expressions, function(x) paste(deparse(x), collapse = ""), character(1)))
  results <- do.call(rbind, lapply(models, .caic_fit))
  results$delta <- results$cAIC - min(results$cAIC)
  results <- results[order(results$cAIC), , drop = FALSE]
  if (details) return(results)
  if (length(models) == 1L) return(results$cAIC)
  results[, c("EDF", "cAIC", "delta"), drop = FALSE]
}

.dashboard_criteria_fit <- function(fit, model, observations) {
  fixed <- fit$opt$par
  mode <- fit$parameter_values
  # The stored joint mode contains active outer and random coordinates.
  random <- if (is.numeric(mode) && is.numeric(fixed) && length(mode) >= length(fixed) &&
    all(is.finite(mode)) && all(is.finite(fixed))) length(mode) - length(fixed) else NA_integer_
  row <- data.frame(model = model, observations = observations,
    marginal_nll = NA_real_, conditional_nll = NA_real_,
    fixed = length(fixed), random = random, edf = NA_real_,
    AIC = NA_real_, cAIC = NA_real_)
  if (!isTRUE(fit$is_converged)) {
    return(list(row = row, notes = "Numerical convergence checks did not pass. Information criteria are unavailable."))
  }

  notes <- character()
  collect <- function(expr, criterion) {
    tryCatch(withCallingHandlers(expr, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      notes <<- c(notes, paste(criterion, "unavailable.", conditionMessage(e)))
      NULL
    })
  }
  marginal <- collect(stats::logLik(fit), "AIC")
  if (!is.null(marginal)) {
    row$marginal_nll <- -as.numeric(marginal)
    row$AIC <- 2 * (row$marginal_nll + attr(marginal, "df"))
  }
  conditional <- collect(cAIC(fit, details = TRUE), "cAIC")
  if (!is.null(conditional)) {
    row$conditional_nll <- -conditional$logLik
    row$random <- conditional$n_random
    row$edf <- conditional$EDF
    row$cAIC <- conditional$cAIC
  }
  list(row = row, notes = unique(notes))
}

.dashboard_information_criteria <- function(fits) {
  fitted <- vapply(fits, inherits, logical(1), "tam_fit")
  models <- fits[fitted]
  signatures <- lapply(models, function(fit) {
    list(observations = .aic_observations(fit), covariates = .aic_covariates(fit$dat))
  })
  group <- vapply(signatures, function(signature) {
    match(TRUE, vapply(signatures, identical, logical(1), signature))
  }, integer(1))
  groups <- split(names(models), group)
  comparable <- groups[lengths(groups) >= 2L]
  criteria <- lapply(comparable, function(labels) {
    comparisons <- lapply(labels, function(label) {
      signature <- signatures[[label]]
      n <- NROW(signature$observations) + NROW(signature$covariates)
      .dashboard_criteria_fit(models[[label]], label, n)
    })
    table <- do.call(rbind, lapply(comparisons, `[[`, "row"))
    scored <- is.finite(table$cAIC)
    table$delta_cAIC <- NA_real_
    if (sum(scored) >= 2L) table$delta_cAIC[scored] <- table$cAIC[scored] - min(table$cAIC[scored])
    list(table = table[order(table$cAIC, na.last = TRUE), , drop = FALSE],
      notes = stats::setNames(lapply(comparisons, `[[`, "notes"), labels))
  })
  list(groups = criteria, unmatched = unlist(groups[lengths(groups) == 1L], use.names = FALSE),
    references = names(fits)[!fitted])
}
