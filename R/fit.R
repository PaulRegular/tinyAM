#' Merge user-supplied starting values into parameter list
#'
#' @description
#' Internal helper that overlays user-provided starting values onto the default
#' parameter list from `make_par(dat)`. Only matching names are updated.
#'
#' @details
#' Scalars are replaced directly, vectors align by names (if present) or by
#' position, and matrices align by row/column names when available, otherwise
#' by shape. Non-matching elements remain unchanged. This allows reusing
#' estimated parameters from previous fits as starting values for new runs or
#' retros, ensuring consistent initialization without manual trimming.
#'
#' @param par0 Base parameter list (usually from `make_par(dat)`).
#' @param start List of user-supplied starting values with matching structure.
#'
#' @return A parameter list like `par0`, updated with matching values from
#'   `start`.
#'
#' @keywords internal
#' @noRd

.merge_start_par <- function(par0, start) {
  for (nm in intersect(names(par0), names(start))) {
    x0 <- par0[[nm]]
    xs <- start[[nm]]

    # Scalars
    if (is.numeric(x0) && length(dim(x0)) == 0 && length(x0) == 1L && is.null(names(x0))) {
      if (is.numeric(xs) && length(xs) == 1L) par0[[nm]] <- xs
      next
    }

    # Vectors with names
    if (is.null(dim(x0))) {
      if (!is.null(names(x0)) && !is.null(names(xs))) {
        ii <- intersect(names(x0), names(xs))
        x0[ii] <- xs[ii]
      } else if (length(xs) == length(x0)) {
        x0[] <- xs
      }
      par0[[nm]] <- x0
      next
    }

    # Matrices: align by dimnames when possible, else recycle shape if equal
    if (is.matrix(x0)) {
      rnm <- rownames(x0)
      cnm <- colnames(x0)
      if (!is.null(dimnames(x0)) && !is.null(dimnames(xs))) {
        rr <- intersect(rnm, rownames(xs))
        cc <- intersect(cnm, colnames(xs))
        if (length(rr) && length(cc)) x0[rr, cc] <- xs[rr, cc]
      } else if (all(dim(xs) == dim(x0))) {
        x0[, ] <- xs
      }
      par0[[nm]] <- x0
      next
    }
  }
  # A changed recruitment lag can move a year between fixed and random states.
  recruitment <- c(start$log_r_init, start$log_r)
  if (length(recruitment) && !is.null(names(recruitment))) {
    for (nm in c("log_r_init", "log_r")) {
      years <- intersect(names(par0[[nm]]), names(recruitment))
      if (length(years)) par0[[nm]][years] <- recruitment[years]
    }
  }
  par0
}

# Read the stored conditional mode without reevaluating or changing its objective.
.start_parameters <- function(start, dat) {
  if (inherits(start, "tam_fit")) {
    source <- start
    if (is.null(source$parameter_values) || is.null(source$obj)) {
      cli::cli_abort("Starting fit has no stored parameter estimates.")
    }
    start <- source$obj$env$parList(par = source$parameter_values)
    start$eta_n_proj <- NULL
    if (!is.null(start$log_n) && dat$N_settings$process != "off" &&
        any(dat$is_proj) && is.numeric(dat$proj_settings$catch)) {
      years <- intersect(source$dat$years[!source$dat$is_proj], dat$years[!dat$is_proj][-1L])
      start$log_n <- start$log_n[rownames(start$log_n) %in% as.character(years), , drop = FALSE]
    }
    for (name in intersect(names(source$dat$covariates), names(dat$covariates))) {
      old <- source$dat$covariates[[name]]
      new <- dat$covariates[[name]]
      if (old$process_scale != new$process_scale) {
        start[c(old$state_par, old$mean_par, old$sd_par, old$phi_par)] <- NULL
        terms <- unlist(source$dat$covariate_terms, recursive = FALSE, use.names = FALSE)
        affected <- vapply(terms, function(t) identical(t$name, name), logical(1))
        omitted <- vapply(terms[affected], `[[`, character(1), "label")
        start$beta_cov <- start$beta_cov[setdiff(names(start$beta_cov), omitted)]
      } else if (xor(old$process == "rw", new$process == "rw")) {
        # An initial RW level and a stationary long-run mean differ.
        start[[old$mean_par]] <- NULL
      }
    }
    for (type in c("catch", "index")) {
      parameter <- paste0("log_y50_", type)
      if (length(start[[parameter]])) {
        start[[parameter]] <- .y50_starts(start[[parameter]], source$dat, dat, type)
      }
      shape <- paste0("eta_gengamma_Q_", type)
      if (length(start[[shape]])) {
        start[[shape]] <- .gengamma_starts(start[[shape]], source$dat, dat, type)
      }
      power <- paste0("logit_tweedie_power_", type)
      if (length(start[[power]])) {
        start[[power]] <- .tweedie_starts(start[[power]], source$dat, dat, type)
      }
    }
    if (identical(source$dat$rec$type, "off") && !is.null(source$rep$R)) {
      years <- source$dat$rec$eligible
      start$log_r <- setNames(log(source$rep$R[years]), source$dat$years[years])
    }
    if (!identical(source$dat$index_settings$q_link, dat$index_settings$q_link)) {
      start <- start[!grepl("^(log_q|logit_q$|dq$|eta_q_|log_sd_q_|logit_phi_q_|q_a50_|q_peak_)", names(start))]
      cli::cli_inform("Catchability starts were omitted because q_link changed.")
    }
    if (!is.null(start$log_q_power)) {
      start$log_q_power <- .q_power_starts(start$log_q_power, source$dat, dat)
    }
    if (!is.null(start$log_f)) {
      if (dat$has_fleet || isTRUE(source$dat$has_fleet)) {
        old_states <- source$dat$F_states; new_states <- dat$F_states
        keep <- if (is.null(old_states) || is.null(new_states)) character() else intersect(old_states$key, new_states$key)
        start$log_f <- start$log_f[, keep, drop = FALSE]
      } else {
        old <- source$dat$F_settings$age_blocks
        new <- dat$F_settings$age_blocks
        groups <- intersect(colnames(start$log_f), levels(new))
        keep <- vapply(groups, function(g) identical(names(old)[as.character(old) == g], names(new)[as.character(new) == g]), logical(1))
        start$log_f <- start$log_f[, groups[keep], drop = FALSE]
      }
    }
    smooth_start <- .smooth_warm_starts(start, source$dat, dat)
    start <- smooth_start$parameters
    for (type in c("catch", "index")) {
      dispersion <- function(d) {
        x <- d$obs_map[d$obs_map$type == type, , drop = FALSE]
        kind <- if (is.null(x$family)) rep("lognormal", nrow(x)) else .positive_family(x$family)
        species <- .observation_series(x, type)
        vapply(split(kind, species), function(z) z[1L], character(1))
      }
      before <- dispersion(source$dat)
      after <- dispersion(dat)
      same <- intersect(names(before), names(after))
      if (any(before[same] != after[same])) {
        component <- paste0("sd_", type)
        terms <- source$dat[[paste0(component, "_terms")]]
        term_parameters <- unlist(lapply(terms, function(x) {
          unlist(x[c("parameter", "sd_parameter", "phi_parameter")], use.names = FALSE)
        }), use.names = FALSE)
        start[c(paste0("log_", component), term_parameters)] <- NULL
      }
    }
    for (component in c("N", "F", "M", "rec", "q", "sd_catch", "sd_index")) {
      is_sd <- startsWith(component, "sd_")
      if (is_sd) {
        terms <- c(source$dat[[paste0(component, "_terms")]], dat[[paste0(component, "_terms")]])
        if (!any(vapply(terms, function(term) term$type == "smooth", logical(1)))) next
      }
      name <- switch(component, N = "mu_n", M = "mu_m", rec = "rec_beta",
        .smooth_coefficient(dat, component))
      if (is.null(start[[name]])) next
      old <- if (component == "rec") source$dat$rec$matrix else source$dat[[paste0(component, "_modmat")]]
      smooth_component <- if (component == "rec") "R" else component
      if (smooth_component %in% names(smooth_start$designs)) old <- smooth_start$designs[[smooth_component]]
      new <- if (component == "rec") dat$rec$matrix else dat[[paste0(component, "_modmat")]]
      if (!is.matrix(new)) next
      if (component %in% c("F","q")) {
        old <- cbind(old,source$dat[[if(component == "F") "F_mono_modmat" else "q_mono_modmat"]])
        new <- cbind(new,dat[[if(component == "F") "F_mono_modmat" else "q_mono_modmat"]])
      }
      if (!is.matrix(new) || !ncol(new)) next
      formula_data <- function(dat) {
        switch(component, rec = dat$rec$data, F = dat$F_data, N = dat$pop_data, M = dat$pop_data,
          .smooth_component_data(dat, component))
      }
      before <- formula_data(source$dat)
      after <- formula_data(dat)
      key <- function(d) paste(d$year, d$age, if ("fleet" %in% names(d)) d$fleet else "",if("survey" %in% names(d)) d$survey else "")
      rows <- match(key(after), key(before))
      retained <- !is.na(rows) & !dat$is_proj[match(after$year, dat$years)]
      if (component == "rec") retained <- retained &
        after$year %in% dat$years[dat$rec$historical] &
        before$year[rows] %in% source$dat$years[source$dat$rec$historical]
      columns <- intersect(colnames(old), colnames(new))
      omitted <- setdiff(colnames(old), columns)
      component_formula <- function(dat) {
        if (is_sd) return(dat[[paste0(sub("^sd_", "", component), "_settings")]]$sd_form)
        if (component == "q") return(dat$index_settings$q_form)
        if (component == "rec") return(dat$R_settings$mu_form)
        dat[[paste0(component, "_settings")]]$mu_form
      }
      previous <- component_formula(source$dat)
      current <- component_formula(dat)
      same <- identical(deparse(previous),deparse(current)) && any(retained) &&
        isTRUE(all.equal(old[rows[retained], columns, drop = FALSE], new[retained, columns, drop = FALSE],
          check.attributes = FALSE)) && !any(old[rows[retained], omitted, drop = FALSE] != 0)
      if (!same) {
        start[[name]] <- NULL
        label <- switch(component, rec = "Recruitment mean", q = "Catchability mean",
          sd_catch = "Catch SD", sd_index = "Survey SD", paste(component, "mean"))
        cli::cli_inform("{label} starts were omitted because the formula basis changed.")
      }
    }
  }
  if (!is.list(start) || (length(start) && (is.null(names(start)) ||
    anyNA(names(start)) || any(!nzchar(names(start))) || anyDuplicated(names(start))))) {
    cli::cli_abort("{.arg start_par} must be a named parameter list or a {.cls tam_fit} object.")
  }
  start
}


#' Fit a Tiny Assessment Model (TAM)
#'
#' @description
#' Estimates abundance, recruitment, and mortality from catch numbers at age
#' and survey indices at age. Fitting historical catch totals, total survey
#' indices, age or length compositions, or totals and compositions jointly is
#' unsupported. See [as_tam_data()] for input preparation.
#'
#' Returns population trends, observation diagnostics, parameter estimates,
#' and uncertainty tables. Use `N_settings`, `F_settings`, and
#' `M_settings` to specify where unexplained biological variation is allowed.
#' See [prepare_tam()] for options and [tinyAM-model] for the model equations.
#'
#' @details
#' Builds data with [prepare_tam()] and initial parameters with [make_par()].
#' RTMB integrates random effects using the Laplace approximation; `nlminb`
#' optimizes the remaining fixed effects. [mono()] increments `dq` and `dmu_f` have a zero
#' lower bound, as do initial-abundance decrements `d_n0`. Their SEs remain on the increment scale, but symmetric Wald
#' intervals are only local approximations at a boundary.
#' Random-effect blocks include active population and measured-covariate states,
#' Gaussian formula effects and penalized smooth coefficients.
#' Initial abundance and recruitment boundaries are integrated
#' only when their respective `init` setting is `"latent"`; see [tinyAM-model]
#' and [recruitment_formulas]. [make_par()] describes the parameter layout.
#'
#' Parameters without likelihood support are removed or fixed: examples include
#' constant mean directions canceled by RW increments, RW SDs with no increments,
#' and annual persistence when only one historical process row is available.
#' The latent states retain
#' the conventions in [tinyAM-model].
#'
#' `is_converged` summarizes optimizer, gradient and uncertainty checks. Also inspect
#' `opt$convergence` and `opt$message`; a passing numerical check does not
#' establish that the data identify every biological component.
#' Fitting also warns about sparse catchability effects and wide formula-effect
#' uncertainty. These advisories are retained by [check_tam()] and do not change
#' the likelihood, parameter constraints or numerical convergence criteria.
#'
#' Omitted entries in a settings list use package defaults; [update()] instead
#' retains the original fit's entries. Use explicit `NULL` to remove an optional
#' formula or supplied offset. Unknown or duplicate entry names are errors.
#' Supply spawning timing in `data$maturity$spawn_time`; see [prepare_tam()].
#'
#' @param data A named list of tidy observation tables (e.g., `catch`, `index`,
#'   `weight`, `maturity`) and optional `pop_covariates`. A [tam_data][as_tam_data]
#'   object or plain list can be used. Supply `index$obs` for each survey, year
#'   and age in the survey's units, such as fish per tow. The weight table may
#'   distinguish complete stock and catch weights with `type`;
#'   stock weights supply both purposes when catch weights are absent.
#'   To supply future values, mark those rows with `is_proj = TRUE` and
#'   historical rows with `FALSE`. See [make_tam_data()] for the input rules
#'   and [prepare_tam()] for a projection example.
#' @param interval Level in `(0, 1)` to use to generate confidence intervals,
#'   where applicable; default `0.95.`
#' @param silent Logical; if `TRUE`, disables tracing information.
#' @param add_osa_res Logical; add one-step-ahead residuals using
#'   `"oneStepGaussianOffMode"`? To select another method after fitting and
#'   retain its results, use [add_osa_residuals()].
#' @param start_par Optional fitted `tam_fit` or list of starting parameter values, matching the
#'   structure returned by [make_par()]. Useful for warm starts or retrospective
#'   runs where parameter estimates from a previous fit are reused to improve
#'   convergence and speed. Non-matching or missing entries are ignored.
#'   Fitted-object starts require the current stored parameter modes; regenerate
#'   older saved fits. Catchability coefficients are omitted if `q_link` changes.
#'   With `start_par = NULL`, an optimizer error or nonzero convergence code
#'   after a data-based catchability start triggers a warning and one retry
#'   with zero log catchability coefficients. If neither attempt returns code
#'   zero, the first available optimizer result is retained for diagnostics.
#' @param grad_tol Numeric tolerance passed to [check_tam()] when
#'   evaluating the fitted object's gradients. Defaults to `1e-2`.
#'
#' @inheritParams prepare_tam
#'
#' @return
#' A `tam_fit` list with components:
#'
#' - **call**: matched call.
#' - **dat**: data list returned by [prepare_tam()].
#' - **obj**: RTMB `ADFun` object.
#' - **opt**: `[stats::nlminb()]` optimization result.
#' - **rep**: list from `obj$report()`.
#' - **sdrep**: [RTMB::sdreport()] result.
#' - **fixed_par**: fixed parameter estimates in a tidy format (see [tidy_par()]).
#' - **random_par**: list of random parameter estimates in a tidy format (see
#'                   [tidy_par()]).
#' - **is_converged**: Did numerical checks pass? (see [check_tam()])
#' - **diagnostics**: Numerical, structural and advisory checks from [check_tam()].
#' - **obs_pred**: `obs$catch` and `obs$index` data augmented with
#'                  predicted values, parameter estimates, and
#'                  standardized residuals (see [tidy_obs_pred()]).
#' - **pop**: A collection of population summaries in tidy format (see
#'            [tidy_pop()]).
#' - **rec**: Recruitment predictions and residuals, with parent pairs and
#'            curve tables for stock-recruit models (see [tidy_recruitment()]).
#' - **formula_effects**: When Gaussian q, F/M mean or observation SD formula terms are present, signed effect levels,
#'   RW increments and numeric-by contributions for reporting and dashboards.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' fit
#' head(fit$pop$ssb)
#'
#' ## Fit with projections (status quo F)
#' fit2 <- update(fit,
#'   proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1)
#' )
#'
#' if (interactive()) {
#'   fits <- list("without_proj" = fit, "with_proj" = fit2)
#'   vis_tam(fits)
#' }
#'
#' @importFrom stats nlminb rnorm
#'
#' @seealso
#' [prepare_tam()], [make_par()], [sim_tam()], [fit_retro()],
#' [RTMB::MakeADFun()], [RTMB::sdreport()]
#' @eval .settings_usage("fit_tam")
#' @export
fit_tam <- function(
  data,
  years = NULL,
  ages = NULL,
  N_settings = list(process = "iid", init = "exp", mu_form = NULL, sd_form = ~1, order = NULL),
  R_settings = list(process = "rw", init = "free", mu_form = NULL, sd = NULL, phi = NULL, order = NULL),
  F_settings = list(process = "rw", mu_form = NULL, sd_form = ~1, age_breaks = NULL, cor_form = ~1, mean_ages = NULL, order = NULL),
  M_settings = list(
    process = "off", mu_form = NULL, mu_supplied = ~ I(0.2), sd_form = ~1,
    age_breaks = NULL, first_dev_year = NULL, mean_ages = NULL, order = NULL
  ),
  catch_settings = list(sd_form = ~1, sd_supplied = NULL, cor_str = "independent", family = lognormal()),
  index_settings = list(sd_form = ~1, sd_supplied = NULL, cor_str = "independent", family = lognormal(),
                        q_form = ~q_block, q_link = "log"),
  proj_settings = NULL,
  interval = 0.95,
  add_osa_res = FALSE,
  silent = FALSE,
  start_par = NULL,
  grad_tol = 1e-2,
  covariate_settings = list()
) {
  call <- match.call()

  if (!is.numeric(grad_tol) || length(grad_tol) != 1L ||
    !is.finite(grad_tol) || grad_tol <= 0) {
    cli::cli_abort("{.arg grad_tol} must be one positive finite number.")
  }

  refit_args <- .complete_settings(mget(names(formals(fit_tam))))
  list2env(refit_args[.settings_names], envir = environment())
  dat <- prepare_tam(
    data = data, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings, F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings,
    proj_settings = proj_settings, covariate_settings = covariate_settings
  )
  if (isTRUE(add_osa_res) && .obs_has_non_lognormal(dat)) {
    cli::cli_abort("One-step-ahead residuals are available only for all-lognormal fits. Use quantile residuals for delta, Tweedie, Gamma or generalized gamma observations.")
  }
  par <- make_par(dat)
  formula_advisories <- rbind(
    .mean_process_advisories(dat), .q_process_advisories(dat),
    .sd_process_advisories(dat), .rec_process_advisories(dat),
    .process_sd_advisories(dat), .smooth_design_advisories(dat)
  )
  if (nrow(formula_advisories)) {
    cli::cli_warn(c(
      "Formula-effect caution.",
      stats::setNames(formula_advisories$detail, rep("i", nrow(formula_advisories)))
    ))
  }
  if (!is.null(start_par)) {
    start_par <- .start_parameters(start_par, dat)
    refit_args$start_par <- start_par
    par <- .merge_start_par(par, start_par)
    if (is.null(start_par$log_f) && (length(dat$covariate_terms$F) ||
        any(vapply(dat$F_terms,function(x)x$type == "smooth",logical(1))))) {
      par <- .initialize_F_states(par,dat)
    }
    if (!is.null(dat$rec$curve) && !any(c("log_sr_alpha", "log_sr_beta") %in% names(start_par))) {
      par <- .initialize_rec_curve(par, dat)
    }
  }
  for (name in c("dq", "dmu_f", "d_n0")) {
    if (!is.null(par[[name]]) && any(!is.finite(par[[name]]) | par[[name]] < 0)) {
      cli::cli_abort("Starting {.arg {name}} increments must be finite and non-negative.")
    }
  }

  ran <- c(if (dat$F_settings$process != "off") "log_f", if (dat$rec$type != "off") "log_r", .formula_random_parameters(dat))
  ran <- c(ran, unname(vapply(dat$covariates, `[[`, character(1), "state_par")))
  if (dat$R_settings$init == "latent") {
    ran <- c(ran, intersect(c("log_r0", "log_r_init"), names(par)))
  }
  if (dat$N_settings$init == "latent") {
    ran <- c(ran, "log_n0")
  }
  if (dat$N_settings$process != "off") {
    ran <- c(ran, "log_n")
  }
  if (!is.null(par$eta_n_proj)) ran <- c(ran, "eta_n_proj")
  if (dat$M_settings$process != "off") {
    ran <- c(ran, "log_m")
  }
  map <- list()
  for (process in c("n", "f", "m")) {
    settings <- dat[[paste0(toupper(process), "_settings")]]
    if (!.is_integrated(settings)) next
    states <- par[[paste0("log_", process)]]
    if (.historical_process_rows(dat, toupper(process)) < 2L) {
      design <- dat$process_sd[[toupper(process)]]
      map[[design$parameter]] <- factor(rep(NA, length(par[[design$parameter]])))
    }
    # Preparation has already checked N and F increments. M can also act
    # outside the ages and years with process deviations.
    if (process != "m" || is.null(par$mu_m)) next
    design <- dat$M_modmat
    states <- states[rownames(states) %in% dat$years[!dat$is_proj], , drop = FALSE]
    fixed <- vapply(seq_len(ncol(design)), function(j) {
      surface <- matrix(design[, j], length(dat$years), length(dat$ages),
        dimnames = list(dat$years, dat$ages)
      )
      field <- surface[rownames(states), settings$age_block_start, drop = FALSE]
      surface[rownames(states), names(settings$age_blocks)] <- 0
      surface[dat$is_proj, ] <- 0
      if (any(surface != 0)) return(FALSE)
      nrow(field) < 2L || all(field[-1, , drop = FALSE] == field[-nrow(field), , drop = FALSE])
    }, logical(1))
    if (any(fixed)) {
      indices <- seq_along(fixed)
      indices[fixed] <- NA_integer_
      map$mu_m <- factor(indices)
    }
  }
  make_nll_fun <- function(f, d) function(p) f(p, d) # use closure to avoid global assignment of data
  structural <- .check_tam_structure(dat, map)
  if (any(structural$status == "fail")) {
    cli::cli_abort(c("Model formulas contain redundant fitted coefficients.",
      "x" = paste(structural$check[structural$status == "fail"], collapse = ", ")
    ))
  }
  objective <- make_nll_fun(nll_fun, dat)
  make_object <- function(parameters) {
    MakeADFun(objective, parameters, random = ran, map = map, silent = silent)
  }
  obj <- make_object(par)

  lower <- rep(-Inf, length(obj$par))
  upper <- rep(Inf, length(obj$par))
  lower[names(obj$par) %in% c("dq", "dmu_f", "d_n0")] <- 0
  optimize_model <- function(obj) tryCatch(nlminb(
    obj$par, obj$fn, obj$gr,
    lower = lower, upper = upper,
    control = list(eval.max = 1000, iter.max = 1000)
  ), error = identity)
  opt <- optimize_model(obj)
  if (is.null(start_par) && any(par[["log_q"]] != 0) &&
      (inherits(opt, "error") || opt$convergence != 0L)) {
    reason <- if (inherits(opt, "error")) conditionMessage(opt) else opt$message
    cli::cli_warn(c(
      "Optimization failed: {reason}",
      "i" = "Retrying once with zero log catchability coefficients."
    ))
    # Rebuild the tape to discard the failed attempt's conditional modes.
    par$log_q[] <- 0
    retry_obj <- make_object(par)
    retry <- optimize_model(retry_obj)
    if (inherits(opt, "error") || (!inherits(retry, "error") && retry$convergence == 0L)) {
      obj <- retry_obj
      opt <- retry
    }
  }
  if (inherits(opt, "error")) cli::cli_abort("Optimization failed: {conditionMessage(opt)}")
  # Synchronize reports and the conditional random states with the returned solution.
  obj$fn(opt$par)
  gradient <- obj$gr(opt$par)
  parameter_values <- obj$env$last.par
  rep <- obj$report(parameter_values)
  sdreport_error <- NULL
  sdrep <- tryCatch({
    if (!is.null(par[["eta_n_proj"]])) {
      # Catch roots in the reporting tape can depend on earlier roots.
      # Record them at the feasible fitted trajectory after the optimizer.
      obj <- make_object(obj$env$parList(par = parameter_values))
    }
    sdreport(obj,
      par.fixed = opt$par,
      getJointPrecision = TRUE, getReportCovariance = FALSE
    )
  },
    error = function(e) {
      sdreport_error <<- conditionMessage(e)
      NULL
    }
  )

  out <- list(
    call = call,
    refit_args = refit_args,
    dat = dat,
    obj = obj,
    opt = opt,
    rep = rep,
    sdrep = sdrep,
    sdreport_error = sdreport_error,
    gradient = gradient,
    parameter_values = parameter_values,
    parameter_map = map,
    bounds = list(lower = lower, upper = upper),
    grad_tol = grad_tol
  )

  class(out) <- c("tam_fit", "list")

  par_tabs <- tidy_par(out, interval = interval)
  out$fixed_par <- par_tabs$fixed
  out$random_par <- par_tabs$random
  out$obs_pred <- tidy_obs_pred(out, add_osa_res = add_osa_res, interval = interval, trace = !silent)
  out$pop <- tidy_pop(out, interval = interval)
  out$rec <- tidy_recruitment(out, interval = interval)
  if (length(.formula_terms(dat))) out$formula_effects <- .tidy_formula_effects(out, interval = interval)
  out$diagnostics <- check_tam(out)
  out$is_converged <- out$diagnostics$is_converged
  if (!out$is_converged) {
    failed <- out$diagnostics$numerical
    failed <- failed$detail[failed$status != "pass"]
    cli::cli_warn(c("Numerical convergence checks did not pass; inspect {.code check_tam(fit)}.",
      stats::setNames(failed, rep("x", length(failed))),
      "i" = "Optimizer code zero alone is insufficient. A missed gradient tolerance alone does not establish a structural problem."
    ))
  }
  formula_uncertainty <- rbind(
    .formula_uncertainty_advisories(out), .rec_fit_advisories(out),
    .age_correlation_advisories(out), .process_sd_fit_advisories(out)
  )
  if (nrow(formula_uncertainty)) {
    cli::cli_warn(c(
      "Formula-effect uncertainty or support is limited.",
      stats::setNames(formula_uncertainty$detail, rep("i", nrow(formula_uncertainty)))
    ))
  }

  .new_tam_fit(out)
}


# Drop scenario rows from refit inputs and keep the displayed call executable.
.historical_refit <- function(fit) {
  if (!length(fit$dat$projection_inputs)) return(fit)
  fit$refit_args$data <- .historical_inputs(fit$refit_args$data)
  fit$call$data <- substitute(lapply(data, function(d) {
    if ("is_proj" %in% names(d)) d[!d$is_proj, ] else d
  }), list(data = fit$call$data))
  fit$dat$projection_inputs <- list()
  fit
}


#' Update a fitted TAM model
#'
#' Refit a TAM model after changing one or more arguments. Arguments not
#' supplied in `...` are taken from the evaluated inputs stored in the
#' original fit, so updating does not depend on objects remaining available
#' in the original calling environment.
#'
#' Settings lists are updated by entry name: omitted entries retain their original
#' values. Formulas and vectors are replaced in full. Explicit `NULL` clears
#' optional entries; `proj_settings = NULL` disables projections. An empty list
#' changes nothing. Initial fits instead fill omitted settings from package defaults.
#' Switching from ARIMA to a different process clears the previous `order`.
#'
#' Supplied future rows carry over with the original data. To replace a
#' scenario, supply updated `data`. Setting `proj_settings = NULL` or
#' `n_proj = 0` removes future rows from the original inputs.
#' Supply a complete set of fleet values when changing a fleet control.
#' Setting `catch` clears `F_mult` and setting `F_mult` clears `catch`.
#' See [prepare_tam()] for the formats.
#'
#' @param object A fitted `tam_fit` object.
#' @param ... Named arguments to change in the original fit. For settings lists,
#'   supply only the entries to change, e.g. `N_settings = list(init = "free")`.
#' @param evaluate Logical; if `TRUE`, fit and return the updated model.
#'   If `FALSE`, return the updated call without fitting.
#'
#' @return An updated `tam_fit` object when `evaluate = TRUE`; otherwise,
#'   the updated call.
#'
#' @export
update.tam_fit <- function(object, ..., evaluate = TRUE) {
  object <- .require_tam_fit(object, arg = "object")

  changes <- list(...)

  if (length(changes) &&
    (is.null(names(changes)) || anyNA(names(changes)) ||
      any(names(changes) == "") || anyDuplicated(names(changes)))) {
    cli::cli_abort("All arguments supplied to {.fn update} must have unique, nonempty names.")
  }

  # Use requested inputs, before preparation changes offsets or designs.
  if ("proj_settings" %in% names(changes) && !"data" %in% names(changes)) {
    projection <- changes$proj_settings
    if (is.null(projection) || (is.list(projection) && isTRUE(projection$n_proj == 0))) {
      object <- .historical_refit(object)
    }
  }
  args <- .complete_settings(object$refit_args)
  change_expr <- as.list(match.call(expand.dots = FALSE)$...)
  new_call <- as.list(object$call)
  for (name in names(changes)) {
    value <- if (name %in% .settings_names) {
      .merge_settings(args[[name]], changes[[name]], name)
    } else {
      changes[[name]]
    }
    if (name %in% c("N_settings", "R_settings", "F_settings", "M_settings") &&
        .is_arima(args[[name]]) && !.is_arima(value) && !"order" %in% names(changes[[name]])) {
      value["order"] <- list(NULL)
    }
    args[name] <- list(value)
    new_call[name] <- if (name %in% .settings_names) list(value) else change_expr[name]
  }
  new_call <- as.call(new_call)
  if (!evaluate) {
    return(new_call)
  }

  out <- do.call(fit_tam, args)

  # Preserve the concise user-facing call.
  out$call <- new_call

  out
}


# Rebuild at the stored mode without modifying the fitted objective or optimizing fixed parameters.
.fitted_objective <- function(object, component = NULL) {
  if (is.null(object$obj) || is.null(object$parameter_values)) {
    cli::cli_abort("This calculation requires the fitted objective and stored parameter values.")
  }
  dat <- object$dat
  dat$.likelihood_component <- component
  parameters <- object$obj$env$parList(par = object$parameter_values)
  RTMB::MakeADFun(function(p) nll_fun(p, dat), parameters,
    random = object$obj$env$.random, map = object$parameter_map, silent = TRUE)
}

