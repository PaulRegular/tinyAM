#' Draw MLE parameter list (no uncertainty)
#'
#' @keywords internal
#' @noRd
.draw_none <- function(fit) {
  .tam_parameter_summary(fit, "Estimate")
}

#' Draw fixed effects from MVN(sdreport) and map back to par list
#'
#' @details Uses the asymptotic MVN with mean `sdrep$par.fixed` and covariance
#' `sdrep$cov.fixed` on the estimation scale; inserts the draw into the full
#' parameter vector via `obj$env$parList()`.
#'
#' @return A parameter list suitable for `MakeADFun`/`nll_fun`.
#' @keywords internal
#' @noRd
#' @importFrom MASS mvrnorm
.draw_fixed <- function(fit) {
  .require_tam_uncertainty(fit)
  sdr <- fit[["sdrep"]]
  mu <- sdr$par.fixed
  V <- sdr$cov.fixed
  fixed <- as.numeric(MASS::mvrnorm(1L, mu = mu, Sigma = V))
  par <- fit$obj$env$last.par.best
  fit$obj$env$parList(x = fixed, par = par)
}

# Factor a copy so Matrix cannot cache a factor in the fitted object.
.precision_factor <- function(precision) {
  precision <- methods::as(Matrix::forceSymmetric(precision * 1), "CsparseMatrix")
  withCallingHandlers(Matrix::Cholesky(precision, LDL = FALSE, super = FALSE),
    warning = function(w) invokeRestart("muffleWarning"))
}

# For Q = P' L L' P, the perturbation P' L'^(-1) z has covariance Q^(-1).
#' @importFrom Matrix solve
.precision_perturbation <- function(factor) {
  z <- stats::rnorm(nrow(factor))
  u <- Matrix::solve(factor, z, system = "Lt")
  as.numeric(Matrix::solve(factor, u, system = "Pt"))
}

# Reuse one factorization for all joint draws in a simulation.
.make_draw_joint <- function(fit) {
  .require_tam_uncertainty(fit)
  if (!any(fit$obj$env$lrandom())) return(.draw_fixed)
  sdr <- fit[["sdrep"]]
  if (is.null(sdr$jointPrecision)) {
    sdr <- RTMB::sdreport(fit$obj, getJointPrecision = TRUE)
  }
  factor <- .precision_factor(sdr$jointPrecision)
  mu <- fit$obj$env$last.par.best
  function(fit) {
    fit$obj$env$parList(par = as.numeric(mu + .precision_perturbation(factor)))
  }
}

.require_tam_uncertainty <- function(fit) {
  if (is.null(fit[["sdrep"]]) || !isTRUE(fit[["sdrep"]]$pdHess)) {
    cli::cli_abort("Parameter-uncertainty draws require a successful uncertainty calculation with a positive-definite Hessian. Inspect {.code check_tam(fit)}, or use {.code par_uncertainty = 'none'}.")
  }
}

#' Simulate observations (and optionally re-draw random effects) given a par-drawer
#'
#' @param fit Fitted TAM object.
#' @param par_fun Function taking `fit` and returning a parameter list
#'   (e.g., `.draw_none`, `.draw_fixed`, or the result of `.make_draw_joint(fit)`).
#' @param redraw_random Logical; if `TRUE`, replace the parameter list's random
#'   effects with newly simulated fields from the process before recomputing.
#'
#' @return Flat list of data frames (obs + population summaries).
#' @keywords internal
#' @noRd
.sim_obs <- function(fit, par_fun = NULL, redraw_random = FALSE) {
  obj <- fit$obj
  dat <- fit$dat
  par <- par_fun(fit)
  # Gaussian uncertainty draws can cross monotonic-increment lower bounds.
  for (name in c("dq", "dmu_f", "d_n0")) if (!is.null(par[[name]])) par[[name]][] <- pmax(par[[name]], 0)

  if (redraw_random) {
    sims <- nll_fun(par, dat, simulate = TRUE)
    random_states <- intersect(obj$env$.random, names(sims))
    par[random_states] <- sims[random_states]
  } else {
    # Conditional observation draws keep the supplied latent realization.
    make_nll_fun <- function(f, d) function(p) f(p, d)
    rep <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par, silent = TRUE)$report()
    predictions <- if (.obs_has_non_lognormal(dat)) {
      rep[c("log_p_zero", "log_p_positive", "log_pred_positive",
        "log_obs_positive_mean", "observation_Q", "tweedie_power")]
    }
    sims <- list(log_obs = .draw_log_observations(dat, par, rep$log_pred, rep$sd_obs, predictions))
    if (length(dat$covariates)) {
      sims$covariate_obs <- .draw_covariate_observations(rep$covariate_state, dat)
    }
  }

  # Rebuild report with simulated obs (+ maybe simulated RE)
  dat$log_obs <- sims$log_obs
  dat$obs_values <- exp(dat$log_obs)
  if (.obs_has_delta(dat)) {
    rows <- which(dat$is_observed & dat$delta$group > 0L)
    dat$delta$positive <- rows[is.finite(dat$log_obs[rows])]
    dat$delta$zero <- rows[dat$log_obs[rows] == -Inf]
  }
  gaussian <- if (is.null(dat$obs_map$family)) dat$is_observed else
    dat$is_observed & dat$obs_map$family == "lognormal"
  dat$observed <- dat$log_obs[gaussian]
  make_nll_fun <- function(f, d) function(p) f(p, d)
  obj <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par)
  rep <- obj$report()

  # Tidy population tables
  pop <- tidy_rep(list(dat = dat, rep = rep))

  # Tidy observations (catch/index) using the simulated log_obs split
  obs <- fit$dat$obs[c("catch", "index")]
  split_obs <- split(exp(sims$log_obs), fit$dat$obs_map$type)
  obs$catch$obs <- split_obs$catch
  obs$index$obs <- if (is.null(split_obs$index)) rep(NA_real_, nrow(obs$index)) else split_obs$index

  # Return a flat list of data.frames
  if (length(dat$covariates)) {
    annual <- lapply(names(dat$covariates), function(name) {
      spec <- dat$covariates[[name]]
      x <- rep$covariate_state[, name]
      measurement <- sims$covariate_obs[, name]
      data.frame(year = dat$years, covariate = name, obs = as.numeric(measurement),
        obs_sd = if (spec$process_scale == "log") as.numeric(measurement * spec$se) else spec$obs_sd,
        state = if (spec$process_scale == "log") exp(as.numeric(x)) else as.numeric(x),
        is_proj = dat$is_proj)
    })
    pop$covariates <- do.call(rbind, annual)
    for (name in names(dat$covariates)) {
      source <- dat$covariates[[name]]$source
      if (!source %in% names(obs)) obs[[source]] <- dat$obs[[source]]
      years <- obs[[source]]$year
      rows <- pop$covariates$covariate == name
      annual <- pop$covariates[rows, ]
      obs[[source]][[name]] <- annual$obs[match(years, annual$year)]
      obs[[source]][[paste0(name, "_sd")]] <- annual$obs_sd[match(years, annual$year)]
    }
  }
  c(obs, pop)
}


#' Simulate from a fitted tinyAM model
#'
#' @description
#' Generate possible catch and survey observations from a fitted model, with
#' options to include parameter uncertainty and new population histories.
#' Use these draws to explore uncertainty or test whether simulated data resemble
#' the observations. Results are tidy data frames with a `sim = 1..n` column.
#'
#' @details
#' Missing observations and zeros excluded by positive-only families remain
#' `NA` in the simulated tables. Delta and Tweedie draws can be zero or positive at each
#' sampled age. Population states and
#' predictions are still calculated throughout the modeled period, including
#' projection years. Missing observations are not estimated as extra parameters.
#' Observation draws preserve fitted age correlations within each fleet-year
#' or survey-year when enabled.
#' For declared latent covariates, the returned `covariates` table contains one
#' state and one possible measurement per year and covariate on its native scale.
#' The corresponding source table also carries the simulated measurement and
#' its SD, repeated across that year's rows for use in a refit.
#' Missing years retain a state. A process redraw uses one trajectory for every
#' population or survey formula that refers to that covariate.
#'
#' Gaussian parameter draws can cross the lower bounds on [mono()] increments
#' (`dq`, `dmu_f`) and initial-abundance decrements (`d_n0`). These values
#' are clipped to zero before calculating predictions or observations.
#' Clipping adds probability at the boundary. It does not correct the Gaussian
#' approximation near a boundary or produce exact posterior samples.
#'
#' Two separate controls determine what changes between simulations:
#'
#' - **Parameter uncertainty** via `par_uncertainty`:
#'   - `"none"` uses the fitted parameter values.
#'   - `"fixed"` draws fixed effects from their multivariate Normal
#'     approximation, with mean `sdrep$par.fixed` and covariance `sdrep$cov.fixed`.
#'   - `"joint"` draws random and fixed effects together from the Laplace
#'     Gaussian approximation, using the sparse joint precision matrix.
#'     When no random effects are integrated, this is the same as `"fixed"`.
#'
#' - **Random-effect handling** via `redraw_random`:
#'   - `FALSE` — keep the sampled/fitted random effects and simulate **observations only**
#'     (an approximate predictive draw when `par_uncertainty = "joint"`).
#'   - `TRUE`  — generate **new process fields** for the random effects and re-simulate
#'     across the entire modeled history, including historical years.
#'     Recruitment follows `R_settings`. Stock-recruit draws use
#'     parent SSB from the same simulated population; fixed early recruitment
#'     boundary states are retained. See [recruitment_formulas].
#'     Initial-age states are retained: latent initial states have no proper
#'     distribution to redraw. Joint parameter draws can vary them through
#'     their fitted uncertainty. Fixed r0 is retained in process redraws.
#'     Temporal RW fields retain their supplied first process row and draw
#'     subsequent deviations conditionally; see [nll_fun()] for the N cohort
#'     construction. No distribution is imposed on the RW starting row.
#'     Fixed anchors may still vary through the chosen `par_uncertainty` draw.
#'     This is not a future-only forecast conditional on historical states.
#'     See [tinyAM-model] for the exact simulation and projection assumptions.
#'
#' Parallel execution is supported via [furrr::future_map()]. Call
#' `future::plan()` beforehand if you want parallel workers.
#'
#' @param fit A fitted `tam_fit` object returned by [fit_tam()].
#' @param n Integer; number of simulations (default `10`).
#' @param par_uncertainty Character; one of `"joint"`, `"fixed"`, `"none"`.
#'   Controls how the parameter list is sampled before each simulation (see Details).
#' @param redraw_random Logical; if `TRUE`, re-draw random-effect fields from their
#'   process models over the whole modeled period on each run. If `FALSE`, keep
#'   random effects and simulate observations only.
#' @param progress Logical; show a progress bar using [progressr::with_progress()]
#'   (default `TRUE`).
#' @param globals Optional character vector of global objects for parallel workers
#'   (forwarded to [furrr::furrr_options()]).
#' @param seed Seed passed to [furrr::furrr_options()] for reproducibility.
#'
#' @return
#' A **named list of data frames**, each stacked across `n` simulations with a
#' `sim` column. Population tables use model report names, including `N`,
#' `B` and `S` at age and `N_total`, `B_total` and `S_total` by year.
#' `production` and `production_rate` use the simulated biomass change and
#' predicted yield in each draw. Both series omit the final year.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' \donttest{
#' if (interactive()) {
#'   # Set-up parallel workers and fit model
#'   future::plan(future::multisession, workers = 4)
#'
#'   # Draw fixed-effects uncertainty and redraw random process fields
#'   sims1 <- sim_tam(fit, n = 10, par_uncertainty = "fixed", redraw_random = TRUE)
#'   plot_trend(sims1$S_total, split = ~sim, line = list(width = 0.5))
#'
#'   # Joint draw of random and fixed effects, keep random effects, simulate obs only
#'   sims2 <- sim_tam(fit, n = 10, par_uncertainty = "joint", redraw_random = FALSE)
#'   plot_trend(sims2$S_total, split = ~sim, line = list(width = 0.5))
#'
#'   # Conditional/fast: point estimates, obs only
#'   sims3 <- sim_tam(fit, n = 10, par_uncertainty = "none", redraw_random = FALSE)
#'   plot_trend(sims3$index, y = ~obs, frame = ~age, split = ~sim, line = list(width = 0.5))
#' }
#' }
#'
#' @seealso [fit_tam()], [tidy_rep()], [stack_nested()]
#' @export
sim_tam <- function(
  fit,
  n = 10,
  par_uncertainty = c("joint", "fixed", "none"),
  redraw_random = FALSE,
  progress = TRUE,
  globals = NULL,
  seed = TRUE
) {
  fit <- .require_tam_fit(fit, arg = "fit")
  par_uncertainty <- match.arg(par_uncertainty)

  draw_par <- switch(par_uncertainty,
    none  = .draw_none,
    fixed = .draw_fixed,
    joint = .make_draw_joint(fit)
  )

  sims <- progressr::with_progress(
    {
      update_progress <- progressr::progressor(steps = n)
      furrr::future_map(
        seq_len(n),
        function(i) {
          res <- .sim_obs(fit, par_fun = draw_par, redraw_random = redraw_random)
          update_progress()
          res
        },
        .options = furrr::furrr_options(
          seed = seed,
          packages = "tinyAM",
          globals = globals
        )
      )
    },
    enable = progress
  )
  names(sims) <- as.character(seq_len(n))
  stack_nested(sims, label = "sim")
}
