# Recruitment residuals act on absolute log recruitment, not additional states.
.parse_recruitment <- function(dat) {
  settings <- dat$R_settings
  if (!is.character(settings$init) || length(settings$init) != 1L ||
      is.na(settings$init) || !settings$init %in% .model_feature_choices$R_init) {
    cli::cli_abort("R_settings$init must be 'free' or 'latent'.")
  }
  type <- settings$process
  fixed <- function(value, name, upper = Inf, zero = FALSE) {
    if (is.null(value)) {
      return(NULL)
    }
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || (!zero && value == 0) || value >= upper) {
      cli::cli_abort("R_settings${name} must be one finite {if (zero) 'non-negative' else 'positive'} number below {upper}.")
    }
    value
  }
  if (type == "off" && (!is.null(settings$sd) || !is.null(settings$phi))) {
    cli::cli_abort("Recruitment process = 'off' requires sd = NULL and phi = NULL; it has no residual process.")
  }
  if (type != "ar1" && !is.null(settings$phi)) {
    cli::cli_abort("R_settings$phi is only used with process = 'ar1'; set phi = NULL.")
  }
  rec <- list(
    type = type, integrated = .is_integrated(settings), sd = fixed(settings$sd, "sd"),
    phi = fixed(settings$phi, "phi", 1, TRUE)
  )
  form <- settings$mu_form
  if (.contains_q_power(form)) cli::cli_abort("q_power() is only supported in index_settings$q_form.")
  if (is.null(form)) {
    if (!rec$integrated) cli::cli_abort("R_settings$mu_form is required for deterministic or stationary recruitment. Use ~ 1 for a constant mean.")
    form <- ~1
  }
  if (!inherits(form, "formula") || length(form) != 2L) {
    cli::cli_abort("R_settings$mu_form must be a one-sided formula.")
  }
  curves <- list()
  strip <- function(x) {
    if (!is.call(x)) {
      return(x)
    }
    type <- .formula_call_name(x)
    if (type %in% c("iid", "rw", "ar1")) {
      cli::cli_abort("Recruitment residual process terms belong in R_settings$process, not mu_form. Use process = '{type}'.")
    }
    if (type %in% .model_feature_choices$recruitment_curve) {
      x[[1L]] <- as.name(type)
      args <- tryCatch(as.list(match.call(bh, x))[-1L], error = function(e) {
        cli::cli_abort("Invalid {type}() arguments.")
      })
      if (!identical(.stock_quantity_name(args$ssb), "S_total")) {
        cli::cli_abort("{type}() must use S_total or ssb, the modeled annual spawning stock biomass.")
      }
      lag <- if (is.null(args$lag) || identical(args$lag, quote(NULL))) {
        min(dat$ages)
      } else {
        tryCatch(eval(args$lag, environment(form)), error = function(e) NULL)
      }
      if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) || lag < 0 ||
        lag != floor(lag) || lag > .Machine$integer.max) {
        cli::cli_abort("Stock-recruit lag must be one non-negative integer.")
      }
      curves[[length(curves) + 1L]] <<- list(type = type, lag = as.integer(lag))
      return(NULL)
    }
    if (type %in% c("mono", "logistic", "normal", "double_logistic", "|")) {
      cli::cli_abort("Unsupported recruitment formula term: {type}().")
    }
    if (type == "(") {
      return(strip(x[[2L]]))
    }
    contains <- function(z) {
      is.call(z) &&
        (.formula_call_name(z) %in% c("iid", "rw", "ar1", "bh", "ricker") ||
          any(vapply(as.list(z)[-1L], contains, logical(1))))
    }
    if (type == "+") {
      parts <- Filter(Negate(is.null), lapply(as.list(x)[-1L], strip))
      if (!length(parts)) {
        return(NULL)
      }
      return(Reduce(function(a, b) call("+", a, b), parts))
    }
    if (type == "-" && length(x) == 3L && !contains(x[[3L]])) {
      left <- strip(x[[2L]])
      return(call("-", if (is.null(left)) 1 else left, x[[3L]]))
    }
    if (contains(x)) cli::cli_abort("Recruitment process terms must be additive.")
    x
  }
  ordinary <- strip(form[[2L]])
  if (length(curves) > 1L) cli::cli_abort("R_settings$mu_form allows one stock-recruit curve.")
  curve <- if (length(curves)) curves[[1L]] else NULL
  if (!is.null(curve) && rec$integrated) cli::cli_abort("Stock-recruit curves support stationary deviations, not RW or ARIMA with d = 1.")
  fixed_form <- form
  fixed_form[[2L]] <- if (is.null(ordinary)) 1 else ordinary
  data <- .population_data(dat, fixed_form, "R_settings$mu_form")
  data <- data[data$age == min(dat$ages), , drop = FALSE]
  data <- data[match(dat$years, data$year), , drop = FALSE]
  data$is_proj <- dat$is_proj
  biology <- dat$obs$maturity[dat$obs$maturity$age == min(dat$ages), , drop = FALSE]
  rownames(data) <- rownames(biology)[match(dat$years, biology$year)]
  variables <- .formula_input_variables(fixed_form)
  if (any(variables %in% c("ssb", "S_total"))) cli::cli_abort("Use modeled spawning stock biomass inside bh() or ricker(); supply other annual covariates explicitly.")
  if (any(!variables %in% names(data))) cli::cli_abort("Recruitment covariates must be columns of data$pop_covariates at the youngest modeled age.")
  first <- if (is.null(curve)) 2L else max(2L, curve$lag + 1)
  if (first > sum(!dat$is_proj)) cli::cli_abort("No historical recruitment years with available parents remain; shorten lag or extend modeled years.")
  eligible <- seq.int(first, length(dat$years))
  historical <- eligible[!dat$is_proj[eligible]]
  active <- seq_along(dat$years) %in% eligible
  past <- active & !dat$is_proj
  smooth <- .population_smooth_design(fixed_form, data, past, active, "R", settings)
  dat$R_terms <- if (is.null(smooth)) list() else smooth$terms
  if (!is.null(smooth)) fixed_form <- smooth$formula
  if (type == "off" || !is.null(smooth) || any(dat$is_proj)) {
    # Stochastic ordinary designs include the first year, which anchors a RW.
    if (type != "off" && is.null(smooth)) active[] <- TRUE
    fixed_design <- .fixed_mean_design(fixed_form, data, active & !dat$is_proj, active,
      carry_year_factors = type == "off" || !is.null(smooth), label = "R_settings$mu_form")
    matrix <- matrix(0, length(dat$years), ncol(fixed_design$matrix),
      dimnames = list(NULL, colnames(fixed_design$matrix)))
    matrix[active, ] <- fixed_design$matrix
    frame <- fixed_design$frame
    contrasts <- attr(fixed_design$historical, "contrasts")
  } else {
    frame <- stats::model.frame(fixed_form, data, na.action = stats::na.pass)
    matrix <- stats::model.matrix(fixed_form, frame)
    contrasts <- attr(matrix, "contrasts")
  }
  if (!is.null(stats::model.offset(frame))) {
    cli::cli_abort("Recruitment offset() terms are not supported; use an ordinary covariate term.")
  }
  terms <- attr(frame, "terms")
  xlevels <- stats::.getXlevels(terms, frame)
  if (nrow(matrix) != length(dat$years) || any(!is.finite(matrix))) {
    cli::cli_abort("R_settings$mu_form needs finite covariate values in every modeled recruitment year.")
  }
  if (!is.null(curve)) matrix <- matrix[, colnames(matrix) != "(Intercept)", drop = FALSE]
  if (!is.null(smooth)) matrix <- cbind(matrix, smooth$fixed)
  if (rec$integrated) {
    constant <- vapply(seq_len(ncol(matrix)), function(j) all(diff(matrix[!dat$is_proj, j]) == 0), logical(1))
    removed <- colnames(matrix)[constant & colnames(matrix) != "(Intercept)"]
    if (length(removed)) cli::cli_warn("Constant recruitment RW covariates cancel from increments and are removed: {paste(removed, collapse = ', ')}.")
    matrix <- matrix[, !constant, drop = FALSE]
  }
  n <- length(historical)
  .check_arima_support(settings, n, "R")
  if (rec$type == "iid" && is.null(rec$sd) && n < 2L) cli::cli_abort("Estimating recruitment IID SD needs at least two process years.")
  if (rec$type == "ar1" && is.null(rec$phi) && n < 3L) cli::cli_abort("Estimating recruitment AR1 correlation needs at least three process years; supply phi.")
  if (!is.null(curve)) {
    if (curve$lag == 0L && any(dat$W[, 1L] * dat$P[, 1L] != 0)) {
      cli::cli_abort("Same-year SSB is circular when recruits contribute mature biomass. Use a positive lag.")
    }
    if (curve$lag == 0L && !is.null(dat$proj_settings$catch) &&
        (any(dat$spawn_time * dat$W * dat$P > 0) ||
         (!is.null(dat$plus_ages) && any(dat$spawn_time_plus * dat$W_plus_input * dat$P_plus_input > 0)))) {
      cli::cli_abort("Catch-controlled projections with spawning-time SSB and a zero-lag recruitment curve are circular. Use a positive recruitment lag.")
    }
    parent <- eligible - curve$lag
    possible <- rowSums(dat$W * dat$P) > 0
    if (!is.null(dat$plus_ages)) possible <- possible | rowSums(dat$W_plus_input * dat$P_plus_input) > 0
    if (any(!possible[parent])) cli::cli_abort("Parent SSB is zero in some stock-recruit years; supply valid weight and maturity or revise lag/years.")
  }
  design <- if (rec$integrated) matrix[historical, , drop = FALSE] - matrix[historical - 1L, , drop = FALSE] else matrix[historical, , drop = FALSE]
  if (!is.null(curve) && ncol(design) && qr(cbind(1, design))$rank < ncol(design) + 1L) {
    cli::cli_abort("Recruitment covariates duplicate the stock-recruit productivity baseline; remove constant or redundant columns.")
  }
  fixed_parameters <- ncol(design) + if (is.null(curve)) 0L else 2L
  if ((ncol(design) && qr(design)$rank < ncol(design)) ||
    fixed_parameters > n ||
    (type != "off" && is.null(rec$sd) && fixed_parameters >= n)) {
    cli::cli_abort("Recruitment fixed effects are redundant or saturated; simplify R_settings$mu_form.")
  }
  covariates <- setdiff(variables, "year")
  if (any(dat$is_proj) && length(covariates)) {
    future <- dat$projection_inputs$pop_covariates
    held <- covariates
    if (!is.null(future)) {
      supplied <- vapply(covariates, function(name) {
        any(future$age == min(dat$ages) & !is.na(future[[name]]))
      }, logical(1))
      held <- covariates[!supplied]
    }
    if (length(held)) cli::cli_inform("Recruitment projections hold terminal covariate values: {paste(held, collapse = ', ')}.")
  }
  dat$rec <- c(rec, list(
    matrix = matrix, eligible = eligible, historical = historical,
    boundary = seq_len(first - 1L), data = data, covariates = covariates,
    curve = curve, fixed_form = fixed_form,
    terms = terms, contrasts = contrasts, xlevels = xlevels
  ))
  dat
}

#' Recruitment formulas and stock-recruit relationships
#'
#' @description
#' Recruitment is the number of fish entering the youngest modeled age.
#' Use `R_settings$process` for annual fluctuations and `R_settings$mu_form`
#' for environmental effects or a relationship with spawning biomass. The
#' default `process = "rw", mu_form = NULL` retains the original random walk.
#'
#' @details
#' Choose `"iid"`, `"rw"`, `"ar1"` or `"arima"` in `process`; process markers and grouping
#' are not supported in recruitment mean formulas. Deterministic and stationary models require `mu_form`,
#' with `~ 1` for a constant baseline. Ordinary covariates are read from
#' `data$pop_covariates` at the youngest
#' modeled age; their values at older ages may be `NA`. Covariates refer to the
#' recruitment year. Construct lagged or standardized columns explicitly.
#' Covariate coefficients are estimated; `offset()` terms are not supported.
#' Supply future values at the youngest modeled age in rows with
#' `is_proj = TRUE`. With no supplied value, projections use the terminal
#' value. Registered latent covariates follow their process. See [prepare_tam()].
#' Add a centered [smooth][smooth_formulas] such as `s(temperature, k = 5)`
#' to model a nonlinear effect of an observed annual covariate on log median
#' recruitment. It can accompany a stock-recruit curve under deterministic
#' recruitment or with stationary residuals, including ARIMA with `d = 0`.
#' The smooth uses the eligible historical recruitment years to fit the
#' curve and evaluates it at each projected covariate value.
#'
#' `bh(ssb)` rises toward a plateau; `ricker(ssb)` can decline at high spawning
#' biomass. Either curve supports deterministic recruitment or stationary residuals. These curves describe
#' median recruitment, not the arithmetic mean, and use the model's existing
#' SSB at `data$maturity$spawn_time` (start-of-year by default) and supplied
#' weight/maturity units. Spawning timing may vary by year and age, changes
#' both reported and parent SSB, and defaults to terminal age-specific values
#' in projections.
#' With parent biomass \eqn{S_{y-\ell}}, their definitions are
#' \deqn{g_{BH}(S)=\alpha S/(1+\beta S),\qquad
#' g_{Ricker}(S)=\alpha S\exp(-\beta S),\quad \alpha,\beta>0.}
#' \deqn{\log R_y=\log g(S_{y-\ell})+
#' \mathbf{X}_{R,y}^{\top}\boldsymbol{\beta}_R+h_{R,y}+\eta_{R,y}.}
#' Here \eqn{h_{R,y}} is an optional structured predictor effect, such as a
#' penalized smooth; \eqn{\eta_{R,y}} is the recruitment process deviation.
#' The curve supplies its baseline, so the ordinary intercept is omitted.
#' IID residuals have variance \eqn{\sigma_R^2}. AR1 residuals obey
#' \eqn{\eta_{R,y}=\phi_R\eta_{R,y-1}+\epsilon_{R,y}}, with innovation variance
#' \eqn{\sigma_R^2} and stationary first variance
#' \eqn{\sigma_R^2/(1-\phi_R^2)}. No lognormal mean correction is applied.
#' Alpha has recruitment-number/SSB units; beta has inverse-SSB units.
#' Both are optimized on the log scale, independently of equilibrium assumptions.
#'
#' Without a curve, stationary models use
#' \eqn{\log R_y=\mathbf{X}_{R,y}^{\top}\boldsymbol{\beta}_R+h_{R,y}+\eta_{R,y}}.
#' A RW instead obeys
#' \deqn{\log R_y-\log R_{y-1}=
#' (\mathbf{X}_{R,y}-\mathbf{X}_{R,y-1})^{\top}\boldsymbol{\beta}_R+\epsilon_{R,y}.}
#' Constant columns cancel and are removed. `sd` is estimated unless supplied;
#' estimated AR1 correlation is positive, or a fixed `phi` in `[0, 1)` can be
#' supplied. See [formula_effects] for these process conventions, [dprocess()]
#' for the density and [process_residuals()] for the standardized innovations.
#'
#' With `process = "arima"`, supply `order = c(p, d, q)`. The process applies
#' to deviations from predicted log recruitment. With `d = 0` the first
#' eligible deviation has the stationary distribution. With `d = 1` the
#' first annual change starts at the preceding fitted recruitment level.
#' The same restrictions on mean terms and stock-recruit curves apply as for
#' a random walk. No drift is added automatically. See [tinyAM-model].
#'
#' With `process = "off"`, an explicit `mu_form` determines eligible recruitment
#' exactly, without an annual random state, process SD or residual density.
#' For example, `~ 1` gives constant recruitment after the boundary years;
#' `~ bh(ssb)` gives a deterministic stock-recruit curve. Supplied `sd` and
#' `phi` must be `NULL`. Parameter uncertainty and stochastic parent SSB can
#' still give uncertain recruitment; no direct recruitment noise is drawn.
#' An annual `factor(year)` or `as.factor(year)` effect is fitted only to eligible
#' historical years. Projections reuse its terminal historical coefficient rather
#' than introducing future-year coefficients. Numeric year trends continue to be
#' evaluated at the projected year.
#'
#' First-year `log_r0` and additional recruitment years whose parent SSB precedes
#' the modeled period (`log_r_init`) have no initial density. With
#' `R_settings$init = "free"` (default) they are fixed parameters; `"latent"`
#' integrates them through the Laplace approximation, independently of the
#' subsequent process, including `process = "off"`. There is no separate initial
#' SD. Process simulations condition on these states; joint uncertainty draws
#' can vary them. Later `log_r` values are absolute
#' random log states when the process is enabled; residuals are calculated
#' internally, without an additional
#' annual random-effect block. The relationship does not reconstruct pre-model
#' SSB. AR1 starts at the first eligible year with its stationary density.
#' A zero lag is allowed only when recruits contribute no mature biomass.
#' Changing recruitment age changes the default lag and boundary states.
#'
#' A converged fit does not establish that a curve's shape is well estimated.
#' Limited SSB variation, correlated covariates, and other population processes
#' can obscure the relationship. Inspect [check_tam()] and recovery simulations.
#'
#' @param ssb Use `ssb` or `S_total` for the model's annual spawning stock biomass.
#' @param lag Non-negative integer parent-year lag. `NULL` uses the youngest
#'   modeled age. SSB uses the supplied `data$maturity$spawn_time`, default zero.
#' @return Formula markers; direct calls raise an error.
#' @examples
#' list(process = "rw", mu_form = NULL)
#' list(process = "off", mu_form = ~1)
#' list(process = "off", mu_form = ~ bh(ssb))
#' list(process = "iid", mu_form = ~1)
#' list(process = "iid", mu_form = ~ bh(ssb))
#' list(process = "ar1", mu_form = ~ ricker(ssb, lag = 2))
#' list(process = "arima", order = c(2, 0, 0), mu_form = ~ 1)
#' list(process = "arima", order = c(0, 1, 1), mu_form = NULL)
#' # Add temperature to data$pop_covariates at the youngest modeled age, then use:
#' list(process = "iid", mu_form = ~ bh(ssb) + temperature)
#' # Runnable fitting examples are in inst/examples/example_recruitment.R.
#' @seealso [prepare_tam()], [fit_tam()], [sim_tam()], [check_tam()]
#' @name recruitment_formulas
#' @export
bh <- function(ssb, lag = NULL) {
  cli::cli_abort("bh() is a recruitment formula marker; use it in R_settings$mu_form.")
}

#' @rdname recruitment_formulas
#' @export
ricker <- function(ssb, lag = NULL) {
  cli::cli_abort("ricker() is a recruitment formula marker; use it in R_settings$mu_form.")
}

.rec_log_curve <- function(log_S_total, par, type) {
  density <- par$log_sr_beta + log_S_total
  par$log_sr_alpha + log_S_total - if (type == "bh") RTMB::logspace_add(0, density) else exp(density)
}

.rec_mean <- function(par, dat, R_effects = .mean_effects(par, dat, "R")) {
  mean <- if (ncol(dat$rec$matrix)) drop(dat$rec$matrix %*% par$rec_beta) else numeric(length(dat$years))
  if (length(dat$R_terms)) mean <- mean + R_effects$contribution
  mean
}

.rec_scale <- function(par, dat) {
  list(
    arima = .arima_parameters(par, dat, "R"),
    sd = if (dat$rec$type == "off") 0 else if (is.null(dat$rec$sd)) exp(par$log_sd_r) else dat$rec$sd,
    phi = switch(dat$rec$type,
      rw = 1,
      ar1 = if (is.null(dat$rec$phi)) plogis(par$logit_phi_r) else dat$rec$phi,
      0
    )
  )
}

# A walk needs the preceding level for its first increment. IID and AR1
# start at the first eligible year, after any stock-recruit lag.
.rec_deviations <- function(log_r, mean, rec, rows = rec$eligible) {
  if (rec$type == "rw" || isTRUE(rec$integrated)) rows <- c(rows[1L] - 1L, rows)
  matrix((log_r - mean)[rows], ncol = 1L)
}

.rec_nll <- function(log_r, mean, par, dat) {
  if (dat$rec$type == "off") return(0)
  eta_R <- .rec_deviations(log_r, mean, dat$rec)
  scale <- .rec_scale(par, dat)
  -.dprocess_scaled(eta_R, scale$sd, dat$rec$type, scale$phi, arima = scale$arima)
}

# One chronological population construction for estimation and simulation.
.population_states <- function(par, dat, Z, simulate = FALSE, initialize = FALSE,
                               F = NULL, M = NULL, F_by_fleet = NULL, log_F_by_fleet = NULL,
                               covariate_state = NULL, mortality_final = FALSE,
                               N_effects = .mean_effects(par, dat, "N", simulate),
                               R_effects = .mean_effects(par, dat, "R", simulate)) {
  "[<-" <- RTMB::ADoverload("[<-")
  T <- length(dat$years)
  A <- length(dat$ages)
  older <- 2:A
  log_N <- pred_log_N <- matrix(0, T, A, dimnames = list(year = dat$years, age = dat$ages))
  log_R <- numeric(T)
  log_R[1L] <- par$log_r0
  if (length(dat$rec$boundary) > 1L) log_R[dat$rec$boundary[-1L]] <- par$log_r_init
  if (dat$rec$type != "off") log_R[dat$rec$eligible] <- par$log_r
  log_N[, 1L] <- log_R
  eta_n_proj <- par[["eta_n_proj"]]
  if (dat$N_settings$process != "off") {
    state_rows <- if (is.null(eta_n_proj)) -1L else which(!dat$is_proj)[-1L]
    log_N[state_rows, older] <- par$log_n
  }
  n_process <- dat$N_settings$process
  n_type <- .process_type(n_process)
  n_cor <- .process_correlations(par, dat, "N")
  n_integrated <- .is_integrated(dat$N_settings)
  if (!is.null(eta_n_proj)) proj_rows <- which(dat$is_proj)
  initial <- switch(dat$N_settings$init,
    free = par$log_n0, latent = par$log_n0,
    mono = par$log_r0 - cumsum(par$d_n0),
    capped = par$log_r0 - par$d_n0
  )
  cohort_mean <- if (!is.null(par[["mu_n"]])) matrix(drop(dat$N_modmat %*% par[["mu_n"]]), T, A) else NULL
  if (length(dat$N_terms)) {
    smooth <- matrix(N_effects$contribution, T, A)
    cohort_mean <- if (is.null(cohort_mean)) smooth else cohort_mean + smooth
  }
  if (length(dat$covariate_terms$N) && !is.null(covariate_state)) {
    extra <- matrix(.covariate_predictor("N", par, dat, covariate_state, T * A), T, A)
    cohort_mean <- if (is.null(cohort_mean)) extra else cohort_mean + extra
  }
  eta_log_N <- matrix(0, T - 1L, A - 1L)
  if (simulate && n_type != "off" && !n_integrated) {
    eta_log_N <- .rprocess_scaled(eta_log_N, .process_sd(par, dat, "N"), n_process,
      n_cor$phi, n_cor$rho, n_cor$arima)
  }
  if (!is.null(eta_n_proj) && n_type == "arima") {
    n_filter <- .arima_filter(n_cor$arima, T - 1L - n_cor$arima$d)
  }
  W <- dat$W
  W_catch <- if (is.null(dat$W_catch)) W else dat$W_catch
  W_catch_by_fleet <- dat$W_catch_fleet
  P <- dat$P
  log_S_total <- numeric(T)
  fleet_targets <- is.matrix(dat$proj_settings$catch)
  log_F_multiplier <- if (fleet_targets) matrix(0, T, length(dat$fleets)) else numeric(T)
  S <- matrix(0, T, A, dimnames = dimnames(log_N))
  mean <- .rec_mean(par, dat, R_effects)
  if (length(dat$covariate_terms$R) && !is.null(covariate_state)) {
    mean <- mean + .covariate_predictor("R", par, dat, covariate_state, T)
  }
  all_slopes <- if (!mortality_final && !is.null(covariate_state)) .mortality_density_slopes(par, dat)
  density_effect <- NULL
  if (length(all_slopes)) {
    density_effect <- matrix(0, T, A, dimnames = dimnames(log_N))
    state_ages <- match(names(dat$M_settings$age_blocks), dat$ages)
    state_years <- if (dat$M_settings$process == "off") integer() else
      match(dat$M_settings$years, dat$years)
    rw <- .is_integrated(dat$M_settings)
    rw_anchor <- numeric(A)
    # Fitted absolute M states already contain their density effect. Simulated
    # RW states retain their supplied first level and accrue changes thereafter.
    adjusted_M <- function(y, effect, ages = seq_len(A)) {
      if (y %in% state_years) {
        if (!simulate || (rw && y == state_years[1L])) {
          effect[ages %in% state_ages] <- 0
        } else if (rw) effect <- effect - rw_anchor[ages]
      }
      M[y, ages] * exp(effect)
    }
    density_at_age <- function(y, ages = seq_len(A)) {
      effect <- numeric(length(ages))
      if (!is.null(slopes[["N"]])) effect <- effect + slopes[["N"]] * log_N[y, ages]
      if (!is.null(slopes[["B"]])) effect <- effect + slopes[["B"]] * (log_N[y, ages] + log(W[y, ages]))
      effect
    }
    density_for_year <- function(y) {
      effect <- density_at_age(y)
      if (!is.null(slopes$N_total)) {
        effect <- effect + slopes$N_total * .log_stock_totals(log_N[y, , drop = FALSE])
      }
      if (!is.null(slopes$B_total)) {
        effect <- effect + slopes$B_total * .log_stock_totals(
          log_N[y, , drop = FALSE], W[y, , drop = FALSE])
      }
      effect
    }
  }
  slopes <- all_slopes[!.initial_density_circular(dat, names(all_slopes))]
  if (dat$N_settings$init == "exp") {
    # Focal-age feedback is recursive, even though whole-stock totals
    # cannot be known until all initial ages have been populated.
    for (a in older - 1L) {
      z <- if (length(slopes)) F[1L, a] + adjusted_M(1L, density_at_age(1L, a), a) else Z[1L, a]
      log_N[1L, a + 1L] <- log_N[1L, a] - z
    }
  } else {
    log_N[1L, older] <- initial
  }
  log_mu_R <- log_pred_R <- mean
  u <- numeric(T)
  scale <- .rec_scale(par, dat)
  if (dat$rec$type == "arima") {
    rec_filter <- .arima_filter(scale$arima, length(dat$rec$eligible))
    if (dat$rec$integrated) u[1L] <- log_R[1L] - mean[1L]
  }
  if (!is.null(dat$plus_ages)) {
    B <- length(dat$plus_ages)
    log_N_plus <- matrix(0, T, B, dimnames = list(year = dat$years, age = dat$plus_ages))
  }
  for (y in seq_len(T)) {
    if (y > 1L) {
      slopes <- all_slopes
      pred_log_N[y, older] <- log_N[y - 1L, older - 1L] - Z[y - 1L, older - 1L]
      pred_log_N[y, A] <- RTMB::logspace_add(pred_log_N[y, A], log_N[y - 1L, A] - Z[y - 1L, A])
      if (!is.null(cohort_mean)) pred_log_N[y, older] <- pred_log_N[y, older] + cohort_mean[y, older]
      if (simulate && n_integrated && y == 2L) {
        eta_log_N[1L, ] <- par$log_n[1L, ] - pred_log_N[y, older]
        eta_log_N <- .rprocess_scaled(eta_log_N, .process_sd(par, dat, "N"), n_process,
          n_cor$phi, n_cor$rho, n_cor$arima)
      }
      if (dat$N_settings$process == "off" || simulate) {
        log_N[y, older] <- pred_log_N[y, older] + eta_log_N[y - 1L, ]
      } else if (!is.null(eta_n_proj) && dat$is_proj[y]) {
        deviation <- eta_n_proj[y - proj_rows[1L] + 1L, ]
        if (n_type == "arima") {
          # Catch control parameterizes future N by prediction errors in
          # annual SD units. Condition on all earlier deviations, including
          # previous forecast years, before solving this year's catch.
          i <- y - 1L - n_cor$arima$d
          deviation <- .arima_predict(n_filter, i, eta_log_N, y - 1L) +
            n_filter$scale[i] * deviation
        } else if (n_type != "iid") {
          deviation <- deviation + n_cor$phi * (log_N[y - 1L, older] - pred_log_N[y - 1L, older])
        }
        log_N[y, older] <- pred_log_N[y, older] + deviation
      }
      if (!simulate && !is.null(eta_n_proj) && n_type == "arima") {
        eta_log_N[y - 1L, ] <- log_N[y, older] - pred_log_N[y, older]
      }
    }
    if (!is.null(dat$plus_ages)) {
      if (y == 1L) {
        # The initial shares use the same terminal Z as the first cohort transition.
        z <- if (length(slopes)) F[1L, A] + adjusted_M(1L, density_for_year(1L)[A], A) else Z[1L, A]
        components <- -(seq_len(B) - 1L) * z
        components[-B] <- components[-B] + log(-expm1(-z))
      } else {
        components <- c(log_N[y - 1L, A - 1L] - Z[y - 1L, A - 1L], log_N_plus[y - 1L, -B] - Z[y - 1L, A])
        components[B] <- RTMB::logspace_add(components[B], log_N_plus[y - 1L, B] - Z[y - 1L, A])
      }
      shares <- components - Reduce(RTMB::logspace_add, components)
      log_N_plus[y, ] <- log_N[y, A] + shares
      W[y, A] <- sum(exp(shares) * dat$W_plus_input[y, ])
      catch_input <- if (is.null(dat$W_catch_plus_input)) dat$W_plus_input else dat$W_catch_plus_input
      W_catch[y, A] <- sum(exp(shares) * catch_input[y, ])
      if (dat$has_fleet) for (f in dat$fleets) {
        column <- which(dat$F_columns$fleet == f & dat$F_columns$age == max(dat$ages))
        W_catch_by_fleet[y, column] <- sum(exp(shares) * dat$W_catch_plus_fleet[[f]][y, ])
      }
      P[y, A] <- if (all(dat$W_plus_input[y, ] == 0)) {
        0
      } else {
        sum(exp(shares) * dat$W_plus_input[y, ] * dat$P_plus_input[y, ]) / W[y, A]
      }
    }
    if (y %in% dat$rec$eligible) {
      if (!is.null(dat$rec$curve)) {
        parent <- y - dat$rec$curve$lag
        parent_ssb <- if (parent == y) {
          # Mature ages' January numbers are available before this year's
          # recruitment, which cannot itself contribute to zero-lag parent SSB.
          parent_Z <- Z[y, ]
          if (!is.null(slopes[["N"]]) || !is.null(slopes[["B"]])) {
            parent_Z <- F[y, ] + adjusted_M(y, density_at_age(y))
          }
          log(sum(.ssb_contributions(exp(log_N[y, ]), W[y, ], P[y, ], parent_Z, dat,
            if (!is.null(dat$plus_ages)) exp(log_N_plus[y, ]) else NULL,
            year = y
          )))
        } else {
          log_S_total[parent]
        }
        log_mu_R[y] <- mean[y] + .rec_log_curve(parent_ssb, par, dat$rec$curve$type)
      }
      i <- y - dat$rec$eligible[1L] + 1L
      log_pred_R[y] <- switch(dat$rec$type,
        off = log_mu_R[y],
        rw = log_R[y - 1L] + mean[y] - mean[y - 1L],
        iid = log_mu_R[y],
        arima = log_mu_R[y] + .arima_predict(rec_filter, i, u, y),
        ar1 = log_mu_R[y] + if (y == dat$rec$eligible[1L]) 0 else scale$phi * u[y - 1L]
      )
      if (dat$rec$type == "off" || simulate || initialize) {
        sd <- if (dat$rec$type == "ar1" && y == dat$rec$eligible[1L]) scale$sd / sqrt(1 - scale$phi^2) else scale$sd
        if (dat$rec$type == "arima") sd <- sd * rec_filter$scale[i]
        log_R[y] <- if (simulate && dat$rec$type != "off") stats::rnorm(1L, log_pred_R[y], sd) else log_pred_R[y]
        log_N[y, 1L] <- log_R[y]
      }
      u[y] <- log_R[y] - log_mu_R[y]
    }
    if (length(slopes)) {
      effect <- density_for_year(y)
      density_effect[y, ] <- effect
      M[y, ] <- adjusted_M(y, effect)
      if (simulate && rw && y == state_years[1L]) {
        rw_anchor[state_ages] <- effect[state_ages]
      }
      Z[y, ] <- F[y, ] + M[y, ]
    }
    if (y == 1L) pred_log_N[1L, older] <- log_N[1L, older - 1L] - Z[1L, older - 1L]
    solve_catch <- !mortality_final && dat$is_proj[y] && !is.null(dat$proj_settings$catch) && !is.null(F)
    if (solve_catch && fleet_targets) {
      terminal <- max(which(!dat$is_proj))
      target <- stats::setNames(dat$proj_settings$catch[as.character(dat$years[y]), ], dat$fleets)
      reference <- matrix(F_by_fleet[terminal, ], A)
      k <- .solve_fleet_catch(target, exp(log_N[y, ]), matrix(W_catch_by_fleet[y, ], A),
        reference, M[y, ], dat$years[y], base::matrix(dat$F_settings$state_index > 0L, A))
      rates <- reference * rep(k, each = A)
      F_by_fleet[y, ] <- rates
      F[y, ] <- rowSums(rates)
      log_F_multiplier[y, ] <- log(k + (target == 0))
      Z[y, ] <- F[y, ] + M[y, ]
    } else if (solve_catch) {
      terminal <- max(which(!dat$is_proj))
      active <- if (dat$has_fleet) base::rowSums(base::matrix(dat$F_settings$state_index > 0L, A)) > 0L else
        dat$F_settings$state_index > 0L
      target_weight <- W_catch[y, ]
      if (!is.null(F_by_fleet)) {
        if (is.null(log_F_by_fleet)) {
          weighted <- rowSums(matrix(W_catch_by_fleet[y, ] * F_by_fleet[terminal, ], A))
          target_weight <- weighted / (F[terminal, ] + !active)
        } else {
          target_weight <- numeric(A)
          for (a in which(active)) {
            columns <- which(dat$F_columns$age == dat$ages[a] & dat$F_settings$state_index > 0L)
            rates <- log_F_by_fleet[terminal, columns]
            total <- Reduce(RTMB::logspace_add, lapply(seq_along(rates), function(j) rates[j]))
            target_weight[a] <- sum(exp(rates - total) * W_catch_by_fleet[y, columns])
          }
        }
      }
      k <- .solve_catch(dat$proj_settings$catch[as.character(dat$years[y])],
        exp(log_N[y, ]), target_weight, F[terminal, ], M[y, ], dat$years[y], active = active)
      F[y, ] <- k * F[terminal, ]
      log_F_multiplier[y] <- log(k + as.integer(dat$proj_settings$catch[as.character(dat$years[y])] == 0))
      if (!is.null(F_by_fleet)) F_by_fleet[y, ] <- k * F_by_fleet[terminal, ]
      Z[y, ] <- F[y, ] + M[y, ]
    }
    S[y, ] <- .ssb_contributions(exp(log_N[y, ]), W[y, ], P[y, ], Z[y, ], dat,
      if (!is.null(dat$plus_ages)) exp(log_N_plus[y, ]) else NULL,
      year = y
    )
    log_S_total[y] <- log(sum(S[y, ]))
  }
  if (simulate && !is.null(eta_n_proj)) {
    eta_n_proj[,] <- eta_log_N[proj_rows - 1L, , drop = FALSE]
    if (n_type == "arima") {
      errors <- .arima_errors(eta_log_N, n_filter, n_cor$arima$d)
      eta_n_proj[,] <- errors[proj_rows - 1L - n_cor$arima$d, , drop = FALSE]
    } else if (n_type != "iid") {
      eta_n_proj[,] <- eta_n_proj - n_cor$phi * eta_log_N[proj_rows - 2L, , drop = FALSE]
    }
  }
  names(log_R) <- dat$years
  list(
    log_N = log_N, pred_log_N = pred_log_N, log_R = log_R,
    log_mu_R = log_mu_R, log_pred_R = log_pred_R,
    eta_R = log_R - log_pred_R, eta_R_state = u,
    W = W, W_catch = W_catch, P = P, S = S,
    N_plus = if (!is.null(dat$plus_ages)) exp(log_N_plus) else NULL,
    F = F, M = M, density_effect = density_effect, Z = Z, F_by_fleet = F_by_fleet, W_catch_by_fleet = W_catch_by_fleet,
    log_F_multiplier = log_F_multiplier, eta_n_proj = eta_n_proj
  )
}

.rec_process_advisories <- function(dat) {
  out <- data.frame(issue = character(), detail = character())
  rec <- dat$rec
  if (!is.null(rec) && rec$type != "off" && (rec$type != "rw" || ncol(rec$matrix) || !is.null(rec$curve)) &&
    length(rec$historical) < 5L && (is.null(rec$sd) || (rec$type == "ar1" && is.null(rec$phi)))) {
    out <- rbind(out, data.frame(
      issue = "recruitment_support", detail =
        "Fewer than five historical recruitment process years inform estimated SD/correlation. Consider a simpler formula or externally supported sd/phi."
    ))
  }
  out
}

.initialize_rec_curve <- function(par, dat, initialize_states = FALSE) {
  state <- .covariate_process(par, dat)$state
  mean_M <- matrix(
    dat$log_mu_supplied_m + drop(dat$M_modmat %*% if (is.null(par$mu_m)) dat$mu_m else par$mu_m) +
      .mean_effects(par, dat, "M")$contribution,
    length(dat$years), length(dat$ages),
    dimnames = list(dat$years, dat$ages)
  )
  if (length(dat$covariate_terms$M)) mean_M[] <- mean_M +
    .covariate_predictor("M", par, dat, state, length(mean_M))
  M <- exp(mean_M)
  if (!is.null(par[["log_m"]])) {
    M[rownames(par[["log_m"]]), names(dat$M_settings$age_blocks)] <-
      exp(par[["log_m"]][, dat$M_settings$age_blocks, drop = FALSE])
  }
  F <- matrix(0, length(dat$years), length(dat$ages))
  log_mu_f <- if (is.null(par$log_mu_f)) dat$log_mu_f else par$log_mu_f
  if (dat$has_fleet) {
    rates <- .F_matrix(drop(dat$F_modmat %*% log_mu_f) + .mean_effects(par, dat, "F")$contribution, dat)
    if (length(dat$covariate_terms$F)) rates[] <- rates +
      .covariate_predictor("F", par, dat, state, length(rates))
    index <- dat$F_settings$state_index
    if (dat$F_settings$process != "off") rates[!dat$is_proj, index > 0L] <- par$log_f[, index[index > 0L], drop = FALSE]
    rates <- exp(rates); rates[, index == 0L] <- 0
    F <- .F_total(rates, dat)
  } else if (dat$F_settings$process == "off") {
    mean <- matrix(drop(dat$F_modmat %*% log_mu_f) + .mean_effects(par, dat, "F")$contribution, length(dat$years), length(dat$ages))
    if (length(dat$covariate_terms$F)) mean[] <- mean +
      .covariate_predictor("F", par, dat, state, length(mean))
    F[!dat$is_proj, ] <- exp(mean[!dat$is_proj, , drop = FALSE])
  } else {
    index <- dat$F_settings$state_index
    if (is.null(index)) index <- seq_along(dat$ages)
    F[!dat$is_proj, index > 0L] <- exp(par$log_f[, index[index > 0L], drop = FALSE])
  }
  if (!dat$has_fleet && .f_blocked(dat)) F[, dat$ages < min(dat$F_settings$age_breaks)] <- 0
  if (any(dat$is_proj)) {
    previous <- rep(max(which(!dat$is_proj)), sum(dat$is_proj))
    k <- dat$proj_settings$F_mult
    if (is.matrix(k)) {
      rates[dat$is_proj, ] <- rates[previous, , drop = FALSE] * k[, dat$F_columns$fleet, drop = FALSE]
      F <- .F_total(rates, dat)
    } else {
      if (is.null(k)) k <- rep(1, sum(dat$is_proj))
      F[dat$is_proj, ] <- sweep(F[previous, , drop = FALSE], 1L, k, `*`)
    }
  }
  # Calibration uses terminal F for starting projections. The fitted objective
  # subsequently enforces any catch target using its current population states.
  dat$proj_settings$catch <- NULL
  initial <- .population_states(par, dat, F + M, F = F, M = M, covariate_state = state)
  i <- dat$rec$eligible[1L] - dat$rec$curve$lag
  S_total <- sum(initial$S[i, ])
  par$log_sr_beta <- -log(S_total)
  baseline <- .rec_mean(par, dat)
  if (length(dat$covariate_terms$R)) baseline <- baseline +
    .covariate_predictor("R", par, dat, state, length(baseline))
  par$log_sr_alpha <- par$log_r0 - baseline[dat$rec$eligible[1L]] - log(S_total) +
    if (dat$rec$curve$type == "bh") log(2) else 1
  if (initialize_states && dat$rec$type != "off") par$log_r[] <-
    .population_states(par, dat, F + M, initialize = TRUE, F = F, M = M,
      covariate_state = state)$log_R[dat$rec$eligible]
  par
}

# Historical recruitment years only. Keep invalid SSB values visible in pairs.
.rec_parent_ssb <- function(fit) {
  historical <- !fit$dat$is_proj[fit$dat$rec$eligible]
  ssb <- exp(fit$rep$rec_log_parent[historical])
  invalid <- sum(!is.finite(ssb) | ssb <= 0)
  list(ssb = ssb, invalid = invalid, valid = length(ssb) > 0L && invalid == 0L)
}

.rec_fit_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  rec <- fit$dat$rec
  if (is.null(rec)) {
    return(out)
  }
  if (!is.null(rec$curve)) {
    parent <- .rec_parent_ssb(fit)
    if (parent$valid && max(parent$ssb) / min(parent$ssb) < 2) {
      out <- rbind(out, data.frame(
        issue = "stock_recruit_support", detail =
          "Fitted parent SSB varies by less than a factor of two. Stock-recruit curve shape may be weakly supported; examine uncertainty and covariate sensitivity."
      ))
    }
  }
  if (!is.null(rec$curve) || rec$type == "arima") {
    e <- fit$rep$rec_innovation[!fit$dat$is_proj[rec$eligible]]
    if (rec$type == "ar1") e <- e[-1L]
    if (rec$type == "arima") {
      order <- fit$dat$R_settings$order
      e <- e[seq_along(e) > max(order[c(1L, 3L)])]
    }
    if (length(e) >= 15L && all(is.finite(e)) && stats::sd(e) > 0 &&
      abs(stats::cor(e[-length(e)], e[-1L])) > .5) {
      out <- rbind(out, data.frame(
        issue = "recruitment_innovation_correlation", detail =
          "Adjacent recruitment innovations remain strongly correlated. Inspect recruitment residuals and compare alternative processes."
      ))
    }
  }
  sdr <- fit[["sdrep"]]
  if (!is.list(sdr) || !isTRUE(sdr$pdHess)) {
    return(out)
  }
  p <- sdr$par.fixed
  se <- sqrt(pmax(0, diag(sdr$cov.fixed)))
  if (!is.null(rec$curve)) {
    i <- which(names(p) %in% c("log_sr_alpha", "log_sr_beta"))
    if (any(2 * stats::qnorm(.975) * se[i] > log(10), na.rm = TRUE)) {
      out <- rbind(out, data.frame(
        issue = "stock_recruit_uncertainty", detail =
          "A stock-recruit parameter's 95% interval spans more than tenfold. Curve shape is weakly estimated; compare simpler recruitment models before interpreting density dependence."
      ))
    }
  }
  i <- which(names(p) == "logit_phi_r")
  if (length(i) && is.finite(se[i]) && diff(stats::plogis(p[i] + c(-1, 1) * stats::qnorm(.975) * se[i])) > .5) {
    out <- rbind(out, data.frame(
      issue = "recruitment_AR1_uncertainty", detail =
        "The recruitment AR1 correlation interval spans more than 0.5. Persistence is imprecise; compare IID recruitment or an externally supported phi."
    ))
  }
  out
}
