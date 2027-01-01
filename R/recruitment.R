# Normalize wrappers and explicit types before building the recruitment design.
.recruitment_curve <- function(x, env, age) {
  name <- .formula_call_name(x)
  marker <- get(name, mode = "function")
  args <- tryCatch(as.list(match.call(marker, x))[-1L], error = function(e) {
    cli::cli_abort("Invalid {name}() arguments. {conditionMessage(e)}")
  })
  if (!identical(.stock_quantity_name(args$ssb), "S_total")) {
    cli::cli_abort("{name}() must use S_total or ssb, the modeled annual spawning stock biomass.")
  }
  lag <- tryCatch(eval(args$lag, env), error = function(e) NA_real_)
  if (is.null(lag)) lag <- age
  if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) || lag < 0 ||
      lag != floor(lag) || lag > .Machine$integer.max) {
    cli::cli_abort("Stock-recruit lag must be one non-negative integer.")
  }
  variant <- if (name %in% names(.recruitment_wrappers)) {
    .recruitment_wrappers[[name]]
  } else if ("type" %in% names(args)) {
    tryCatch(eval(args$type, env), error = function(e) NA_character_)
  } else "standard"
  if (!is.character(variant) || length(variant) != 1L ||
      !variant %in% c("standard", .recruitment_wrappers)) {
    cli::cli_abort('{name}() type must be "standard", "sigmoid" or "saturating".')
  }
  curve <- list(type = sub("^(sig|sat)_", "", name), lag = as.integer(lag), variant = unname(variant))
  control <- switch(curve$variant, sigmoid = "shape", saturating = "x50", NULL)
  unused <- setdiff(intersect(names(args), c("shape", "x50")), control)
  if (length(unused)) cli::cli_abort("{name}() with type '{variant}' does not accept {unused}.")
  if (length(control)) curve[control] <- list(.response_control(args[[control]], env, control))
  curve
}

# This list also determines the number of free coefficients in the design check.
.rec_curve_parameters <- function(curve) {
  if (is.null(curve)) return(list())
  p <- list(log_sr_beta = 0, log_sr_alpha = 0)
  if (curve$variant == "sigmoid" && is.null(curve$shape)) p$log_sr_shape <- 0
  if (curve$variant == "saturating") {
    p$sr_effect <- 0.1
    if (is.null(curve$x50)) p$log_sr_x50 <- 0
  }
  p
}

# Recruitment residuals act on absolute log recruitment, not additional states.
.parse_recruitment <- function(dat) {
  settings <- dat$R_settings
  if (!is.character(settings$init) || length(settings$init) != 1L ||
      is.na(settings$init) || !settings$init %in% .model_feature_choices$R_init) {
    cli::cli_abort("R_settings$init must be 'free' or 'latent'.")
  }
  type <- settings$process
  if (!is.character(type) || length(type) != 1L || is.na(type) ||
    !type %in% .model_feature_choices$R_process) {
    cli::cli_abort("R_settings$process must be 'off', 'rw', 'iid', or 'ar1'.")
  }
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
    type = type, sd = fixed(settings$sd, "sd"),
    phi = fixed(settings$phi, "phi", 1, TRUE)
  )
  form <- settings$mu_form
  if (.contains_q_power(form)) cli::cli_abort("q_power() is only supported in index_settings$q_form.")
  if (is.null(form)) {
    if (type != "rw") cli::cli_abort("R_settings$mu_form is required for deterministic or IID/AR1 recruitment. Use ~ 1 for a constant mean.")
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
    if (type %in% .recruitment_markers) {
      curves[[length(curves) + 1L]] <<- .recruitment_curve(x, environment(form), min(dat$ages))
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
        (.formula_call_name(z) %in% c("iid", "rw", "ar1", .recruitment_markers) ||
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
  if (!is.null(curve) && rec$type == "rw") cli::cli_abort("Stock-recruit curves currently support IID or AR1 residuals, not RW residuals.")
  fixed_form <- form
  fixed_form[[2L]] <- if (is.null(ordinary)) 1 else ordinary
  data <- .population_data(dat, fixed_form, "R_settings$mu_form")
  data <- data[data$age == min(dat$ages), , drop = FALSE]
  data <- data[match(dat$years, data$year), , drop = FALSE]
  data$is_proj <- dat$is_proj
  biology <- dat$obs$maturity[dat$obs$maturity$age == min(dat$ages), , drop = FALSE]
  rownames(data) <- rownames(biology)[match(dat$years, biology$year)]
  variables <- .formula_input_variables(fixed_form)
  if (any(variables %in% c("ssb", "S_total"))) cli::cli_abort("Use modeled spawning stock biomass inside a stock-recruit curve such as bh() or ricker(). Supply other annual covariates explicitly.")
  if (any(!variables %in% names(data))) cli::cli_abort("Recruitment covariates must be columns of data$pop_covariates at the youngest modeled age.")
  first <- if (is.null(curve)) 2L else max(2L, curve$lag + 1)
  if (first > sum(!dat$is_proj)) cli::cli_abort("No historical recruitment years with available parents remain; shorten lag or extend modeled years.")
  eligible <- seq.int(first, length(dat$years))
  historical <- eligible[!dat$is_proj[eligible]]
  active <- seq_along(dat$years) %in% eligible
  past <- active & !dat$is_proj
  smooth <- .population_smooth_design(fixed_form, data, past, active, "R", type)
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
  if (rec$type == "rw") {
    constant <- vapply(seq_len(ncol(matrix)), function(j) all(diff(matrix[!dat$is_proj, j]) == 0), logical(1))
    removed <- colnames(matrix)[constant & colnames(matrix) != "(Intercept)"]
    if (length(removed)) cli::cli_warn("Constant recruitment RW covariates cancel from increments and are removed: {paste(removed, collapse = ', ')}.")
    matrix <- matrix[, !constant, drop = FALSE]
  }
  n <- length(historical)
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
  design <- if (rec$type == "rw") matrix[historical, , drop = FALSE] - matrix[historical - 1L, , drop = FALSE] else matrix[historical, , drop = FALSE]
  if (!is.null(curve) && ncol(design) && qr(cbind(1, design))$rank < ncol(design) + 1L) {
    cli::cli_abort("Recruitment covariates duplicate the stock-recruit productivity baseline; remove constant or redundant columns.")
  }
  fixed_parameters <- ncol(design) + length(.rec_curve_parameters(curve))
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
#' Choose `"iid"`, `"rw"`, or `"ar1"` in `process`; process markers and grouping
#' are not supported in recruitment mean formulas. Off/IID/AR1 require `mu_form`,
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
#' recruitment or with IID or AR1 residuals.
#' The smooth uses the eligible historical recruitment years to fit the
#' curve and evaluates it at each projected covariate value.
#'
#' Use `bh(ssb)` for Beverton-Holt or `ricker(ssb)` for Ricker.
#' Both describe median recruitment at parent spawning biomass \eqn{S}
#' using the supplied spawning times, weights and maturity. They support
#' deterministic recruitment or IID/AR1 residuals. For the standard curves
#' the effective input is \eqn{S^* = S}.
#' \deqn{g_{BH}(S^*)=\frac{\alpha S^*}{1+\beta S^*},\quad
#' g_{Ricker}(S^*)=\alpha S^*\exp(-\beta S^*),\quad \alpha,\beta>0.}
#' On the effective biomass scale, \eqn{1/\beta} locates the Beverton-Holt
#' half-plateau or the Ricker peak. The Beverton-Holt plateau is
#' \eqn{\alpha/\beta}.
#'
#' `r lifecycle::badge("experimental")` The sigmoid and saturating options
#' modify effective input before either family applies density regulation.
#' The model retains actual SSB for reporting and parent-year pairing.
#'
#' * `sig_bh(ssb)` and `sig_ricker(ssb)` select `type = "sigmoid"`.
#'   \deqn{S^* = (\beta S)^\gamma / \beta,\quad \gamma>0.}
#'   At shape one the standard curve is recovered. Above one, recruitment
#'   per unit of SSB approaches zero as SSB falls to zero. Below one it
#'   increases at low SSB. The Ricker exponent also uses effective SSB.
#' * `sat_bh(ssb)` and `sat_ricker(ssb)` select `type = "saturating"`.
#'   \deqn{S^* = S\exp\{-b_R H_R/(H_R+S)\},\quad H_R>0.}
#'   At `x50` (\eqn{H_R}), the log multiplier is \eqn{-b_R/2}.
#'   Positive \eqn{b_R} reduces effective input at low SSB. At zero the
#'   standard curve is recovered and the midpoint is unidentified.
#'   The limiting low-SSB slope is \eqn{\alpha\exp(-b_R)} before covariates.
#'   A response in recruitment or [natural mortality][density_dependent()]
#'   alone does not establish a population recovery threshold.
#'
#' For a stock-recruit curve with lag \eqn{\ell},
#' \deqn{\log R_y=\log g(S^*_{y-\ell})+
#' \mathbf{X}_{R,y}^{\top}\boldsymbol{\beta}_R+h_{R,y}+\eta_{R,y}.}
#' Here \eqn{h_{R,y}} is an optional structured predictor effect, such as a
#' penalized smooth; \eqn{\eta_{R,y}} is the recruitment process deviation.
#' The curve supplies its baseline, so the ordinary intercept is omitted.
#' IID residuals have variance \eqn{\sigma_R^2}. AR1 residuals obey
#' \eqn{\eta_{R,y}=\phi_R\eta_{R,y-1}+\epsilon_{R,y}}, with innovation variance
#' \eqn{\sigma_R^2} and stationary first variance
#' \eqn{\sigma_R^2/(1-\phi_R^2)}. No lognormal mean correction is applied.
#' Alpha has recruitment-number/SSB units and beta has inverse-SSB units.
#' Positive parameters are estimated on log scales. An estimated shape
#' starts at one. Shape and the signed coefficient \eqn{b_R} are dimensionless.
#' See `fit$fixed_par` for `sr_shape`, `sr_effect` and `sr_x50` when estimated.
#' Fix midpoints for sensitivity analyses when low biomass is poorly sampled.
#'
#' Without a curve, IID/AR1 use
#' \eqn{\log R_y=\mathbf{X}_{R,y}^{\top}\boldsymbol{\beta}_R+h_{R,y}+\eta_{R,y}}.
#' A RW instead obeys
#' \deqn{\log R_y-\log R_{y-1}=
#' (\mathbf{X}_{R,y}-\mathbf{X}_{R,y-1})^{\top}\boldsymbol{\beta}_R+\epsilon_{R,y}.}
#' Constant columns cancel and are removed. `sd` is estimated unless supplied;
#' estimated AR1 correlation is positive, or a fixed `phi` in `[0, 1)` can be
#' supplied. See [formula_effects] for these process conventions, [dprocess()]
#' for the density and [process_residuals()] for the standardized innovations.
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
#' Limited observations at low SSB, correlated covariates and other population
#' processes can obscure the relationship. Compare alternative residual
#' processes and examine shape uncertainty before inferring depensation.
#' Inspect [check_tam()] and recovery simulations.
#'
#' @param ssb Use `ssb` or `S_total` for the model's annual spawning stock biomass.
#' @param lag Non-negative integer parent-year lag. `NULL` uses the youngest
#'   modeled age. SSB uses the supplied `data$maturity$spawn_time`, default zero.
#' @param type One of `"standard"`, `"sigmoid"` or `"saturating"`.
#' @param shape For the sigmoid variant, a positive exponent or `NULL` to
#'   estimate it.
#' @param x50 For the saturating variant, a positive midpoint in parent SSB
#'   units or `NULL` to estimate it.
#' @return Formula markers; direct calls raise an error.
#' @examples
#' list(process = "rw", mu_form = NULL)
#' list(process = "off", mu_form = ~1)
#' list(process = "off", mu_form = ~ bh(ssb))
#' list(process = "iid", mu_form = ~1)
#' list(process = "iid", mu_form = ~ bh(ssb))
#' list(process = "iid", mu_form = ~ sig_bh(ssb))
#' list(process = "iid", mu_form = ~ bh(ssb, type = "sigmoid"))
#' list(process = "iid", mu_form = ~ sig_ricker(ssb, shape = 1.5))
#' list(process = "iid", mu_form = ~ sat_bh(ssb, x50 = 50000))
#' list(process = "iid", mu_form = ~ sat_ricker(ssb))
#' list(process = "ar1", mu_form = ~ sig_bh(ssb, lag = 2, shape = 2))
#' list(process = "ar1", mu_form = ~ ricker(ssb, lag = 2))
#' # Add temperature to data$pop_covariates at the youngest modeled age, then use:
#' list(process = "iid", mu_form = ~ bh(ssb) + temperature)
#' # Runnable fitting examples are in inst/examples/example_recruitment.R.
#' @seealso [prepare_tam()], [fit_tam()], [sim_tam()], [check_tam()]
#' @name recruitment_formulas
#' @export
bh <- function(ssb, lag = NULL, type = "standard", shape = NULL, x50 = NULL) {
  .formula_marker_error("bh")
}

#' @rdname recruitment_formulas
#' @export
ricker <- function(ssb, lag = NULL, type = "standard", shape = NULL, x50 = NULL) {
  .formula_marker_error("ricker")
}

#' @rdname recruitment_formulas
#' @export
sig_bh <- function(ssb, lag = NULL, shape = NULL) .formula_marker_error("sig_bh")

#' @rdname recruitment_formulas
#' @export
sig_ricker <- function(ssb, lag = NULL, shape = NULL) .formula_marker_error("sig_ricker")

#' @rdname recruitment_formulas
#' @export
sat_bh <- function(ssb, lag = NULL, x50 = NULL) .formula_marker_error("sat_bh")

#' @rdname recruitment_formulas
#' @export
sat_ricker <- function(ssb, lag = NULL, x50 = NULL) .formula_marker_error("sat_ricker")

.rec_log_input <- function(log_S, par, curve) {
  if (curve$variant == "saturating") {
    log_H <- if (is.null(curve$x50)) par$log_sr_x50 else log(curve$x50)
    return(log_S - par$sr_effect * .saturating_fraction(log_H, log_S))
  }
  if (curve$variant == "sigmoid") {
    shape <- if (is.null(curve$shape)) exp(par$log_sr_shape) else curve$shape
    return(log_S + (shape - 1) * (par$log_sr_beta + log_S))
  }
  log_S
}

.rec_log_curve <- function(log_S, par, curve) {
  input <- .rec_log_input(log_S, par, curve)
  density <- par$log_sr_beta + input
  if (curve$type == "ricker") return(par$log_sr_alpha + input - exp(density))
  par$log_sr_alpha + input - RTMB::logspace_add(0, density)
}

.rec_mean <- function(par, dat, R_effects = .mean_effects(par, dat, "R")) {
  mean <- if (ncol(dat$rec$matrix)) drop(dat$rec$matrix %*% par$rec_beta) else numeric(length(dat$years))
  if (length(dat$R_terms)) mean <- mean + R_effects$contribution
  mean
}

.rec_scale <- function(par, dat) {
  list(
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
  if (rec$type == "rw") rows <- c(rows[1L] - 1L, rows)
  matrix((log_r - mean)[rows], ncol = 1L)
}

.rec_nll <- function(log_r, mean, par, dat) {
  if (dat$rec$type == "off") return(0)
  eta_R <- .rec_deviations(log_r, mean, dat$rec)
  scale <- .rec_scale(par, dat)
  -.dprocess_scaled(eta_R, scale$sd, dat$rec$type, scale$phi)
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
  if (simulate && n_type %in% c("iid", "ar1")) {
    eta_log_N <- .rprocess_scaled(eta_log_N, .process_sd(par, dat, "N"), n_process, n_cor$phi, n_cor$rho)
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
  all_density <- if (!mortality_final && !is.null(covariate_state)) .mortality_density_responses(par, dat)
  density_effect <- NULL
  if (length(all_density)) {
    density_effect <- matrix(0, T, A, dimnames = dimnames(log_N))
    state_ages <- match(names(dat$M_settings$age_blocks), dat$ages)
    state_years <- if (dat$M_settings$process == "off") integer() else
      match(dat$M_settings$years, dat$years)
    rw <- .process_type(dat$M_settings$process) == "rw"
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
      if (!is.null(density[["N"]])) effect <- effect +
        .mortality_density_effect(density[["N"]], log_N[y, ages], covariate_state, y)
      if (!is.null(density[["B"]])) effect <- effect +
        .mortality_density_effect(density[["B"]], log_N[y, ages] + log(W[y, ages]), covariate_state, y)
      effect
    }
    density_for_year <- function(y) {
      effect <- density_at_age(y)
      if (!is.null(density$N_total)) {
        total <- .log_stock_totals(log_N[y, , drop = FALSE])
        effect <- effect + .mortality_density_effect(density$N_total, total, covariate_state, y)
      }
      if (!is.null(density$B_total)) {
        total <- .log_stock_totals(log_N[y, , drop = FALSE], W[y, , drop = FALSE])
        effect <- effect + .mortality_density_effect(density$B_total, total, covariate_state, y)
      }
      effect
    }
  }
  density <- all_density[!.initial_density_circular(dat, names(all_density))]
  if (dat$N_settings$init == "exp") {
    # Focal-age feedback is recursive, even though whole-stock totals
    # cannot be known until all initial ages have been populated.
    for (a in older - 1L) {
      z <- if (length(density)) F[1L, a] + adjusted_M(1L, density_at_age(1L, a), a) else Z[1L, a]
      log_N[1L, a + 1L] <- log_N[1L, a] - z
    }
  } else {
    log_N[1L, older] <- initial
  }
  log_mu_R <- log_pred_R <- mean
  u <- numeric(T)
  scale <- .rec_scale(par, dat)
  if (!is.null(dat$plus_ages)) {
    B <- length(dat$plus_ages)
    log_N_plus <- matrix(0, T, B, dimnames = list(year = dat$years, age = dat$plus_ages))
  }
  for (y in seq_len(T)) {
    if (y > 1L) {
      density <- all_density
      pred_log_N[y, older] <- log_N[y - 1L, older - 1L] - Z[y - 1L, older - 1L]
      pred_log_N[y, A] <- RTMB::logspace_add(pred_log_N[y, A], log_N[y - 1L, A] - Z[y - 1L, A])
      if (!is.null(cohort_mean)) pred_log_N[y, older] <- pred_log_N[y, older] + cohort_mean[y, older]
      if (simulate && n_type == "rw" && y == 2L) {
        eta_log_N[1L, ] <- par$log_n[1L, ] - pred_log_N[y, older]
        eta_log_N <- .rprocess_scaled(eta_log_N, .process_sd(par, dat, "N"), n_process, n_cor$phi, n_cor$rho)
      }
      if (dat$N_settings$process == "off" || simulate) {
        log_N[y, older] <- pred_log_N[y, older] + eta_log_N[y - 1L, ]
      } else if (!is.null(eta_n_proj) && dat$is_proj[y]) {
        deviation <- eta_n_proj[y - proj_rows[1L] + 1L, ]
        if (n_type != "iid") {
          deviation <- deviation + n_cor$phi * (log_N[y - 1L, older] - pred_log_N[y - 1L, older])
        }
        log_N[y, older] <- pred_log_N[y, older] + deviation
      }
    }
    if (!is.null(dat$plus_ages)) {
      if (y == 1L) {
        # The initial shares use the same terminal Z as the first cohort transition.
        z <- if (length(density)) F[1L, A] + adjusted_M(1L, density_for_year(1L)[A], A) else Z[1L, A]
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
          if (!is.null(density[["N"]]) || !is.null(density[["B"]])) {
            parent_Z <- F[y, ] + adjusted_M(y, density_at_age(y))
          }
          log(sum(.ssb_contributions(exp(log_N[y, ]), W[y, ], P[y, ], parent_Z, dat,
            if (!is.null(dat$plus_ages)) exp(log_N_plus[y, ]) else NULL,
            year = y
          )))
        } else {
          log_S_total[parent]
        }
        log_mu_R[y] <- mean[y] + .rec_log_curve(parent_ssb, par, dat$rec$curve)
      }
      log_pred_R[y] <- switch(dat$rec$type,
        off = log_mu_R[y],
        rw = log_R[y - 1L] + mean[y] - mean[y - 1L],
        iid = log_mu_R[y],
        ar1 = log_mu_R[y] + if (y == dat$rec$eligible[1L]) 0 else scale$phi * u[y - 1L]
      )
      if (dat$rec$type == "off" || simulate || initialize) {
        sd <- if (dat$rec$type == "ar1" && y == dat$rec$eligible[1L]) scale$sd / sqrt(1 - scale$phi^2) else scale$sd
        log_R[y] <- if (simulate && dat$rec$type != "off") stats::rnorm(1L, log_pred_R[y], sd) else log_pred_R[y]
        log_N[y, 1L] <- log_R[y]
      }
      u[y] <- log_R[y] - log_mu_R[y]
    }
    if (length(density)) {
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
    if (n_type != "iid") {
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

.midpoint_start <- function(log_x) {
  x <- log_x[is.finite(log_x)]
  if (!length(x)) cli::cli_abort("No positive historical predictors are available to initialize x50.")
  stats::median(x)
}

# Historical predictor matrix for midpoint starts, tables and support checks.
.mortality_log_input <- function(term, log_N, W, state) {
  if (term$kind == "N") return(log_N)
  if (term$kind == "B") return(log_N + log(W))
  x <- .log_stock_totals(log_N, if (term$kind != "N_total") W)
  if (term$kind == "ratio") x <- state[, term$name] - x
  matrix(x, ncol = 1L)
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
  if (initialize_states && length(par$log_M_x50)) {
    for (term in .mortality_density_terms(dat)) {
      if (is.null(term$midpoint)) next
      years <- !dat$is_proj & seq_along(dat$years) %in% term$year
      x <- .mortality_log_input(term, initial$log_N, initial$W, state)
      par$log_M_x50[term$midpoint] <- .midpoint_start(x[years, , drop = FALSE])
    }
    if (is.null(dat$rec$curve)) return(par)
    initial <- .population_states(par, dat, F + M, F = F, M = M, covariate_state = state)
  }
  i <- dat$rec$eligible[1L] - dat$rec$curve$lag
  S_total <- sum(initial$S[i, ])
  par$log_sr_beta <- -log(S_total)
  if (initialize_states && !is.null(par$log_sr_x50)) {
    parents <- dat$rec$historical - dat$rec$curve$lag
    par$log_sr_x50 <- .midpoint_start(log(rowSums(initial$S)[parents]))
  }
  baseline <- .rec_mean(par, dat)
  if (length(dat$covariate_terms$R)) baseline <- baseline +
    .covariate_predictor("R", par, dat, state, length(baseline))
  par$log_sr_alpha <- 0
  par$log_sr_alpha <- par$log_r0 - baseline[dat$rec$eligible[1L]] -
    .rec_log_curve(log(S_total), par, dat$rec$curve)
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
    e <- fit$rep$rec_innovation[!fit$dat$is_proj[rec$eligible]]
    if (rec$type == "ar1") e <- e[-1L]
    if (length(e) >= 15L && all(is.finite(e)) && stats::sd(e) > 0 &&
      abs(stats::cor(e[-length(e)], e[-1L])) > .5) {
      out <- rbind(out, data.frame(
        issue = "recruitment_innovation_correlation", detail =
          "Adjacent recruitment innovations remain strongly correlated. Inspect recruitment residuals and compare the residual process before interpreting the stock-recruit curve."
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
    i <- which(names(p) %in% c("log_sr_alpha", "log_sr_beta", "log_sr_shape", "log_sr_x50"))
    wide <- i[which(2 * stats::qnorm(.975) * se[i] > log(10))]
    if (length(wide)) {
      out <- rbind(out, data.frame(
        issue = "stock_recruit_uncertainty", detail =
          paste0("The 95% interval spans more than tenfold for ",
            paste(sub("^log_", "", names(p)[wide]), collapse = ", "),
            ". Compare simpler recruitment models before interpreting density dependence.")
      ))
    }
    if (rec$curve$variant == "sigmoid" && is.null(rec$curve$shape) &&
        "log_sr_beta" %in% names(p) && parent$valid) {
      below <- sum(log(parent$ssb) < -p[["log_sr_beta"]])
      if (below < 3L) {
        out <- rbind(out, data.frame(
          issue = "stock_recruit_low_biomass", detail =
            paste0("Historical parent SSB falls below the ",
              if (rec$curve$type == "bh") "half-saturation point" else "Ricker peak",
              " in ", below,
              if (below == 1L) " year. " else " years. ",
              "The data give little information on recruitment at low biomass.")
        ))
      }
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
