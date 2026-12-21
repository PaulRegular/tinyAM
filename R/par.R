# Forecast years cannot identify a persistence parameter or an increment SD.
.historical_process_rows <- function(dat, component) {
  if (component == "M") return(sum(dat$M_settings$years %in% dat$years[!dat$is_proj]))
  sum(!dat$is_proj) - as.integer(component == "N")
}

# Random walks carry the entire previous deviation. Missing correlation
# parameters on other axes (including singleton fleets) imply independence.
.process_correlations <- function(par, dat, component, fleet = 1L) {
  suffix <- tolower(component)
  year <- age <- 1L
  if (component == "F") {
    year <- dat$F_cor$year$index[fleet]
    age <- dat$F_cor$age$index[fleet]
  }
  time <- par[[paste0("logit_phi_", suffix)]]
  process <- dat[[paste0(component, "_settings")]]$process
  signed <- process %in% c("cor_rw", "cor_arima")
  across_age <- par[[paste0(if (signed) "atanh_rho_" else "logit_rho_", suffix)]]
  phi <- switch(.process_type(process),
    rw = 1,
    ar1 = if (is.null(time) || is.na(year)) 0 else plogis(time[[year]]),
    0
  )
  rho <- if (is.null(across_age) || is.na(age)) 0 else if (signed) tanh(across_age[[age]]) else plogis(across_age[[age]])
  out <- list(phi = phi, rho = rho)
  if (.process_type(process) == "arima") out$arima <- .arima_parameters(par, dat, component, year)
  out
}

# A rough survey scale, not a catchability estimate. Use only historical
# observations that enter the fit and leave slopes and shared levels alone.
.initial_log_q <- function(dat) {
  X <- dat$q_modmat
  beta <- setNames(numeric(ncol(X)), colnames(X))
  obs <- dat$obs_map
  if (!length(beta) || length(dat$fleets) > 1L || length(dat$q_terms) ||
      length(dat$covariate_terms$q) || length(dat$q_power$levels) ||
      any(obs$family != "lognormal")) return(beta)

  index <- obs$type == "index"
  survey <- as.character(obs$survey[index])
  if (length(unique(survey)) == 1L && "(Intercept)" %in% names(beta)) {
    columns <- rep.int(match("(Intercept)", names(beta)), length(survey))
  } else {
    # A no-intercept grouping design has exactly one indicator per row.
    if (any(X != 0 & X != 1) || any(rowSums(X) != 1)) return(beta)
    columns <- max.col(X, ties.method = "first")
    if (any(survey != survey[match(columns, columns)])) return(beta)
  }

  key <- paste(obs$year, obs$age)
  catch <- which(!index & dat$is_observed & is.finite(dat$log_obs))
  paired <- catch[match(key[index], key[catch])]
  difference <- dat$log_obs[index] - dat$log_obs[paired]
  valid <- dat$is_observed[index] & is.finite(difference)
  for (id in unique(survey[valid])) {
    rows <- survey == id
    beta[columns[rows]] <- stats::median(difference[rows & valid])
  }
  beta
}

#' Initialize parameter list for TAM
#'
#' @description
#' `make_par()` builds a named list of initial values and shapes for all
#' fixed and random-effect parameters used by TAM, based on the structure in
#' a previously constructed `dat` list (see [prepare_tam()]).
#'
#' @details
#' **Latent-state convention:** `log_r`, `log_n0`, `log_n`, `log_f`, and `log_m`
#' represent latent quantities on the log scale. They are compact fitted
#' latent-state parameters; `log_N`, `log_F`, and `log_M` are full model
#' surfaces constructed internally by [nll_fun()]. Process errors are
#' calculated separately as deviations (`eta_*`): recruitment uses successive
#' log states by default, or expectations from `R_settings`; abundance uses
#' cohort predictions, and F and M use their log
#' mean surfaces. In particular, `log_f` and `log_m` are absolute latent states;
#' their deviations are `eta_log_f = log_f - log_mu_F` and
#' `eta_log_m = log_m - log_mu_M` on the corresponding years and age blocks.
#'
#' For each active N, F or M process, the default `sd_form = ~ 1` gives one
#' `log_sd_*` parameter. Other SD designs replace it with a vector of
#' `sd_beta_*` coefficients on the log-SD scale. The corresponding `sd_N`,
#' `sd_F` or `sd_M` profile reports process SDs by age or block with uncertainty.
#'
#' Most numeric parameters start at `0`. With `process = "cor_ar1"` and the
#' default `sd_form = ~ 1`, the annual SD starts at `1 / sqrt(1 - 0.5^2)`
#' to preserve the starting covariance of the original age-year model.
#' This initial value does not constrain the fitted SD or age correlation.
#' Monotonic increments `dq` and `dmu_f`
#' start at `0.05`; `d_n0` starts at 0.2 per age step for `mono`, or cumulative
#' 0.2 steps from r0 for `capped`. Logistic curves start from the coordinate range. `log_m`
#' and F curve states start at their log means so initial process residuals
#' are zero. Stock-recruit parameters use the anchor and initial SSB;
#' their recruitment states start on the expected path with zero deviations.
#' These values initialize the optimizer. Matrices have named rows and columns.
#'
#' **Created elements (when applicable) include:**
#'
#' - **Recruitment & variability**
#'   - `log_r0` (first-year log recruitment, always present; fixed by default,
#'     integrated when `R_settings$init = "latent"`)
#'   - `log_r`: absolute random log recruitment in eligible process years
#'     when the recruitment process is enabled;
#'     by default these are `dat$years[-1]`, named by year.
#'   - `log_r_init`: additional unpenalized boundary states when parent SSB lies
#'     before the modeled period, named by year.
#'   - `log_sd_r`: estimated recruitment SD unless supplied in `R_settings$sd`
#'     or recruitment is deterministic (`process = "off"`).
#'   - `rec_beta`: fixed log-scale covariate coefficients when present.
#'   - `log_sr_alpha`, `log_sr_beta`: positive curve parameters on the log scale.
#'   - `logit_phi_r`: estimated recruitment AR1 correlation when not supplied.
#'   Curve starts pass through the initial recruitment anchor at the first
#'   available parent SSB. Warm starts without curve parameters reinitialize
#'   the curve using their population states; see [recruitment_formulas].
#'
#' - **Initial older-age abundance (independent of the N process)**
#'   - `log_n0`: realized log abundance at initial ages `ages[-1]`, named by age;
#'     fixed for `"free"`, integrated without an initial density for `"latent"`.
#'   - `d_n0`: nonnegative log-decrements, named by destination age, for
#'     `"mono"` (cumulative) and `"capped"` (relative to r0). Derived initial
#'     abundances and their uncertainty are reported separately. Exact ties
#'     occur at zero; symmetric Wald intervals can cross the boundary.
#'   - The default `"exp"` initializer is parsimonious survivorship from
#'     `log_r0`, using first-year Z without an equilibrium plus group.
#'     See [prepare_tam()] for the choices and weak-identification warning.
#'
#' - **Abundance states and process variability (N)**
#'   - `mu_n`: signed log-cohort mean coefficients when `N_settings$mu_form` is supplied.
#'   - `log_sd_n` or `sd_beta_n` for an active N process, depending on `sd_form`.
#'   - `logit_phi_n` for annual persistence under `"ar1"` or `"cor_ar1"`.
#'     `logit_rho_n` gives age correlation under `"cor_iid"` or `"cor_ar1"`.
#'     `atanh_rho_n` gives signed age correlation under `"cor_rw"`.
#'   - `log_n` matrix (`year[-1]` × `age[-1]`) if `process != "off"`.
#'     Catch-controlled projections retain only historical years here.
#'   - `eta_n_proj`: zero-start log-abundance innovations for projected years
#'     and `age[-1]` under catch control. Historical `log_n` remains absolute.
#'
#' - **Fishing mortality (F)**
#'   - `log_sd_f` or `sd_beta_f` for an active F process, depending on `sd_form`.
#'   - `log_f` for an active F process has one row per historical year and
#'     one column per active age or age block in each fleet. Unfished ages
#'     have no latent F entries.
#'   - `logit_phi_f` for annual persistence under `"ar1"` or `"cor_ar1"`.
#'     `logit_rho_f` gives age correlation under `"cor_iid"` or `"cor_ar1"`.
#'     `atanh_rho_f` gives signed age correlation under `"cor_rw"`.
#'     Each parameter has one entry per active group in `F_settings$cor_form`.
#'   - `log_mu_f` coefficients (length `ncol(dat$F_modmat)`) if a mean structure was supplied
#'   - `dmu_f`: directly fitted non-negative log-mean-F increments for [mono()]
#'   - `F_a50_*`, `log_F_slope_*`: midpoint and log positive slope for [logistic()]
#'     mean curves. [normal()] uses `F_peak_*` and `log_F_scale_*` for peak
#'     location and log width. F states start at their complete mean curve,
#'     giving zero residuals.
#'
#' - **Natural mortality (M)**
#'   - `log_sd_m` or `sd_beta_m` for an active M process, depending on `sd_form`.
#'   - `logit_phi_m` for annual persistence under `"ar1"` or `"cor_ar1"`.
#'     `logit_rho_m` gives age correlation under `"cor_iid"` or `"cor_ar1"`.
#'     `atanh_rho_m` gives signed age correlation under `"cor_rw"`.
#'   - `mu_m` coefficients (length `ncol(dat$M_modmat)`) if a mean structure was supplied; these act on log-\eqn{M} but are named without the `log_` prefix because they may be positive or negative
#'   - `log_m` matrix (`M_settings$years` × `age_block`) if `process != "off"`, with
#'     `age_block = levels(dat$M_settings$age_blocks)`
#'
#' - **Measured annual covariates**
#'   - `cov_state_<name>`: annual states on the chosen identity or log process
#'     scale, including projection years. A RW stores its first state separately
#'     in `cov_mean_<name>`; IID/AR1 store all annual states here.
#'   - `cov_mean_<name>`: the estimated initial RW level or IID/AR1 mean,
#'     omitted when the latter is supplied in `covariate_settings`.
#'   - `log_cov_sd_<name>` and `atanh_cov_phi_<name>`: estimated innovation
#'     SD and signed AR1 correlation, omitted when supplied.
#'   - `beta_cov`: fixed slopes for registered covariates and population-density
#'     effects. Different model components can use the same annual trajectory
#'     with separate slopes. See [prepare_tam()] and [density_dependent()].
#'
#' - **Observation model**
#'   - `log_sd_catch` (length `ncol(dat$sd_catch_modmat)`) adjusting any supplied SDs
#'   - `log_sd_index` (length `ncol(dat$sd_index_modmat)`) adjusting any supplied SDs
#'   - `log_y50_catch` and `log_y50_index` for estimated
#'     [delta soft detection scales][observation_families].
#'   - `eta_gengamma_Q_catch` and `eta_gengamma_Q_index` for estimated
#'     Prentice shapes, transformed to keep the arithmetic mean finite.
#'   - `logit_tweedie_power_catch` and `logit_tweedie_power_index` for
#'     estimated variance powers, initialized at power 1.5 and transformed
#'     to stay strictly between 1 and 2.
#'   - `logit_rho_obs`: adjacent-age log-error correlations for AR1 catch fleets
#'     and surveys, named by observation series and initialized at correlation 0.5.
#'   - Gaussian observation-dispersion terms add signed `eta_sd_catch_*` or
#'     `eta_sd_index_*` log-dispersion effects, initially zero, with process SD
#'     parameters
#'     `log_sd_catch_*`/`log_sd_index_*` initially `log(0.1)` unless supplied.
#'     Estimated AR1 correlations start at 0.5. These process SDs measure
#'     variation in log observation dispersion, not observation error itself.
#'     The family defines the dispersion scale; see [observation_families].
#'   - `log_q` for `q_link = "log"`, or `logit_q` for `q_link = "logit"`
#'     (length `ncol(dat$q_modmat)`). For a single fishery with lognormal
#'     observations and a log link, the starting survey scale is the median
#'     of `log(index) - log(catch)` over positive observations matched by
#'     year and age within each survey. This sets a single survey's intercept
#'     or the levels of a grouping factor specific to each survey. It is a
#'     starting value only. Other coefficients, surveys without matching
#'     observations and models with [q_power()], nonlinear curves, Gaussian
#'     formula effects or latent covariates in q keep zero starts. With a logit
#'     link, q starts at 0.5 before any [mono()] increments.
#'   - `log_q_power`: log positive exponents for [q_power()], named by group,
#'     initialized at zero (p = 1), estimated as fixed effects.
#'   - `dq` only for [mono()] terms (length `ncol(dat$q_mono_modmat)`):
#'     fixed non-negative increments on the selected q-link scale, initialized to `0.05`
#'     for a nearly flat curve and bounded below by zero in [fit_tam()]. Names
#'     identify transitions and groups; these are not absolute q levels.
#'   - Structured Gaussian q terms have signed `eta_q_*` states, initially zero,
#'     and estimated `log_sd_q_*` parameters initially `log(0.1)` unless SD is
#'     supplied. Estimated `logit_phi_q_*` starts at correlation 0.5.
#'     RW states omit the zero anchor. Forecast states retain their normalized
#'     process densities and integrate out of the historical likelihood.
#'   - Logistic curves have `q_a50_*` midpoints and positive `log_q_slope_*`
#'     coefficients, initialized from each group's observed coordinate range.
#'     Names identify terms, groups and unique states for warm starts.
#'     [normal()] uses `q_peak_*` and `log_q_scale_*` for peak location
#'     and log width.
#'     [double_logistic()] has ascending/descending midpoints and log
#'     positive scales. There is no midpoint ordering or peak normalization.
#'
#' Estimated positive SD and dispersion scales use log parameters. Regression
#' coefficients that describe log scales remain signed coefficients.
#' Positive population, Gaussian-formula and ordinary lognormal observation
#' AR1 correlations use logit parameters, transformed by `plogis()`.
#' The age correlations of random-walk increments and the annual correlations
#' of measured covariates use `tanh()` on `atanh_rho_*` and `atanh_cov_phi_<name>`.
#' For N, F and M, SDs measure the size of an annual innovation at one age
#' given previous years. Age correlation does not inflate this SD.
#' Independent random walks have no correlation parameters. Their first process
#' row supplies a conditional starting state during simulation and has no
#' increment penalty. See [fit_tam()] for mean coefficients or SDs held fixed
#' when they have no effect on the RW likelihood.
#'
#' @param dat A data list returned by [prepare_tam()], containing design matrices,
#'   settings, and observation mappings. The shapes and presence/absence of
#'   parameters depend on elements in `dat` (e.g., `F_modmat`, `M_modmat`,
#'   `q_modmat`, `sd_catch_modmat`, `sd_index_modmat`, `N_settings`, `F_settings`,
#'   `M_settings`, `catch_settings`, `index_settings`, `years`, `ages`, and
#'   `M_settings$age_blocks`).
#'
#' @return
#' A named list of starting values for [nll_fun()]. **Details** describes
#' which parameters are present and how they are initialized.
#'
#' @example inst/examples/example_dat_default.R
#' @examples
#' par <- make_par(dat)
#' str(par)
#'
#' @section ARIMA parameters:
#' For each ARIMA process, `raw_ar_*` and `raw_ma_*` are unconstrained
#' parameters grouped by temporal coefficient set and lag. Transformations
#' ensure stationary AR and invertible MA polynomials. [tidy_par()] reports
#' the resulting `phi_*` and `theta_*` coefficients. Pure AR or MA terms
#' start at zero. Mixed models start with a first AR coefficient of 0.5
#' to distinguish the initial AR and MA effects. With `"cor_arima"`,
#' `atanh_rho_*` controls signed correlation across age states.
#'
#' @seealso [prepare_tam()], [fit_tam()], [tinyAM-model]
#' @export
make_par <- function(dat) {
  par <- .covariate_parameters(dat)
  par$log_r0 <- 0
  if (dat$N_settings$init %in% c("free", "latent")) {
    par$log_n0 <- setNames(numeric(length(dat$ages) - 1L), as.character(dat$ages[-1]))
  }
  if (dat$N_settings$init %in% c("mono", "capped")) {
    drops <- rep(.2, length(dat$ages) - 1L)
    if (dat$N_settings$init == "capped") drops <- cumsum(drops)
    par$d_n0 <- setNames(drops, as.character(dat$ages[-1]))
  }
  if (dat$rec$type != "off" && is.null(dat$rec$sd)) par$log_sd_r <- 0
  if (ncol(dat$rec$matrix)) par$rec_beta <- setNames(numeric(ncol(dat$rec$matrix)), colnames(dat$rec$matrix))
  if (dat$rec$type == "ar1" && is.null(dat$rec$phi)) par$logit_phi_r <- c(year = 0)
  if (ncol(dat$N_modmat)) par$mu_n <- setNames(numeric(ncol(dat$N_modmat)), colnames(dat$N_modmat))
  # Keep the signed walk correlation next to its SD. Changing parameter
  # order can affect numerical Hessians when a variance is close to zero.
  for (component in c("F", "N", "M")) {
    process <- dat[[paste0(component, "_settings")]]$process
    suffix <- tolower(component)
    if (process != "off") {
      # Preserve the original initial covariance at age correlation 0.5.
      par[[paste0("log_sd_", suffix)]] <- if (process == "cor_ar1") -0.5 * log1p(-0.5^2) else 0
    }
    if ((process == "cor_rw" && .historical_process_rows(dat, component) > 1L) ||
        (process == "cor_arima" &&
          .historical_process_rows(dat, component) > dat[[paste0(component, "_settings")]]$order[2L])) {
      par[[paste0("atanh_rho_", suffix)]] <-
        if (component == "F") .f_cor_parameters(dat, "age") else c(age = 0)
    }
    if (component == "F" && !is.null(dat$F_settings$mu_form)) {
      par$log_mu_f <- numeric(ncol(dat$F_modmat))
      names(par$log_mu_f) <- colnames(dat$F_modmat)
    }
  }
  for (component in names(dat$process_sd)) {
    design <- dat$process_sd[[component]]
    if (is.null(design) || design$default) next
    par[[paste0("log_sd_", tolower(component))]] <- NULL
    par[[design$parameter]] <- setNames(numeric(ncol(design$matrix)), colnames(design$matrix))
  }
  if (!is.null(dat$M_settings$mu_form)) {
    par$mu_m <- numeric(ncol(dat$M_modmat))
    names(par$mu_m) <- colnames(dat$M_modmat)
  }
  for (component in c("N", "F", "M")) {
    process <- dat[[paste0(component, "_settings")]]$process
    rows <- .historical_process_rows(dat, component)
    if (process %in% c("cor_iid", "cor_ar1")) {
      par[[paste0("logit_rho_", tolower(component))]] <-
        if (component == "F") .f_cor_parameters(dat, "age") else c(age = 0)
    }
    if (.process_type(process) == "ar1" && rows > 1L) {
      par[[paste0("logit_phi_", tolower(component))]] <-
        if (component == "F") .f_cor_parameters(dat, "year") else c(year = 0)
    }
  }
  for (component in c("R", "N", "F", "M")) {
    settings <- dat[[paste0(component, "_settings")]]
    if (!.is_arima(settings)) next
    groups <- if (component == "F") names(.f_cor_parameters(dat, "year")) else "year"
    for (term in c("ar", "ma")) {
      k <- settings$order[if (term == "ar") 1L else 3L]
      if (!k) next
      # At zero, matching AR and MA lags have identical scores. Start
      # mixed models with a modest first-lag AR effect to separate them.
      start <- numeric(k)
      if (term == "ar" && settings$order[3L]) start[1L] <- atanh(0.5)
      labels <- paste(rep(groups, each = k), "lag", seq_len(k))
      par[[paste0("raw_", term, "_", tolower(component))]] <-
        setNames(rep(start, length(groups)), labels)
    }
  }
  par$log_sd_catch <- numeric(ncol(dat$sd_catch_modmat))
  names(par$log_sd_catch) <- colnames(dat$sd_catch_modmat)
  par$log_sd_index <- numeric(ncol(dat$sd_index_modmat))
  names(par$log_sd_index) <- colnames(dat$sd_index_modmat)
  for (type in c("catch", "index")) {
    values <- .y50_parameters(dat, type)
    if (length(values)) par[[paste0("log_y50_", type)]] <- values
    shape <- .gengamma_parameters(dat, type)
    if (length(shape)) par[[paste0("eta_gengamma_Q_", type)]] <- shape
    power <- .tweedie_parameters(dat, type)
    if (length(power)) par[[paste0("logit_tweedie_power_", type)]] <- power
  }
  if (.obs_has_correlation(dat)) {
    groups <- dat$obs_correlation$groups
    par$logit_rho_obs <- stats::setNames(numeric(length(groups)), groups)
  }
  if (identical(dat$index_settings$q_link, "logit")) {
    par$logit_q <- setNames(numeric(ncol(dat$q_modmat)), colnames(dat$q_modmat))
  } else {
    par$log_q <- .initial_log_q(dat)
  }
  if (!is.null(dat$q_mono_modmat)) {
    # Small positive link-scale steps start the monotonic curve close to flat.
    par$dq <- setNames(
      rep(0.05, ncol(dat$q_mono_modmat)),
      colnames(dat$q_mono_modmat)
    )
  }
  par <- c(par, .q_term_parameters(.formula_terms(dat)))
  if (length(dat$q_power$levels)) {
    par$log_q_power <- stats::setNames(numeric(length(dat$q_power$levels)), dat$q_power$levels)
  }
  if (!is.null(dat$F_mono_modmat)) {
    par$dmu_f <- setNames(rep(.05, ncol(dat$F_mono_modmat)), colnames(dat$F_mono_modmat))
  }

  if (dat$rec$type != "off") par$log_r <- setNames(numeric(length(dat$rec$eligible)), as.character(dat$years[dat$rec$eligible]))
  if (length(dat$rec$boundary) > 1L) {
    par$log_r_init <- setNames(numeric(length(dat$rec$boundary) - 1L), as.character(dat$years[dat$rec$boundary[-1L]]))
  }
  if (!is.null(dat$rec$curve)) {
    par$log_sr_alpha <- par$log_sr_beta <- 0
  }
  if (dat$N_settings$process != "off") {
    state_years <- dat$years[-1L]
    if (any(dat$is_proj) && is.numeric(dat$proj_settings$catch)) {
      state_years <- dat$years[!dat$is_proj][-1L]
      par$eta_n_proj <- matrix(0,
        nrow = sum(dat$is_proj), ncol = length(dat$ages) - 1L,
        dimnames = list(year = dat$years[dat$is_proj], age = dat$ages[-1L])
      )
    }
    par$log_n <- matrix(0,
      nrow = length(state_years), ncol = length(dat$ages) - 1,
      dimnames = list(year = state_years, age = dat$ages[-1])
    )
  }
  if (dat$M_settings$process != "off") {
    par$log_m <- matrix(0,
      nrow = length(dat$M_settings$years), ncol = nlevels(dat$M_settings$age_blocks),
      dimnames = list(year = dat$M_settings$years, age_block = levels(dat$M_settings$age_blocks))
    )
  }
  if (dat$F_settings$process != "off") par$log_f <- matrix(0,
    nrow = sum(!dat$is_proj), ncol = length(dat$F_settings$age_block_start),
    dimnames = stats::setNames(list(dat$years[!dat$is_proj],
      if (dat$has_fleet) dat$F_states$key else if (.f_blocked(dat)) levels(dat$F_settings$age_blocks) else dat$ages),
      c("year", if (.f_blocked(dat)) "age_block" else "age"))
  )
  if (dat$F_settings$process != "off" && (!is.null(dat$F_mono_modmat) ||
      any(vapply(dat$F_terms,function(x).is_selectivity_curve(x) || x$type == "smooth",logical(1))))) {
    par <- .initialize_F_states(par,dat)
  }

  if (dat$M_settings$process != "off") {
    mu_m_init <- if (is.null(par$mu_m)) dat$mu_m else par$mu_m
    log_mu_M <- matrix(NA, length(dat$years), length(dat$ages),
      dimnames = list(year = dat$years, age = dat$ages)
    )
    log_mu_M[] <- dat$log_mu_supplied_m + drop(dat$M_modmat %*% mu_m_init)
    par$log_m[] <- log_mu_M[rownames(par$log_m), dat$M_settings$age_block_start, drop = FALSE]
  }

  ## Check for consistent mu M values within age blocks and abort if values are not constant within each block
  if (dat$M_settings$process != "off") {
    getAll(par, dat)
    # Every mean component must be constant within a shared absolute M state.
    mean_parts <- cbind(log_mu_supplied_m, M_modmat)
    mean_labels <- c("mu_supplied", rep("mu_form", ncol(mean_parts) - 1L))
    if (!is.null(colnames(M_modmat))) mean_labels[-1L] <- paste("mu_form", colnames(M_modmat))
    for (term in dat$M_terms) {
      design <- .q_term_design(term, nrow(dat$pop_data))
      mean_parts <- cbind(mean_parts, design)
      mean_labels <- c(mean_labels, rep(paste("mu_form", term$id), ncol(design)))
    }
    for (b in levels(M_settings$age_blocks)) {
      if (sum(M_settings$age_blocks == b) > 1) {
        ia <- names(M_settings$age_blocks)[M_settings$age_blocks == b]
        varies <- vapply(seq_len(ncol(mean_parts)), function(j) {
          surface <- matrix(mean_parts[, j], length(years), length(ages),
            dimnames = list(year = years, age = ages)
          )
          bmu <- surface[, ia, drop = FALSE]
          any(bmu != bmu[, 1])
        }, logical(1))
        if (any(varies)) {
          j <- which(varies)[1L]
          surface <- matrix(mean_parts[, j], length(years), length(ages),
            dimnames = list(year = years, age = ages))
          block <- surface[, ia, drop = FALSE]
          difference <- which(block != block[, 1L], arr.ind = TRUE)[1L, ]
          year <- rownames(block)[difference[1L]]
          age <- colnames(block)[difference[2L]]
          cli::cli_abort(c("M mean structure varies within M age_blocks. ",
            "x" = "Block {.val {b}} shares actual M across ages {paste(ia, collapse = ', ')}.",
            "i" = "{mean_labels[j]} differs between ages {ia[1L]} and {age} in year {year}.",
            "i" = "Align mean-effect groups and covariates with M blocks, or use finer age_breaks for age-varying M."
          ))
        }
      }
    }
  }

  if (!is.null(dat$rec$curve)) {
    par <- .initialize_rec_curve(par, dat, initialize_states = TRUE)
  }
  par
}

# A newly introduced F residual process starts at its complete fitted mean.
.initialize_F_states <- function(par, dat) {
  if (dat$F_settings$process == "off" || is.null(par$log_mu_f)) return(par)
  surface <- matrix(drop(dat$F_modmat %*% par$log_mu_f) +
    .mean_effects(par,dat,"F")$contribution,length(dat$years),nrow(dat$F_columns))
  if (length(dat$covariate_terms$F)) {
    state <- .covariate_process(par, dat)$state
    surface[] <- surface + .covariate_predictor("F", par, dat, state, length(surface))
  }
  par$log_f[] <- .f_state_mean(surface[!dat$is_proj,,drop=FALSE],dat)
  par
}
