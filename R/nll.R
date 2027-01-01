#' Evaluate or simulate the tinyAM model
#'
#' @description
#' Evaluates the population and observation equations for a parameter list.
#' Most users should use [fit_tam()] to fit a model and [sim_tam()] to generate
#' simulated data. This lower-level function is useful for checking model
#' equations or simulating from chosen parameter values.
#'
#' @details
#' See [tinyAM-model] for the complete state equations, process distributions,
#' likelihood, initial conditions, and derived quantities.
#'
#' **Latent-state convention:** `log_r`, `log_n0`, `log_n`, `log_f`, and `log_m`
#' represent absolute latent quantities on the log scale. Full model surfaces
#' are `log_N`, `log_F`, and `log_M`. Process deviations are separate quantities:
#' recruitment uses its formula's conditional predictions (`eta_R`), N uses cohort predictions
#' (`eta_log_N`), and F/M use their mean log surfaces (`eta_log_f`, `eta_log_m`).
#' Catch-controlled forecasts reconstruct older-age abundance with
#' `eta_n_proj`, the innovations in the projected cohort deviations.
#' In particular, `log_f = log_mu_F + eta_log_f` and
#' `log_m = log_mu_M + eta_log_m` on their represented years and ages/blocks.
#' The mean is not added again when constructing mortality from the latent state.
#'
#' With `simulate = FALSE`, the result is the joint negative log-likelihood.
#' It includes recruitment, active N/F/M processes, Gaussian formula effects,
#' smooth penalties, registered covariate processes and measurements, and
#' observation densities for the selected [observation families][observation_families].
#' Free or integrated boundary states have no separate initial density.
#' Random
#' effects are integrated out by [fit_tam()], not by this function itself.
#' Positive densities are evaluated on log observations; sampled zeros contribute
#' probability mass under delta and Tweedie families. Predictions on the
#' natural scale are conditional medians for ordinary lognormal series and
#' arithmetic means for Gamma, generalized gamma, delta and Tweedie series.
#' Delta and Tweedie means include zeros and positives.
#' Catchability uses the link chosen by `index_settings$q_link`: the log link
#' exponentiates the formula predictor, while the logit link applies the inverse
#' logit and restricts q to between zero and one. Both estimation and simulation
#' use the same predictor, including any [mono()] increments.
#'
#' With `simulate = TRUE`, mortality states are drawn first. Recruitment and N
#' are constructed chronologically, using the same simulated parent SSB for
#' stock-recruit relationships. This is followed by
#' predictions and observation draws with the SD for each matching row.
#' Derived quantities therefore use the same realization as the returned states.
#' If biological inputs extend above the modeled plus age, hidden age abundances
#' are reconstructed within each year before SSB is calculated. Effective
#' terminal W and P preserve biomass and
#' mature biomass; see [tinyAM-model]. No extra parameters or process penalties
#' are introduced. `N_plus`, `W`, and `P` are then included in `report()`.
#' Initial older-age abundance, `log_r0`, and additional early recruitment
#' boundary states retain their supplied values during process simulation.
#' See [recruitment_formulas] for fixed versus integrated initialization.
#' RW processes retain their starting state because it has no process density.
#' For N, the first `log_n` row is retained and its starting residual is computed
#' against the newly simulated cohort prediction. Subsequent residuals follow
#' the temporal walk. No new F states are drawn for projection years: projected
#' F scales terminal historical F by a supplied multiplier or a multiplier solved
#' from projected catch biomass. Both paths use the same chronological population.
#' Active M states already extend into projected years under their process density.
#'
#' @param par Parameter list with the structure produced by [make_par()].
#' @param dat Data and settings returned by [prepare_tam()].
#' @param simulate Logical; generate process states and observations instead of
#'   returning the likelihood? Defaults to `FALSE`.
#'
#' @return With `simulate = FALSE`, a scalar joint negative log-likelihood.
#'   When used inside [RTMB::MakeADFun()], reported population and observation
#'   quantities are available through the resulting object's `report()` method;
#'   `sdreport()` provides uncertainty for selected log population summaries
#'   and for `production` and `production_rate` on their original scales.
#'   With `TRUE`, a list containing `log_r`, `log_obs`, `log_f` when its process
#'   is active, and applicable
#'   `log_n0`, `log_n`, `eta_n_proj`, and `log_m` values. Missing observations
#'   remain `NA`. Predictions and population states cover the full model grid.
#'
#' @example inst/examples/example_dat_default.R
#' @examples
#' par <- make_par(dat)
#' set.seed(1)
#' simulated <- nll_fun(par, dat, simulate = TRUE)
#' head(exp(simulated$log_r))
#'
#' @importFrom stats rnorm
#' @seealso [tinyAM-model], [prepare_tam()], [make_par()], [fit_tam()], [sim_tam()]
#' @export
nll_fun <- function(par, dat, simulate = FALSE) {
  "[<-" <- ADoverload("[<-")

  getAll(par, dat)

  observed <- OBS(observed)

  n_obs <- length(log_obs)
  n_years <- length(years)
  n_ages <- length(ages)
  n_proj <- proj_settings$n_proj
  projection_innovations <- par[["eta_n_proj"]]
  n_state_rows <- if (is.null(projection_innovations)) -1L else which(!is_proj)[-1L]

  if (F_settings$process != "off") sd_f <- .process_sd(par, dat, "F")

  empty_mat <- matrix(NA, n_years, n_ages,
    dimnames = list(year = years, age = ages)
  )
  log_F <- log_mu_F <- selectivity <- empty_mat
  N <- log_N <- pred_log_N <- empty_mat
  M <- log_mu_M <- empty_mat
  Z <- empty_mat

  ## Mean structures and process draws ----

  F_effects <- .mean_effects(par, dat, "F", simulate)
  M_effects <- .mean_effects(par, dat, "M", simulate)
  N_effects <- if (length(dat$N_terms)) .mean_effects(par, dat, "N", simulate)
  R_effects <- if (length(dat$R_terms)) .mean_effects(par, dat, "R", simulate)
  if (dat$has_fleet) log_mu_F <- .F_matrix(0, dat)
  log_mu_F[] <- drop(F_modmat %*% log_mu_f) + F_effects$contribution
  log_mu_M[] <- log_mu_supplied_m + drop(M_modmat %*% mu_m) + M_effects$contribution
  covariates <- .covariate_process(par, dat, simulate)
  if (length(dat$covariate_terms$F)) log_mu_F[] <- log_mu_F +
    .covariate_predictor("F", par, dat, covariates$state, length(log_mu_F))
  if (length(dat$covariate_terms$M)) log_mu_M[] <- log_mu_M +
    .covariate_predictor("M", par, dat, covariates$state, length(log_mu_M))
  if (simulate) {
    if (dat$has_fleet && F_settings$process != "off") {
      log_f <- .fleet_F_process(log_f, log_mu_F, par, dat, simulate = TRUE)
    } else if (F_settings$process != "off") {
      mu_f <- .f_state_mean(log_mu_F[!is_proj, , drop = FALSE], dat)
      cor <- .process_correlations(par, dat, "F")
      log_f[] <- mu_f + .rprocess_scaled(log_f - mu_f, sd_f, F_settings$process, cor$phi, cor$rho, cor$arima)
    }
    if (M_settings$process != "off") {
      iy <- rownames(log_m)
      ia <- M_settings$age_block_start
      mu_m_process <- log_mu_M[iy, ia, drop = FALSE]
      cor <- .process_correlations(par, dat, "M")
      log_m[] <- mu_m_process + .rprocess_scaled(log_m - mu_m_process, .process_sd(par, dat, "M"),
        M_settings$process, cor$phi, cor$rho, cor$arima)
    }
  }

  ## Vital rates ----

  f_index <- F_settings$state_index
  if (is.null(f_index)) f_index <- seq_along(ages)
  f_active <- f_index > 0L
  if (dat$has_fleet) log_F <- .F_matrix(0, dat)
  log_F[!is_proj, ] <- log_mu_F[!is_proj, , drop = FALSE]
  if (F_settings$process != "off") log_F[!is_proj, f_active] <- log_f[, f_index[f_active], drop = FALSE]
  if (n_proj > 0) {
    k <- proj_settings$F_mult
    if (is.null(k)) k <- base::rep(1, n_proj)
    log_k <- base::log(k + (k == 0))
    terminal <- max(which(!is_proj))
    log_f_last <- log_F[rep(terminal, n_proj), , drop = FALSE]
    log_F[is_proj, ] <- if (is.matrix(log_k)) {
      log_f_last + log_k[, dat$F_columns$fleet, drop = FALSE]
    } else sweep(log_f_last, 1, log_k, `+`)
  }
  closed <- .projection_closed(dat)
  projection_zero <- base::rowSums(closed) == length(dat$fleets)
  partial <- which(base::rowSums(closed) > 0 & !projection_zero)
  closed_grid <- closed[, dat$F_columns$fleet, drop = FALSE]
  log_F_grid <- log_F
  mu_F <- exp(log_mu_F)
  F <- exp(log_F)
  F[, !f_active] <- 0
  F[closed_grid] <- 0
  mu_F[, !f_active] <- 0
  if (dat$has_fleet) {
    F_by_fleet <- F; mu_F_by_fleet <- mu_F
    log_mu_F_by_fleet <- log_mu_F
    F <- .F_total(F_by_fleet, dat)
    mu_F <- .F_total(mu_F_by_fleet, dat)
    log_mu_F <- .F_log_total(log_mu_F_by_fleet, dat, f_active)
  }

  M <- mu_M <- exp(log_mu_M)
  if (M_settings$process != "off") {
    iy <- rownames(log_m)
    ia <- names(M_settings$age_blocks)
    M[iy, ia] <- exp(log_m[, M_settings$age_blocks, drop = FALSE])
  }
  log_M <- log(M)
  Z <- F + M
  log_Z <- log(Z)


  ## Population states and recruitment ----

  population <- .population_states(par, dat, Z, simulate, F = F, M = M,
    F_by_fleet = if (dat$has_fleet) F_by_fleet else NULL,
    log_F_by_fleet = if (dat$has_fleet) log_F_grid else NULL,
    covariate_state = covariates$state, N_effects = N_effects, R_effects = R_effects)
  F <- population$F
  Z <- population$Z
  if (!is.null(population$density_effect)) {
    log_mu_M <- log_mu_M + population$density_effect
    mu_M <- exp(log_mu_M)
    M <- population$M
    log_M <- log(M)
    if (simulate && M_settings$process != "off") {
      log_m[] <- log_M[rownames(log_m), M_settings$age_block_start, drop = FALSE]
    }
  }
  total_active <- if (dat$has_fleet) base::rowSums(base::matrix(f_active, n_ages)) > 0L else f_active
  structural_zero <- base::matrix(base::rep(!total_active, each = n_years), n_years, n_ages)
  structural_zero <- structural_zero | base::matrix(base::rep(projection_zero, n_ages), n_years, n_ages)
  if (n_proj > 0 && !is.null(proj_settings$catch)) {
    log_k <- population$log_F_multiplier
    log_F_grid[is_proj, ] <- if (is.matrix(proj_settings$catch)) {
      log_f_last + log_k[is_proj, match(dat$F_columns$fleet, dat$fleets), drop = FALSE]
    } else sweep(log_f_last, 1L, log_k[is_proj], `+`)
  }
  log_F <- if (dat$has_fleet) .F_log_total(log_F_grid, dat, f_active) else log_F_grid
  # A closed fleet may be the only fleet that fishes a given age.
  for (y in partial) {
    open <- f_active & !closed_grid[y, ]
    structural_zero[y, ] <- base::rowSums(base::matrix(open, n_ages)) == 0L
    log_F[y, ] <- .F_log_total(log_F_grid[y, , drop = FALSE], dat, open)
  }
  log_F[structural_zero] <- 0 # finite reporting placeholders, never a positive F
  log_Z <- log(Z)
  log_N <- population$log_N
  pred_log_N <- population$pred_log_N
  log_R <- population$log_R
  log_mu_R <- population$log_mu_R
  log_pred_R <- population$log_pred_R
  eta_R <- population$eta_R
  eta_R_state <- population$eta_R_state
  W <- population$W
  W_catch <- population$W_catch
  if (dat$has_fleet) {
    F_by_fleet <- population$F_by_fleet
    W_catch_by_fleet <- population$W_catch_by_fleet
  }
  P <- population$P
  N <- exp(log_N)
  R <- exp(log_R)
  if (identical(dat$.likelihood_component, "process_innovations")) {
    return(.process_innovations(par, dat, population, log_F,
      if (dat$has_fleet) log_mu_F_by_fleet else log_mu_F, log_mu_M))
  }
  if (simulate) {
    if (dat$rec$type != "off") log_r[] <- log_R[dat$rec$eligible]
    if (N_settings$process != "off") log_n[] <- log_N[n_state_rows, -1L, drop = FALSE]
  }
  if (!is.null(dat$plus_ages)) {
    N_plus <- population$N_plus
    REPORT(N_plus)
    REPORT(P)
  }
  REPORT(W)
  REPORT(W_catch)

  ## Likelihood ----

  jnll <- covariates$process_nll


  ## Recruitment process ----

  jnll <- jnll + .rec_nll(log_R, log_mu_R, par, dat)


  ## N process ----

  if (N_settings$process != "off") {
    eta_log_N <- log_N[n_state_rows, -1L, drop = FALSE] - pred_log_N[n_state_rows, -1L, drop = FALSE]
    sd_n <- .process_sd(par, dat, "N")
    cor <- .process_correlations(par, dat, "N")
    jnll <- jnll - .dprocess_scaled(eta_log_N, sd_n, N_settings$process, cor$phi, cor$rho, cor$arima)
    if (!is.null(projection_innovations)) {
      # The recursion has already removed temporal dependence. Each future
      # innovation, including the first one, retains its within-year covariance.
      process <- if (.process_cor(N_settings$process)) "cor_iid" else "iid"
      jnll <- jnll - .dprocess_scaled(population$eta_n_proj, sd_n, process, rho = cor$rho)
    }
  }

  ## M process ----

  if (M_settings$process != "off") {
    iy <- rownames(log_m)
    ia <- dat$M_settings$age_block_start
    eta_log_m <- log_m - log_mu_M[iy, ia, drop = FALSE]
    sd_m <- .process_sd(par, dat, "M")
    cor <- .process_correlations(par, dat, "M")
    jnll <- jnll - .dprocess_scaled(eta_log_m, sd_m, M_settings$process, cor$phi, cor$rho, cor$arima)
  }

  ## F process ----

  if (dat$has_fleet && F_settings$process != "off") {
    jnll <- jnll - .fleet_F_process(log_f, log_mu_F_by_fleet, par, dat)
  } else if (F_settings$process != "off") {
    eta_log_f <- log_f - .f_state_mean(log_mu_F[!is_proj, , drop = FALSE], dat)
    cor <- .process_correlations(par, dat, "F")
    jnll <- jnll - .dprocess_scaled(eta_log_f, sd_f, F_settings$process, cor$phi, cor$rho, cor$arima)
  }

  ## Observations ----

  log_pred <- numeric(n_obs)
  iya <- sapply(obs_map[, c("year", "age")], as.character)
  log_N_obs <- log_N[iya]
  Z_obs <- Z[iya]
  log_F_obs <- log_F[iya]
  if (dat$has_fleet) {
    rows <- which(obs_map$type == "catch")
    columns <- match(paste(obs_map$fleet[rows], obs_map$age[rows]), paste(dat$F_columns$fleet, dat$F_columns$age))
    log_F_obs[rows] <- log_F_grid[cbind(match(obs_map$year[rows], years), columns)]
  }
  if (ncol(sd_catch_modmat) > 0) {
    log_sd_catch_eff <- drop(sd_catch_modmat %*% log_sd_catch)
  } else {
    log_sd_catch_eff <- rep(0, nrow(sd_catch_modmat))
  }
  if (ncol(sd_index_modmat) > 0) {
    log_sd_index_eff <- drop(sd_index_modmat %*% log_sd_index)
  } else {
    log_sd_index_eff <- rep(0, nrow(sd_index_modmat))
  }
  sd_catch_effects <- .sd_effects(par, dat, "catch", simulate)
  sd_index_effects <- .sd_effects(par, dat, "index", simulate)
  sd_catch <- exp(log_sd_catch_supplied + log_sd_catch_eff + sd_catch_effects$contribution)
  sd_index <- exp(log_sd_index_supplied + log_sd_index_eff + sd_index_effects$contribution)
  sd_obs <- numeric(n_obs)
  sd_obs[obs_map$type == "catch"] <- sd_catch
  sd_obs[obs_map$type == "index"] <- sd_index
  q_coef <- if (identical(index_settings$q_link, "logit")) logit_q else log_q
  q_predictor <- drop(q_modmat %*% q_coef)
  if (!is.null(dat$q_mono_modmat)) {
    q_predictor <- q_predictor + drop(dat$q_mono_modmat %*% dq)
  }
  q_effects <- .q_effects(par, dat, simulate = simulate)
  jnll <- jnll + q_effects$nll + F_effects$nll + M_effects$nll
  if (length(N_effects)) jnll <- jnll + N_effects$nll
  if (length(R_effects)) jnll <- jnll + R_effects$nll
  jnll <- jnll + sd_catch_effects$nll + sd_index_effects$nll
  q_predictor <- q_predictor + q_effects$contribution
  if (length(dat$covariate_terms$q)) q_predictor <- q_predictor +
    .covariate_predictor("q", par, dat, covariates$state, length(q_predictor))
  # Compute log(q) directly to remain stable near the logit boundaries.
  log_q_obs <- if (identical(index_settings$q_link, "logit")) {
    -RTMB::logspace_add(0, -q_predictor)
  } else {
    q_predictor
  }
  log_q_obs <- log_q_obs + q_effects$log_selectivity
  samp_time <- obs_map$samp_time

  ic <- obs_map$type == "catch"
  zero_catch <- ic & obs_map$is_structural
  positive_catch <- ic & !zero_catch
  log_pred[positive_catch] <- log_N_obs[positive_catch] - log(Z_obs[positive_catch]) +
    log(-expm1(-Z_obs[positive_catch])) + log_F_obs[positive_catch]
  log_pred[zero_catch] <- -Inf

  ii <- obs_map$type == "index"
  signed_q_density <- .survey_density_terms(dat)
  if (!is.null(dat$q_power) || length(signed_q_density)) log_q_base <- log_q_obs
  if (!is.null(dat$q_power)) {
    q_power <- .q_power_values(par, dat)
    log_q_obs <- log_q_obs + (q_power - 1) * (log_N_obs[ii] - Z_obs[ii] * samp_time[ii])
  }
  if (length(signed_q_density)) {
    log_q_obs <- log_q_obs + .survey_density_effect(par, signed_q_density,
      log_N, Z, W, samp_time[ii], iya[ii, , drop = FALSE])
  }
  log_pred[ii] <- log_q_obs + log_N_obs[ii] - Z_obs[ii] * samp_time[ii]

  # Internal reporting modes share the fitted population and observation equations.
  if (identical(dat$.likelihood_component, "design")) {
    # Only Tweedie uses dispersion for a zero. Family-specific coordinates
    # are present only for estimated parameters in series with observations.
    has_dispersion <- is_observed & (obs_values > 0 | obs_map$family == "tweedie")
    cov_design <- if (length(dat$covariates)) {
      measured <- vapply(dat$covariates, function(spec) is.finite(spec$y), logical(length(years)))
      covariates$state[measured]
    }
    return(c(log_pred[is_observed], sd_obs[has_dispersion], cov_design, par$logit_rho_obs,
      par$log_y50_catch, par$log_y50_index,
      par$eta_gengamma_Q_catch, par$eta_gengamma_Q_index,
      par$logit_tweedie_power_catch, par$logit_tweedie_power_index))
  }
  delta <- if (.obs_has_delta(dat)) .delta_predictions(dat, par, log_pred, sd_obs, zero_catch)
  positive <- dat$delta$positive
  zero_encounter <- sum(delta$log_p_zero[dat$delta$zero])
  positive_encounter <- delta$log_p_positive[positive]
  gamma_rows <- obs_map$family %in% c("gamma", "delta_gamma")
  gengamma_rows <- .is_gengamma_family(obs_map$family)
  tweedie_rows <- obs_map$family == "tweedie"
  extended_families <- any(gamma_rows | gengamma_rows | tweedie_rows)
  if (extended_families) {
    if (is.null(delta)) {
      delta <- list(log_p_zero = rep(-Inf, n_obs), log_p_positive = numeric(n_obs),
        log_pred_positive = log_pred, log_mean_positive = log_pred)
    }
    log_obs_positive_mean <- delta$log_mean_positive
    lognormal <- obs_map$family == "lognormal"
    log_obs_positive_mean[lognormal] <- log_pred[lognormal] + sd_obs[lognormal]^2 / 2
    tweedie_power <- .tweedie_power(dat, par, sd_obs)
    tw <- which(tweedie_rows & !zero_catch)
    if (length(tw)) {
      components <- .tweedie_components(log_pred[tw], sd_obs[tw], tweedie_power[tw])
      delta$log_p_zero[tw] <- components$log_p_zero
      delta$log_p_positive[tw] <- components$log_p_positive
      log_obs_positive_mean[tw] <- components$log_mean
      # Conditional medians require a numeric CDF and are added when tidying.
      delta$log_pred_positive[tw] <- NA_real_
    }
    structural_tweedie <- which(tweedie_rows & zero_catch)
    delta$log_p_zero[structural_tweedie] <- 0
    delta$log_p_positive[structural_tweedie] <- -Inf
    observation_Q <- .gengamma_shape(dat, par, sd_obs)
    delta$log_obs_positive_mean <- log_obs_positive_mean
    delta$observation_Q <- observation_Q
    delta$tweedie_power <- tweedie_power

    gaussian <- is_observed & lognormal
    normal_positive <- positive[obs_map$family[positive] == "delta_lognormal"]
    observation_nll <- .obs_cor_nll(dat, par, observed, log_pred[gaussian], sd_obs[gaussian]) -
      zero_encounter - sum(positive_encounter) -
      sum(RTMB::dnorm(log_obs[normal_positive], delta$log_pred_positive[normal_positive],
        sd_obs[normal_positive], log = TRUE))

    gamma <- which(is_observed & gamma_rows & obs_values > 0)
    if (length(gamma)) {
      observation_nll <- observation_nll -
        sum(.gamma_log_density(log_obs[gamma], log_obs_positive_mean[gamma], sd_obs[gamma]))
    }
    for (j in seq_along(dat$gengamma$series)) {
      rows <- which(dat$gengamma$group == j & is_observed & obs_values > 0)
      if (length(rows)) {
        series <- dat$gengamma$series[[j]]
        # Keep known values numeric so they remain constant in the RTMB kernel.
        sigma <- if (is.null(series$supplied_scale)) sd_obs[rows[1L]] else series$supplied_scale
        Q <- if (series$fixed) series$Q else observation_Q[rows[1L]]
        observation_nll <- observation_nll - sum(.gengamma_log_density(
          log_obs[rows], log_obs_positive_mean[rows], sigma, Q))
      }
    }
    tw_observed <- which(tweedie_rows & is_observed)
    if (length(tw_observed)) {
      # The positive densities use log-observation measure, as do the other
      # families. Sampled zeros keep their discrete probability mass.
      zero <- tw_observed[obs_values[tw_observed] == 0]
      positive <- tw_observed[obs_values[tw_observed] > 0]
      observation_nll <- observation_nll - sum(delta$log_p_zero[zero])
      if (length(positive)) {
        observation_nll <- observation_nll - sum(
          RTMB::dtweedie(obs_values[positive], mu = exp(log_pred[positive]),
            phi = sd_obs[positive]^2, p = tweedie_power[positive], log = TRUE) +
            log_obs[positive])
      }
    }
  } else if (!is.null(delta)) {
    gaussian_rows <- dat$delta$lognormal
    observation_nll <- .obs_cor_nll(dat, par, observed, log_pred[gaussian_rows], sd_obs[gaussian_rows]) -
      zero_encounter -
      sum(positive_encounter +
        RTMB::dnorm(log_obs[positive], delta$log_pred_positive[positive], sd_obs[positive], log = TRUE))
  } else {
    observation_nll <- .obs_cor_nll(dat, par, observed, log_pred[is_observed], sd_obs[is_observed])
  }
  observation_nll <- observation_nll + covariates$observation_nll
  if (identical(dat$.likelihood_component, "observation")) return(observation_nll)
  if (identical(dat$.likelihood_component, "process")) return(jnll)
  jnll <- jnll + observation_nll
  if (simulate) {
    log_obs <- .draw_log_observations(dat, par, log_pred, sd_obs, delta)
  }
  if (length(dat$covariates)) {
    covariate_state <- covariates$state
    covariate_innovation <- covariates$innovation
    REPORT(covariate_state)
    REPORT(covariate_innovation)
    ADREPORT(covariate_state)
  }

  ## Derived quantities ----

  obs <- exp(log_obs)
  obs[is_missing] <- NA

  zero_F <- projection_zero
  F_full <- apply(F, 1, max)
  log_F_full <- apply(log_F[, total_active, drop = FALSE], 1, max)
  for (y in partial) log_F_full[y] <- max(log_F[y, !structural_zero[y, ]])
  selectivity <- exp(sweep(log_F, 1, log_F_full, `-`))
  selectivity[structural_zero] <- 0
  if (any(zero_F)) {
    zero <- which(zero_F)
    if (length(zero)) selectivity[zero, ] <- selectivity[rep(max(which(!is_proj)), length(zero)), , drop = FALSE]
  }

  ia <- as.character(F_settings$mean_ages)
  F_bar <- rowSums(F[, ia, drop = FALSE] * N[, ia, drop = FALSE]) / rowSums(N[, ia, drop = FALSE])
  # Fixed zero catches imply exactly zero F; avoid log(0) in ADREPORT.
  zero_F_bar <- zero_F | !any(total_active[match(F_settings$mean_ages, ages)])
  log_F_bar <- numeric(n_years)
  active_mean <- intersect(ia, as.character(ages[total_active]))
  if (length(active_mean)) log_F_bar <- Reduce(RTMB::logspace_add,
    lapply(active_mean, function(a) log_F[, a] + log_N[, a])) -
    Reduce(RTMB::logspace_add, lapply(ia, function(a) log_N[, a]))
  for (y in partial) {
    included <- ia[!structural_zero[y, match(ia, ages)]]
    zero_F_bar[y] <- !length(included)
    if (length(included)) log_F_bar[y] <- Reduce(RTMB::logspace_add,
      log_F[y, included] + log_N[y, included]) - Reduce(RTMB::logspace_add, log_N[y, ia])
  }
  log_F_bar[zero_F_bar] <- 0
  log_F_full[zero_F] <- 0
  ia <- as.character(M_settings$mean_ages)
  M_bar <- rowSums(M[, ia, drop = FALSE] * N[, ia, drop = FALSE]) / rowSums(N[, ia, drop = FALSE])
  log_M_bar <- log(M_bar)

  N_total <- rowSums(N)
  log_N_total <- log(N_total)
  B <- W * N
  B_total <- rowSums(B)
  S <- population$S
  S_total <- rowSums(S)

  # Keep log(0) and division by zero off the derivative tape when all
  # stock weights are zero. Include older ages hidden in the plus group.
  zero_B <- base::rowSums(dat$W) == 0
  if (!is.null(dat$plus_ages)) zero_B <- zero_B & base::rowSums(dat$W_plus_input) == 0
  log_B_total <- log(B_total + zero_B)
  log_S_total <- log(S_total + zero_B)
  if (any(zero_B)) {
    log_B_total[zero_B] <- -Inf
    log_S_total[zero_B] <- -Inf
  }

  pred <- exp(log_pred)
  C_obs <- C_pred <- empty_mat
  if (dat$has_fleet) {
    catch_by_fleet <- .F_matrix(obs[ic], dat)
    catch_pred_by_fleet <- .F_matrix(pred[ic], dat)
    C_obs <- .F_total(catch_by_fleet, dat)
    C_pred <- .F_total(catch_pred_by_fleet, dat)
  } else {
    C_obs[] <- obs[ic]
    C_pred[] <- pred[ic]
  }
  total_catch <- rowSums(C_obs, na.rm = TRUE)
  if (dat$has_fleet) total_catch <- rowSums(catch_by_fleet, na.rm = TRUE)
  total_catch_pred <- rowSums(C_pred, na.rm = TRUE)
  total_yield <- rowSums(C_obs * W_catch, na.rm = TRUE)
  total_yield_pred <- rowSums(C_pred * W_catch, na.rm = TRUE)
  if (dat$has_fleet) {
    yield_by_fleet <- catch_by_fleet * W_catch_by_fleet
    yield_pred_by_fleet <- catch_pred_by_fleet * W_catch_by_fleet
    total_yield <- rowSums(yield_by_fleet, na.rm = TRUE)
    total_yield_pred <- rowSums(yield_pred_by_fleet, na.rm = TRUE)
  }

  # Assign each biomass change and the corresponding removals to the starting year.
  from <- seq_len(n_years - 1L)
  production <- total_yield_pred[from] + (B_total[from + 1L] - B_total[from])
  production_rate <- production / (B_total[from] + zero_B[from])
  if (any(zero_B[from])) production_rate[zero_B[from]] <- NA_real_
  ADREPORT(production)
  ADREPORT(production_rate)

  # Conditional draws need natural-scale predictions, including exact zeros.
  # Keep these values off the ordinary fit's uncertainty-reporting tape.
  if (isTRUE(dat$.sample_reports)) {
    ADREPORT(N_total)
    ADREPORT(B_total)
    ADREPORT(S_total)
    ADREPORT(R)
    ADREPORT(F_bar)
    ADREPORT(M_bar)
    ADREPORT(pred)
    ADREPORT(total_yield_pred)
    if (dat$has_fleet) {
      total_yield_pred_by_fleet <- matrix(0, n_years, length(dat$fleets))
      for (f in seq_along(dat$fleets)) {
        columns <- dat$F_columns$fleet == dat$fleets[f]
        total_yield_pred_by_fleet[, f] <- rowSums(yield_pred_by_fleet[, columns, drop = FALSE])
      }
      ADREPORT(total_yield_pred_by_fleet)
    }
    return(jnll)
  }

  ## Output ----

  REPORT(R)
  REPORT(N)
  REPORT(N_total)
  REPORT(M)
  REPORT(mu_M)
  REPORT(M_bar)
  REPORT(F)
  REPORT(mu_F)
  if (dat$has_fleet) {
    F_fleet <- .F_array(F_by_fleet, dat)
    mu_F_fleet <- .F_array(mu_F_by_fleet, dat)
    W_catch_fleet <- .F_array(W_catch_by_fleet, dat)
    catch_by_fleet <- .F_array(catch_by_fleet, dat)
    catch_pred_by_fleet <- .F_array(catch_pred_by_fleet, dat)
    yield_by_fleet <- .F_array(yield_by_fleet, dat)
    yield_pred_by_fleet <- .F_array(yield_pred_by_fleet, dat)
    REPORT(F_fleet); REPORT(mu_F_fleet); REPORT(W_catch_fleet)
    F_full_fleet <- log_F_full_fleet <- matrix(0, n_years, length(dat$fleets),
      dimnames = list(year = years, fleet = dat$fleets))
    for (f in seq_along(dat$fleets)) {
      columns <- which(dat$F_columns$fleet == dat$fleets[f] & f_active)
      F_full_fleet[, f] <- apply(F_by_fleet[, columns, drop = FALSE], 1, max)
      log_F_full_fleet[, f] <- apply(log_F_grid[, columns, drop = FALSE], 1, max)
    }
    log_F_full_fleet[closed] <- 0
    REPORT(F_full_fleet)
    ADREPORT(log_F_full_fleet)
    REPORT(catch_by_fleet); REPORT(catch_pred_by_fleet)
    REPORT(yield_by_fleet); REPORT(yield_pred_by_fleet)
    zero <- base::matrix(base::rep(!f_active, each = n_years), n_years, nrow(dat$F_columns)) |
      closed_grid
    log_F_fleet <- .F_array(log_F_grid, dat)
    log_F_fleet[which(zero)] <- 0
    ADREPORT(log_F_fleet)
    if (!is.null(F_settings$mu_form)) {
      log_mu_F_fleet <- .F_array(log_mu_F_by_fleet, dat)
      log_mu_F_fleet[which(base::rep(!f_active, each = n_years))] <- 0
      ADREPORT(log_mu_F_fleet)
    }
  }
  if (F_settings$process == "off" || !is.null(dat$F_mono_modmat) || any(vapply(dat$F_terms, .is_selectivity_curve, logical(1)))) {
    ADREPORT(log_mu_F)
  }
  if (F_settings$process == "off" || dat$has_fleet) {
    ADREPORT(log_F)
  }
  REPORT(F_full)
  ADREPORT(log_F_full)
  REPORT(F_bar)
  REPORT(selectivity)
  REPORT(Z)
  REPORT(B)
  REPORT(B_total)
  REPORT(production)
  REPORT(production_rate)
  REPORT(S)
  REPORT(S_total)

  if (F_settings$process != "off" && !dat$process_sd$F$default) {
    sd_F <- .process_sd_surface(par, dat, "F")
    log_sd_F <- log(sd_F + matrix(rep(!f_active, each = n_years), n_years, length(f_active)))
    if (dat$has_fleet) {
      sd_F <- .F_array(sd_F, dat)
      log_sd_F <- .F_array(log_sd_F, dat)
    }
    REPORT(sd_F)
    ADREPORT(log_sd_F)
  }
  if (N_settings$process != "off" && !dat$process_sd$N$default) {
    sd_N <- .process_sd_surface(par, dat, "N")
    log_sd_N <- log(sd_N)
    REPORT(sd_N)
    ADREPORT(log_sd_N)
  }
  if (M_settings$process != "off" && !dat$process_sd$M$default) {
    sd_M <- .process_sd_surface(par, dat, "M")
    log_sd_M <- log(sd_M)
    REPORT(sd_M)
    ADREPORT(log_sd_M)
  }

  arima_coef <- .arima_report(par, dat)
  if (length(arima_coef)) {
    REPORT(arima_coef)
    ADREPORT(arima_coef)
  }
  rec_log_mean <- log_mu_R[dat$rec$eligible]
  rec_log_prediction <- log_pred_R[dat$rec$eligible]
  rec_residual <- if (dat$rec$type == "rw") eta_R[dat$rec$eligible] else eta_R_state[dat$rec$eligible]
  if (dat$rec$type == "arima" && dat$rec$integrated) {
    rec_residual <- eta_R_state[dat$rec$eligible] - eta_R_state[dat$rec$eligible - 1L]
  }
  rec_innovation <- eta_R[dat$rec$eligible]
  REPORT(rec_log_mean)
  REPORT(rec_log_prediction)
  ADREPORT(rec_log_mean)
  ADREPORT(rec_log_prediction)
  if (dat$rec$type != "off") {
    REPORT(rec_residual)
    REPORT(rec_innovation)
    ADREPORT(rec_residual)
    ADREPORT(rec_innovation)
  }
  if (!is.null(dat$rec$curve)) {
    rec_log_parent <- log_S_total[dat$rec$eligible - dat$rec$curve$lag]
    REPORT(rec_log_parent)
    ADREPORT(rec_log_parent)
  }

  REPORT(total_catch)
  REPORT(total_catch_pred)
  REPORT(total_yield)
  REPORT(total_yield_pred)

  REPORT(log_pred)
  if (!is.null(delta)) {
    log_p_zero <- delta$log_p_zero
    log_p_positive <- delta$log_p_positive
    log_pred_positive <- delta$log_pred_positive
    REPORT(log_p_zero)
    REPORT(log_p_positive)
    REPORT(log_pred_positive)
  }

  if (extended_families) {
    REPORT(log_obs_positive_mean)
    REPORT(observation_Q)
    if (.obs_has_tweedie(dat)) {
      REPORT(tweedie_power)
      tweedie_power_report <- tweedie_power[match(seq_along(dat$tweedie$series), dat$tweedie$group)]
      REPORT(tweedie_power_report)
      ADREPORT(tweedie_power_report)
    }
    if (length(dat$gengamma$series)) {
      gengamma_Q_report <- observation_Q[match(seq_along(dat$gengamma$series), dat$gengamma$group)]
      REPORT(gengamma_Q_report)
      ADREPORT(gengamma_Q_report)
    }
  }
  REPORT(log_obs)
  REPORT(sd_obs)
  REPORT(log_q_obs)
  if (!is.null(dat$q_power) || length(signed_q_density)) {
    REPORT(log_q_base)
    ADREPORT(log_q_base)
  }
  if (!is.null(dat$q_power)) REPORT(q_power)
  q_link_prediction <- if (identical(index_settings$q_link, "logit")) {
    if (any(vapply(dat$q_terms, .is_selectivity_curve, logical(1)))) {
      log_q_obs - log(-expm1(log_q_obs))
    } else {
      q_predictor
    }
  } else {
    log_q_obs
  }
  ADREPORT(q_link_prediction)
  eta_q_increments <- q_effects$rw_increments
  REPORT(eta_q_increments)
  if (length(eta_q_increments)) ADREPORT(eta_q_increments)
  eta_mu_F_increments <- F_effects$rw_increments
  eta_mu_M_increments <- M_effects$rw_increments
  REPORT(eta_mu_F_increments)
  REPORT(eta_mu_M_increments)
  if (length(eta_mu_F_increments)) ADREPORT(eta_mu_F_increments)
  if (length(eta_mu_M_increments)) ADREPORT(eta_mu_M_increments)
  eta_q_smooth <- .smooth_function_values(par,dat,"q",q_effects)
  eta_mu_F_smooth <- .smooth_function_values(par,dat,"F",F_effects)
  if (length(eta_q_smooth)) { REPORT(eta_q_smooth); ADREPORT(eta_q_smooth) }
  if (length(eta_mu_F_smooth)) { REPORT(eta_mu_F_smooth); ADREPORT(eta_mu_F_smooth) }
  if (length(N_effects)) {
    eta_mu_N_smooth <- .smooth_function_values(par, dat, "N", N_effects)
    REPORT(eta_mu_N_smooth)
    ADREPORT(eta_mu_N_smooth)
  }
  if (any(vapply(dat$M_terms, function(term) term$type == "smooth", logical(1)))) {
    eta_mu_M_smooth <- .smooth_function_values(par, dat, "M", M_effects)
    REPORT(eta_mu_M_smooth)
    ADREPORT(eta_mu_M_smooth)
  }
  if (length(R_effects)) {
    eta_mu_R_smooth <- .smooth_function_values(par, dat, "R", R_effects)
    REPORT(eta_mu_R_smooth)
    ADREPORT(eta_mu_R_smooth)
  }
  eta_sd_catch_smooth <- .smooth_function_values(par, dat, "sd_catch", sd_catch_effects)
  eta_sd_index_smooth <- .smooth_function_values(par, dat, "sd_index", sd_index_effects)
  if (length(eta_sd_catch_smooth)) {
    REPORT(eta_sd_catch_smooth)
    ADREPORT(eta_sd_catch_smooth)
  }
  if (length(eta_sd_index_smooth)) {
    REPORT(eta_sd_index_smooth)
    ADREPORT(eta_sd_index_smooth)
  }
  eta_sd_catch_increments <- sd_catch_effects$rw_increments
  eta_sd_index_increments <- sd_index_effects$rw_increments
  REPORT(eta_sd_catch_increments)
  REPORT(eta_sd_index_increments)
  if (length(eta_sd_catch_increments)) ADREPORT(eta_sd_catch_increments)
  if (length(eta_sd_index_increments)) ADREPORT(eta_sd_index_increments)

  ADREPORT(log_R)
  ADREPORT(log_N_total)
  ADREPORT(log_B_total)
  ADREPORT(log_S_total)
  ADREPORT(log_F_bar)
  ADREPORT(log_M_bar)
  if (!is.null(projection_innovations)) {
    log_n_projection <- log_N[is_proj, -1L, drop = FALSE]
    REPORT(log_n_projection)
    ADREPORT(log_n_projection)
  }
  if (N_settings$init %in% c("mono", "capped")) {
    initial_log_N <- log_N[1, -1]
    REPORT(initial_log_N)
    ADREPORT(initial_log_N)
  }

  if (simulate) {
    sims <- c(if (F_settings$process != "off") list(log_f = log_f), list(
      log_r = if (dat$rec$type == "off") setNames(log_R[dat$rec$eligible], dat$years[dat$rec$eligible]) else log_r,
      log_obs = log_obs
    ))
    sims$log_r0 <- par$log_r0
    if (!is.null(par$log_r_init)) sims$log_r_init <- par$log_r_init
    if (N_settings$init %in% c("free", "latent")) {
      sims$log_n0 <- log_n0
    }
    if (N_settings$process != "off") {
      sims$log_n <- log_n
      if (!is.null(projection_innovations)) sims$eta_n_proj <- population$eta_n_proj
    }
    if (M_settings$process != "off") {
      sims$log_m <- log_m
    }
    if (length(dat$covariates)) {
      sims$covariate_obs <- .draw_covariate_observations(covariates$state, dat)
      sims <- c(sims, covariates$parameters)
    }
    return(c(
      sims, q_effects$parameters, F_effects$parameters, M_effects$parameters,
      sd_catch_effects$parameters, sd_index_effects$parameters,
      N_effects$parameters, R_effects$parameters
    ))
  }

  jnll
}
