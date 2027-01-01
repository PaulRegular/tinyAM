#' Tidy a matrix or array into long format
#'
#' @description
#' Convert a matrix or array `x` into a data frame with one row per cell,
#' one column per dimension (using the dimension names if available), and a
#' value column.
#'
#' @param x A matrix or array. Works with 2D or higher dimensions.
#' @param value_name Character scalar: name of the value column. Default `"x"`.
#' @param require_dimnames Logical; if `TRUE` (default), error if any dimension
#'   of `x` lacks names. If `FALSE`, fallback names like `Var1`, `Var2`, … are used.
#'
#' @details
#' Internally uses [base::as.data.frame.table()] to reshape `x`. After reshaping,
#' dimension columns other than `fleet` pass through [utils::type.convert()]
#' with `as.is = TRUE`. Numeric-like labels (e.g., `"1"`, `"2.5"`) become
#' numeric. Fleet labels remain character values.
#'
#' @return
#' A data frame with `length(x)` rows, one column per dimension, and a value
#' column named `value_name`.
#'
#' @examples
#' m <- matrix(1:6, nrow = 2, dimnames = list(age = c("2", "3"), year = c("2001", "2002", "2003")))
#' tidy_array(m)
#'
#' a <- array(1:8,
#'   dim = c(2, 2, 2),
#'   dimnames = list(age = c("2", "3"), year = c("2001", "2002"), area = c("N", "S"))
#' )
#' tidy_array(a, value_name = "val")
#'
#' # Permissive mode if dimnames are missing:
#' dimnames(m) <- NULL
#' tidy_array(m, require_dimnames = FALSE)
#'
#' @export
tidy_array <- function(x, value_name = "x", require_dimnames = TRUE) {
  if (!is.matrix(x) && !is.array(x)) {
    cli::cli_abort("{.arg x} must be a matrix or array.")
  }

  nm <- dimnames(x)

  if (require_dimnames) {
    if (is.null(nm) || any(vapply(nm, is.null, logical(1)))) {
      cli::cli_abort("All dimensions must have names (dimnames). Set {.code require_dimnames = FALSE} to allow defaults.")
    }
  }

  # Melt to data.frame; dimension columns come first
  df <- as.data.frame.table(x, responseName = value_name, stringsAsFactors = FALSE)

  k <- length(dim(x))
  if (k > 0) {
    columns <- setdiff(seq_len(k), which(names(df)[seq_len(k)] == "fleet"))
    df[columns] <- lapply(df[columns], type.convert, as.is = TRUE)
  }

  df
}


#' Tidy observed, predicted, and residual diagnostics
#'
#' @description
#' Collect catch and survey observations, predictions, dispersion scales and
#' residuals from a fitted model. Residual calculations follow the selected
#' [observation family][observation_families].
#'
#' @param fit A fitted `tam_fit` object returned by [fit_tam()].
#' @param interval Confidence level for combined catchability intervals.
#' @param add_osa_res Logical; calculate one-step-ahead residuals?
#' @param method OSA algorithm; defaults to `"oneStepGaussianOffMode"`.
#'   See [add_osa_residuals()] for supported choices and computation details.
#' @param ... Arguments to pass to [RTMB::oneStepPredict()].
#' @param residual_seed Optional nonnegative integer seed for the Gaussian draw
#'   and randomization of observed zeros. Defaults to the stored seed or 123456.
#' @param quantile_method `"auto"`, `"mle-mvn"` or `"mle-eb"`, as in
#'   [residuals.tam_fit()]. With `NULL`, retain stored residuals when available
#'   and use the automatic choice otherwise.
#'
#' @details
#' For lognormal observations, `pred` is the median and `sd` is the marginal
#' SD of log observations. For Gamma and generalized gamma, `pred` is the
#' arithmetic mean. For delta and Tweedie families, `pred` is the arithmetic
#' mean including zeros. For delta families `sd` describes the positive
#' component.
#'
#' If any observation family in the fit is non-lognormal, both tables include
#' additional columns. `family` identifies the observation family and
#' `sd_scale` identifies a log SD, CV, Prentice scale or square root of Tweedie
#' dispersion. `pred_scale` identifies the scale of `pred`. `pred_mean` gives
#' the arithmetic mean. `pred_positive_mean` and `pred_positive_median` give
#' the mean and median of the positive component.
#'
#' Delta and Tweedie rows include zero and positive
#' probabilities (`p_zero`, `p_positive` and their logs). Delta rows identify
#' `delta_type`. Generalized gamma rows include the signed `gengamma_Q`.
#' Tweedie rows report `tweedie_power` and `tweedie_phi` and use response-scale
#' Pearson residuals. Other standardized residuals use the positive
#' component's log mean and log SD.
#' Standardized residuals (`std_res`) use fitted states. Quantile residuals
#' (`quantile_res`) use one conditional Gaussian draw when fitted random effects
#' and usable precision are available. All-lognormal fits without random effects
#' use standardized residuals in the default plots. The `quantile_method` and
#' `quantile_status` columns identify the calculation and any fallback. Both
#' residual types use the marginal distribution of correlated observations.
#' Marginal residuals do not remove this correlation. One-step-ahead (OSA)
#' residuals use a different predictive calculation. They are available for
#' all-lognormal fits without measured latent covariates. See [tinyAM-model]
#' for the equations and [residuals.tam_fit()] for residual methods.
#' OSA calculation rebuilds a temporary objective at stored fitted parameters;
#' it does not refit fixed parameters or modify the fitted objective.
#' With `add_osa_res = TRUE`, it computes the requested method afresh and records
#' its settings and observation coverage. `osa_method` identifies the algorithm
#' beside `osa_res`. To retain diagnostics while preserving existing observation
#' tables and confidence intervals, use [add_osa_residuals()].
#' When stockassessment is loaded, one-step residuals run sequentially: the
#' upstream TMB parallel helper cannot select between SAM and RTMB libraries.
#'
#' @return
#' A named list with two data frames:
#'
#' - **catch**: original columns plus `pred`, `sd`, and `std_res`.
#' - **index**: original columns plus `pred`, `sd`, `q`, and `std_res`.
#'   Combined catchability intervals are `q_lwr`/`q_upr`; `q_se` is on the
#'   selected link scale named in `q_se_scale`. They include uncertainty across
#'   the full formula, rather than combining separate coefficient SEs.
#'   With [density_dependent()] or [q_power()], `q` is effective catchability.
#'   Columns `q_base` and `q_base_lwr`/`q_base_upr`/`q_base_se` give the
#'   baseline before density effects. Baseline-q SEs are on the log scale.
#'   Its unit is unspecified where density effects apply, because it depends on
#'   the predictor's units and exponent. `q_power` gives the index exponent
#'   for `q_power(N)` or `density_dependent(N)`.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' obs_pred <- tidy_obs_pred(fit)
#' head(obs_pred$catch)
#' head(obs_pred$index)
#'
#' @seealso [fit_tam()], [tidy_rep()], [tidy_sdrep()], [tidy_pop()]
#' @export

tidy_obs_pred <- function(fit, add_osa_res = FALSE, interval = .95,
                          method = "oneStepGaussianOffMode", ..., residual_seed = NULL,
                          quantile_method = NULL) {
  fit <- .require_tam_fit(fit, arg = "fit")
  .osa_method(method, list(...))
  .validate_interval(interval)
  obs_pred <- .tidy_obs_predictions(fit, interval)
  obs_pred <- .observation_quantiles(fit, obs_pred, quantile_method, residual_seed)
  if (add_osa_res) {
    osa <- .compute_osa_residuals(fit, method, list(...))
    obs_pred <- .attach_osa_tables(obs_pred, osa$tables, osa$metadata)
  }
  attr(obs_pred, "interval") <- interval
  obs_pred
}

.tidy_obs_predictions <- function(fit, interval = .95, positive_medians = TRUE) {
  obs_pred <- fit$dat$obs[c("catch", "index")]
  pred <- split(exp(fit$rep$log_pred), fit$dat$obs_map$type)
  log_pred <- split(fit$rep$log_pred, fit$dat$obs_map$type)
  sd <- split(fit$rep$sd_obs, fit$dat$obs_map$type)

  obs_pred$catch$pred <- pred$catch
  obs_pred$catch$sd <- sd$catch
  obs_pred$catch$std_res <- with(obs_pred$catch, ifelse(obs == 0, NA, (log(obs) - log_pred$catch) / sd))

  n_index <- nrow(obs_pred$index)
  obs_pred$index$pred <- if (is.null(pred$index)) rep(NA_real_, n_index) else pred$index
  obs_pred$index$sd <- if (is.null(sd$index)) rep(NA_real_, n_index) else sd$index
  obs_pred$index$q <- if (is.null(fit$rep$log_q_obs)) rep(NA_real_, n_index) else exp(fit$rep$log_q_obs)
  units <- .data_units(fit$dat$obs)
  index_units <- unname(units$index[as.character(obs_pred$index$survey)])
  obs_pred$index$q_unit <- vapply(index_units, .q_unit, character(1), numbers = units$numbers)
  obs_pred$index$q_lwr <- obs_pred$index$q_upr <- obs_pred$index$q_se <- rep(NA_real_, n_index)
  obs_pred$index$q_se_scale <- rep(fit$dat$index_settings$q_link, n_index)
  has_q_base <- !is.null(fit$rep$log_q_base)
  if (has_q_base) {
    obs_pred$index$q_base <- exp(fit$rep$log_q_base)
    active_density <- .survey_density_rows(fit$dat)
    if (!is.null(fit$dat$q_power)) {
      active_density <- active_density | fit$dat$q_power$index > 0L
      obs_pred$index$q_power <- as.numeric(fit$rep$q_power)
    }
    obs_pred$index$q_base_unit <- obs_pred$index$q_unit
    obs_pred$index$q_base_unit[active_density] <- NA_character_
    obs_pred$index$q_base_lwr <- obs_pred$index$q_base_upr <- obs_pred$index$q_base_se <- NA_real_
    obs_pred$index$q_base_se_scale <- "log"
  }
  if (!is.null(fit[["sdrep"]])) {
    estimate <- as.list(fit[["sdrep"]], "Estimate", report = TRUE)$q_link_prediction
    error <- as.list(fit[["sdrep"]], "Std. Error", report = TRUE)$q_link_prediction
    if (!is.null(estimate)) {
      estimate <- as.numeric(estimate)
      error <- as.numeric(error)
      z <- stats::qnorm(.5 + interval / 2)
      inverse <- if (identical(fit$dat$index_settings$q_link, "logit")) stats::plogis else exp
      obs_pred$index$q_lwr <- inverse(estimate - z * error)
      obs_pred$index$q_upr <- inverse(estimate + z * error)
      obs_pred$index$q_se <- error
    }
    if (has_q_base) {
      estimate <- as.list(fit$sdrep, "Estimate", report = TRUE)$log_q_base
      error <- as.list(fit$sdrep, "Std. Error", report = TRUE)$log_q_base
      if (!is.null(estimate)) {
        z <- stats::qnorm(.5 + interval / 2)
        obs_pred$index$q_base_lwr <- exp(as.numeric(estimate) - z * as.numeric(error))
        obs_pred$index$q_base_upr <- exp(as.numeric(estimate) + z * as.numeric(error))
        obs_pred$index$q_base_se <- as.numeric(error)
      }
    }
  }
  obs_pred$index$std_res <- if (!n_index) numeric() else
    with(obs_pred$index, ifelse(obs == 0, NA, (log(obs) - log_pred$index) / sd))

  if (.obs_has_non_lognormal(fit$dat)) {
    map <- fit$dat$obs_map
    for (name in names(obs_pred)) {
      rows <- which(map$type == name)
      d <- obs_pred[[name]]
      d$family <- map$family[rows]
      d$delta_type <- map$delta_type[rows]
      d$is_structural <- map$is_structural[rows]
      d$is_observed <- map$is_observed[rows]
      d$log_p_zero <- fit$rep$log_p_zero[rows]
      d$log_p_positive <- fit$rep$log_p_positive[rows]
      d$log_p_zero[d$is_structural] <- 0
      d$log_p_positive[d$is_structural] <- -Inf
      d$log_pred_positive <- fit$rep$log_pred_positive[rows]
      d$p_zero <- exp(d$log_p_zero)
      d$p_positive <- exp(d$log_p_positive)
      gamma <- .positive_family(d$family) == "gamma"
      gengamma <- .is_gengamma_family(d$family)
      tweedie <- d$family == "tweedie"
      d$sd_scale <- rep("log SD", nrow(d))
      d$sd_scale[gamma] <- "CV"
      d$sd_scale[gengamma] <- "Prentice scale"
      d$sd_scale[tweedie] <- "sqrt(phi)"
      d$gengamma_Q <- rep(NA_real_, nrow(d))
      if (any(gengamma)) d$gengamma_Q[gengamma] <- fit$rep$observation_Q[rows[gengamma]]
      if (!is.null(fit$rep$tweedie_power)) {
        d$tweedie_power <- fit$rep$tweedie_power[rows]
        d$tweedie_phi <- rep(NA_real_, nrow(d))
        d$tweedie_phi[tweedie] <- d$sd[tweedie]^2
      }
      d$log_obs_positive_mean <- d$log_pred_positive + d$sd^2 / 2
      other_mean <- gamma | gengamma | tweedie
      if (any(other_mean)) {
        d$log_obs_positive_mean[other_mean] <- fit$rep$log_obs_positive_mean[rows[other_mean]]
      }
      log_center <- d$log_pred_positive
      log_sd <- d$sd

      other <- which((gamma | gengamma) & !d$is_structural)
      for (family in unique(d$family[other])) {
        i <- other[d$family[other] == family]
        moments <- .positive_log_summary(family, d$log_obs_positive_mean[i],
          d$sd[i], d$gengamma_Q[i])
        d$log_pred_positive[i] <- moments$median_log
        log_center[i] <- moments$mean_log
        log_sd[i] <- moments$sd_log
      }
      if (any(tweedie)) {
        i <- which(tweedie & !d$is_structural)
        d$log_pred_positive[tweedie] <- NA_real_
        if (positive_medians) {
          d$log_pred_positive[i] <- .tweedie_log_positive_median(log_pred[[name]][i],
            d$sd[i], d$tweedie_power[i], d$log_p_positive[i])
        }
      }

      mean_prediction <- d$family != "lognormal"
      d$pred_scale <- rep("median", nrow(d))
      d$pred_scale[mean_prediction] <- "mean"
      d$pred_positive_mean <- exp(d$log_obs_positive_mean)
      d$pred_positive_median <- exp(d$log_pred_positive)
      d$pred_mean <- d$pred_positive_mean
      d$pred_mean[mean_prediction] <- d$pred[mean_prediction]
      d$pred_mean[d$is_structural] <- 0
      d$log_res <- d$std_res <- rep(NA_real_, nrow(d))
      positive <- which(d$is_observed & d$obs > 0)
      log_obs <- log(d$obs[positive])
      d$log_res[positive] <- log_obs - d$log_pred_positive[positive]
      i <- positive[!tweedie[positive]]
      d$std_res[i] <- (log(d$obs[i]) - log_center[i]) / log_sd[i]
      i <- which(tweedie & d$is_observed)
      log_mean <- log_pred[[name]][i]
      log_response_sd <- log(d$sd[i]) + d$tweedie_power[i] * log_mean / 2
      d$std_res[i] <- exp(log(d$obs[i]) - log_response_sd) - exp(log_mean - log_response_sd)
      d$log_pred_positive[d$is_structural] <- NA_real_
      d$log_obs_positive_mean[d$is_structural] <- NA_real_
      d$pred_positive_median[d$is_structural] <- NA_real_
      d$pred_positive_mean[d$is_structural] <- NA_real_
      obs_pred[[name]] <- d
    }
  }
  obs_pred
}

.tweedie_unit_dispersion <- function(log_mean, sd, power) {
  exp(2 * log(sd) + (power - 2) * log_mean)
}

.observation_family_label <- function(family, delta_type = NULL) {
  labels <- c(lognormal = "Lognormal", gamma = "Gamma", gengamma = "Generalized gamma",
    delta_lognormal = "Delta lognormal", delta_gamma = "Delta Gamma",
    delta_gengamma = "Delta generalized gamma", tweedie = "Tweedie")
  label <- unname(labels[as.character(family)])
  type <- which(.is_delta_family(family) & !is.na(delta_type))
  label[type] <- paste0(label[type], " (", delta_type[type], ")")
  label
}

.tweedie_log_cdf <- function(log_y, log_mean, sd, power, lower.tail) {
  .require_tweedie()
  log_y <- log_y - log_mean
  phi <- .tweedie_unit_dispersion(log_mean, sd, power)
  out <- rep(NA_real_, length(log_y))
  valid <- which(!is.na(log_y) & is.finite(phi) & phi > 0 & is.finite(power))
  out[valid[log_y[valid] == Inf]] <- if (lower.tail) 0 else -Inf
  valid <- valid[log_y[valid] < Inf]
  for (p in unique(power[valid])) {
    rows <- valid[power[valid] == p]
    out[rows] <- tweedie::ptweedie(exp(log_y[rows]), mu = 1, phi = phi[rows],
      power = p, lower.tail = lower.tail, log.p = TRUE)
  }
  out
}

.tweedie_log_positive_median <- function(log_mean, sd, power, log_positive) {
  .require_tweedie()
  phi <- .tweedie_unit_dispersion(log_mean, sd, power)
  # The conditional median cuts the positive probability mass in half. The
  # upper-tail target remains identifiable when the lower tail rounds to one.
  log_tail <- log_positive - log(2)
  probability <- -expm1(log_tail)
  out <- rep(NA_real_, length(log_mean))
  valid <- which(is.finite(log_mean) & is.finite(log_tail) & is.finite(phi) &
    phi > 0 & is.finite(power))
  for (p in unique(power[valid])) {
    rows <- valid[power[valid] == p & probability[valid] < 1]
    if (!length(rows)) next
    out[rows] <- log(tweedie::qtweedie(probability[rows], mu = 1, phi = phi[rows], power = p))
  }
  for (i in valid[!is.finite(out[valid])]) {
    objective <- function(log_y) {
      .tweedie_log_cdf(log_y, 0, sqrt(phi[i]), power[i], lower.tail = FALSE) - log_tail[i]
    }
    lower <- log(.Machine$double.xmin)
    # Twice the conditional mean is an upper bound on a positive median.
    upper <- min(-log_tail[i], log(.Machine$double.xmax))
    lower_value <- objective(lower)
    upper_value <- objective(upper)
    if (!is.na(lower_value) && lower_value >= 0 && !is.na(upper_value) && upper_value <= 0) {
      out[i] <- stats::uniroot(objective, c(lower, upper), f.lower = lower_value,
        f.upper = upper_value, tol = 1e-9)$root
    }
  }
  out[!is.finite(out)] <- NA_real_
  log_mean + out
}

.population_summary_names <- c(N_total = "abundance", B_total = "biomass",
  S_total = "ssb", R = "recruitment")
.production_reports <- c(production = "production", production_rate = "production_rate")
.annual_reports <- c(.population_summary_names, F_bar = "F_bar", M_bar = "M_bar",
  .production_reports)

#' Tidy reported trends
#'
#' @description
#' Convert annual series and year-by-age arrays in `fit$rep` to data frames.
#'
#' @param fit A fitted `tam_fit` object returned by [fit_tam()].
#'
#' @return
#' A named list of data frames (e.g., `N`, `N_total`, `S_total`, `F`, `F_bar`),
#' where each data frame has one column per dimension (e.g., `year`, `age`),
#' a value column `est`, and an `is_proj` column.
#' `production` and `production_rate` cover years with a following biomass
#' estimate. See [tinyAM-model] for their definitions.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' trends <- tidy_rep(fit)
#' names(trends)
#' head(trends$N)
#'
#' @seealso [tidy_obs_pred()], [tidy_sdrep()], [tidy_pop()], [tidy_array()]
#' @export

tidy_rep <- function(fit) {
  if (.is_tam_fit(fit)) {
    dat <- fit$dat
    rep <- fit$rep
  } else if (is.list(fit) && !is.null(fit$dat) && !is.null(fit$rep)) {
    dat <- fit$dat
    rep <- fit$rep
  } else {
    cli::cli_abort(c(
      "`{.arg fit}` must be either a {.cls tam_fit} or a list with",
      "an {.field dat} element and an {.field rep} element."
    ))
  }

  if (is.null(dat$years) || is.null(dat$is_proj)) {
    cli::cli_abort("`{.arg fit}$dat` must provide `years` and `is_proj` vectors.")
  }

  if (length(dat$years) != length(dat$is_proj)) {
    cli::cli_abort("`{.arg fit}$dat$is_proj` must align with `{.arg fit}$dat$years`.")
  }

  keep <- vapply(
    rep, function(x) length(dim(x)) >= 2L || length(x) == length(dat$years),
    logical(1)
  )
  keep[names(keep) %in% .production_reports] <- TRUE
  keep[grepl("^eta_(q|mu_[FMNR]|sd_catch|sd_index)_(increments|smooth)$", names(keep))] <- FALSE
  keep[startsWith(names(keep), "rec_")] <- FALSE
  keep[names(keep) %in% c("initial_log_N", "log_n_projection")] <- FALSE
  keep[names(keep) %in% c("covariate_state", "covariate_innovation")] <- FALSE
  keep[names(keep) %in% c("log_q_base", "q_power", "gengamma_Q_report",
    "observation_Q", "log_obs_positive_mean", "tweedie_power")] <- FALSE
  rep_items <- rep[keep]

  trends <- lapply(rep_items, function(x) {
    if (length(dim(x)) >= 2L) {
      d <- tidy_array(x, value_name = "est")
      d$is_proj <- d$year %in% dat$years[dat$is_proj]
      return(d)
    }

    i <- seq_along(x)
    data.frame(
      year = dat$years[i],
      est = unname(x),
      is_proj = dat$is_proj[i],
      stringsAsFactors = FALSE
    )
  })

  for (nm in names(trends)) trends[[nm]]$unit <- .population_unit(dat, nm)
  trends
}


#' Transform and rescale estimate columns
#'
#' @description
#' Apply a transformation (e.g., `exp`) and optional rescaling to the columns
#' `est`, `lwr`, and `upr` of a data frame.
#' SE columns and their scale labels are left unchanged; this helper does not
#' calculate transformed standard errors.
#'
#' @param data A data frame containing columns `est`, `lwr`, and `upr`.
#' @param transform A function applied to `est`, `lwr`, and `upr`
#'   (set to `NULL` to skip). Default `exp`.
#' @param scale Numeric scale factor by which transformed columns are divided.
#'   Default `1`.
#'
#' @return
#' The input data frame with `est`, `lwr`, and `upr` transformed and rescaled.
#'
#' @examples
#' d <- data.frame(est = log(100), lwr = log(80), upr = log(120))
#' trans_est(d) # exp + no rescale
#' trans_est(d, transform = NULL, scale = 1000) # no transform, rescale
#'
#' @keywords internal
#' @export
trans_est <- function(data, transform = exp, scale = 1) {
  if (!is.null(transform)) {
    data[, c("est", "lwr", "upr")] <- apply(data[, c("est", "lwr", "upr")], 2, transform)
  }
  data[, c("est", "lwr", "upr")] <- data[, c("est", "lwr", "upr")] / scale
  data
}


#' Population time series with confidence intervals
#'
#' @description
#' Collect population estimates with confidence limits and labelled
#' standard-error (SE) scales. These include annual recruitment, abundance,
#' biomass, spawning biomass, average F and M, and reported age-specific arrays.
#' Estimates and limits are reported in the units of each population quantity.
#'
#' @details
#' Annual surplus production (`production`) and its rate (`production_rate`)
#' can be negative. Estimates, SEs and limits stay on the reported scale
#' (`se_scale = "reported"`). Each row uses the starting year of a pair of
#' consecutive biomass estimates. See [tinyAM-model].
#'
#' Other annual series have one entry per modeled year. Arrays also retain
#' age or fleet indices. For quantities reported on the log scale, a leading
#' `"log_"` is removed from table names.
#' Construct the interval on the log scale as `est ± z * se` with
#' `z = qnorm(1 - (1 - interval) / 2)`.
#' Estimates and confidence limits are then exponentiated. The `se` column is
#' the standard error on the log scale, labelled by `se_scale = "log"`.
#' A small log-scale SE approximates the coefficient of variation (CV):
#' for example, `0.10` is approximately 10% relative uncertainty. This
#' approximation becomes less accurate for large SEs; use the confidence limits
#' to describe uncertainty on the reported scale.
#' Without an uncertainty calculation, return available annual point estimates
#' with missing SEs and confidence limits. Structurally zero F has zero limits
#' and a reported-scale SE.
#'
#' @param fit A fitted `tam_fit` object returned by [fit_tam()].
#' @param interval Confidence level in `(0, 1)`; default `0.95`.
#'
#' @return
#' A named list of data frames, one per reported quantity, with columns:
#'
#' - `year`, `est`, `lwr`, `upr`, `se`, `se_scale`, `is_proj`.
#' - `age`, `age_block` or `fleet` for arrays, and `unit` where available.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' trends <- tidy_sdrep(fit, interval = 0.9)
#' names(trends)
#' head(trends$S_total)
#'
#' @seealso [trans_est()], [tidy_rep()], [tidy_pop()]
#' @export
tidy_sdrep <- function(fit, interval = 0.95) {
  fit <- .require_tam_fit(fit, arg = "fit")

  if (is.null(fit[["sdrep"]])) {
    series <- intersect(names(.annual_reports), names(fit$rep))
    return(stats::setNames(lapply(series, function(nm) {
      i <- seq_along(fit$rep[[nm]])
      data.frame(
        year = fit$dat$years[i], est = unname(fit$rep[[nm]]),
        lwr = NA_real_, upr = NA_real_, se = NA_real_,
        se_scale = if (nm %in% .production_reports) "reported" else "log",
        is_proj = fit$dat$is_proj[i], unit = .population_unit(fit$dat, nm)
      )
    }), series))
  }

  vals <- as.list(fit[["sdrep"]], "Estimate", report = TRUE)
  ses <- as.list(fit[["sdrep"]], "Std. Error", report = TRUE)
  vals <- vals[!grepl("^(q_link_prediction|log_q_base|eta_(q|mu_[FMNR]|sd_catch|sd_index)_(increments|smooth))$", names(vals))]
  vals <- vals[!startsWith(names(vals), "rec_")]
  vals$initial_log_N <- NULL
  vals$log_n_projection <- NULL
  vals$covariate_state <- NULL
  vals$gengamma_Q_report <- NULL
  vals$tweedie_power_report <- NULL
  ses <- ses[names(vals)]
  # A constant NA on the tape has a zero derivative, not an estimated SE.
  if (!is.null(vals$production_rate)) ses$production_rate[is.na(vals$production_rate)] <- NA_real_
  z <- qnorm(1 - (1 - interval) / 2)
  df <- lapply(seq_along(vals), function(i) {
    if (length(dim(vals[[i]])) >= 2L) {
      dimnames(vals[[i]]) <- dimnames(fit$rep[[sub("^log_", "", names(vals)[i])]])
      d <- tidy_array(vals[[i]], value_name = "est")
      d$se <- as.vector(ses[[i]])
      d$lwr <- d$est - z * d$se
      d$upr <- d$est + z * d$se
      d$se_scale <- "log"
      d$is_proj <- d$year %in% fit$dat$years[fit$dat$is_proj]
      return(trans_est(d, transform = exp))
    }
    years <- seq_along(vals[[i]])
    signed <- names(vals)[i] %in% .production_reports
    d <- data.frame(
      year = fit$dat$years[years],
      est = vals[[i]],
      lwr = vals[[i]] - z * ses[[i]],
      upr = vals[[i]] + z * ses[[i]],
      se = ses[[i]],
      se_scale = if (signed) "reported" else "log",
      is_proj = fit$dat$is_proj[years]
    )
    if (signed) d else trans_est(d)
  })
  names(df) <- gsub("log_", "", names(vals))
  for (nm in names(df)) df[[nm]]$unit <- .population_unit(fit$dat, nm)
  for (nm in intersect(c("F", "F_fleet", "F_full", "F_full_fleet", "mu_F", "mu_F_fleet", "sd_F", "F_bar"), names(df))) {
    source <- fit$rep[[nm]]
    if (is.null(source)) next
    # A structurally zero F uses a finite log-report placeholder of zero.
    # A very small positive F may underflow on the natural scale; retain its
    # log-scale uncertainty rather than treating it as a structural constraint.
    log_value <- vals[[paste0("log_", nm)]]
    zero <- as.vector(source) == 0 & if (is.null(log_value)) TRUE else as.vector(log_value) == 0
    if (length(zero) == nrow(df[[nm]]) && any(zero)) {
      df[[nm]][zero, c("est", "lwr", "upr", "se")] <- 0
      df[[nm]]$se_scale[zero] <- "reported"
    }
  }
  df
}


#' Collect population trends and age-specific estimates
#'
#' @description
#' Combine population time series with uncertainty from [tidy_sdrep()] and
#' age-specific estimates and other reported quantities from [tidy_rep()]
#' into one named list for plotting and summaries.
#' SSB includes a timing label and the common spawning fraction for each year.
#' Its fraction is `NA` when ages have different spawning times; the full
#' age-specific timing remains in the fitted data.
#'
#' @param fit A fitted `tam_fit` object returned by [fit_tam()].
#' @param interval Confidence level for intervals passed to [tidy_sdrep()]; default `0.95`.
#'
#' @return
#' A named list containing the elements returned by [tidy_sdrep()] and
#' [tidy_rep()]. Annual `N_total`, `B_total`, `S_total`, and `R` are
#' available as `abundance`, `biomass`, `ssb`, and `recruitment`.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' pop <- tidy_pop(fit)
#' names(pop)
#'
#' @seealso [tidy_sdrep()], [tidy_rep()], [tidy_obs_pred()]
#' @export
tidy_pop <- function(fit, interval = 0.95) {
  fit <- .require_tam_fit(fit, arg = "fit")

  sdrep_trends <- tidy_sdrep(fit, interval = interval)
  rep_trends <- tidy_rep(fit)
  not_in_sdrep <- setdiff(names(rep_trends), names(sdrep_trends))
  out <- c(sdrep_trends, rep_trends[not_in_sdrep])
  annual <- intersect(names(out), names(.population_summary_names))
  names(out)[match(annual, names(out))] <- unname(.population_summary_names[annual])
  if (!is.null(out$ssb)) {
    timing <- .ssb_timing_table(fit$dat)
    times <- vapply(split(timing$spawn_time, timing$year), function(x) {
      if (length(unique(x)) == 1L) x[1L] else NA_real_
    }, numeric(1))
    out$ssb$spawn_time <- times[as.character(out$ssb$year)]
    out$ssb$timing <- .ssb_timing_label(fit$dat)
  }
  attr(out, "interval") <- interval
  out
}


#' Tidy fixed and random parameter estimates with confidence intervals
#'
#' @description
#' Collect fitted parameters with estimates, confidence limits, and clearly
#' labelled SE scales. Use this to inspect process variability, catchability
#' effects, and latent population states. Actual catchability for each survey
#' observation is available from [tidy_obs_pred()].
#'
#' @details
#' Combine estimates (`Estimate`) and standard errors (`Std. Error`) from
#' `fit$sdrep`. Without this uncertainty calculation, retain parameter estimates
#' with missing SEs and limits. Parameter names identify their transformations:
#'
#' - `log_`  → `exp()` (and the `log_` prefix is dropped, e.g. `log_sd_r` → `sd_r`)
#' - `logit_` → `plogis()` (and the `logit_` prefix is dropped, e.g. `logit_phi_f` → `phi_f`)
#' - `atanh_` → `tanh()` for signed correlations (and the prefix is dropped).
#'
#' For N, F and M, `phi_*` measures persistence between years and `rho_*`
#' measures the correlation of annual innovations in adjacent age states.
#' A component reports only the correlations it uses. Process SDs such as
#' `sd_f` refer to the annual innovation at one age.
#'
#' An exception is `logit_q`: formula coefficients, confidence limits and SEs
#' remain on the fitted logit scale (`se_scale = "logit"`). A slope or contrast
#' is not an absolute q and must not be inverse-logit transformed on its own.
#' Actual observation-specific q is reported by [tidy_obs_pred()].
#'
#' Estimates and confidence limits are shown on the reported scale. SEs remain
#' on the fitted scale, identified by `se_scale`: `"log"`, `"logit"`, `"atanh"`,
#' `"log SD coefficient"`, or `"reported"` (the displayed estimate's scale).
#' A small log-scale
#' SE approximates a CV: `0.10` is approximately 10% relative uncertainty.
#' This interpretation does not apply to logit or reported-scale SEs, and is
#' unreliable for large log-scale SEs. Confidence limits are the preferred
#' summary of uncertainty on the reported scale.
#'
#' - For [mono()] catchability terms, `dq` is a non-negative step on the
#'   selected q-link scale (log-q or logit-q). Estimates and SEs are reported
#'   directly on this same scale,
#'   with untransformed Wald intervals (which may cross zero at a boundary).
#'   These local curvature SEs are not boundary-adjusted inference.
#'   F mean-curve increments `dmu_f` likewise remain on their fitted log-F
#'   increment scale. F logistic midpoints are on the age/covariate scale;
#'   slopes are reported positive, with SEs on their fitted log scale.
#'   Normal and double-logistic widths are positive with log-scale SEs.
#'   Coefficient names identify
#'   transitions and groups. Actual observation-specific q is in [tidy_obs_pred()].
#' - Smooth null-space coefficients and penalized basis coefficients are signed
#'   effects on their fitted link scale. Smoothing SDs are positive
#'   with log-scale SEs. Complete functions, including null-space contributions,
#'   are in [tidy_tam()]'s `formula_effects$smooths`, with joint uncertainty.
#'
#' Ordinary formula coefficients named `log_mu_f`, `log_sd_*`, or `log_q` are
#' exponentiated in summaries. An exponentiated slope is a multiplicative
#' change per unit covariate, not the fitted F, SD, or q surface itself.
#' An exception is the mean-\eqn{M} formula
#' coefficients (`mu_m`), which operate on the log scale but are named without a
#' `log_` prefix to reflect that their values may be positive or negative; they
#' therefore print on the fitted log scale.
#'
#' Fixed-effect parameters are returned in a single data frame (`$fixed`);
#' random-effect parameters are returned as a named list of data frames
#' (`$random`), one per random block (e.g. `log_f`, `log_r`, …).
#'
#' Labels are added where applicable:
#' - For parameters specified using a formula in [prepare_tam()] (e.g., `log_q`, `logit_q`,
#'   `log_sd_catch`, `log_sd_index`), a `coef` column is added.
#' - For generalized gamma, `gengamma_Q` shows the signed shape by fleet or
#'   survey. Estimated shapes use standard errors on the reported scale.
#' - For delta families, `y50_catch` and `y50_index` show the soft detection
#'   scales and identify the delta type. For Tweedie, `tweedie_power_catch` and
#'   `tweedie_power_index` show the variance power by fleet or survey. Estimated
#'   powers use standard errors on `logit(power - 1)`.
#' - For `log_r`, `year` contains eligible recruitment process years (by default
#'   years 2:Y). Fixed early `log_r_init` states also carry year labels.
#'   Full recruitment is in [tidy_pop()]; parent pairs and process diagnostics
#'   are in [tidy_recruitment()].
#' - For `log_n0`, an `age` column identifies the initial older-age state.
#'   `log_r0` and `log_n0` are exponentiated to abundance levels. `d_n0`
#'   remains a log-decrement with an SE on that same scale. For constrained
#'   initialization, derived `n0` estimates use joint RTMB uncertainty.
#' - For matrices (e.g., `log_f`, `log_n`), `year` and/or `age` columns are added
#'   from their dimensions; shared F/M states use `age_block` rather than
#'   duplicating the parameter at each biological age. See [tidy_array()].
#'   The `log_n` table includes projected abundance at older ages, with its
#'   standard error on the log scale.
#'
#' @param fit A fitted model from [fit_tam()], with optional uncertainty from
#'   [RTMB::sdreport()].
#' @param interval Confidence level for Wald intervals; default `0.95`.
#'
#' @return
#' A list with two elements:
#' - `fixed`: a data frame stacking all fixed-effect parameters with columns
#'   parameter/index columns (`par`, `coef`, `year`, `age`, as applicable), then
#'   `est`, `lwr`, `upr`, `se`, `se_scale`, and `is_proj` when applicable.
#' - `random`: a named list of data frames (one per random block) with the same
#'   columns as `fixed` (indices appropriate to each random effect).
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' par_tab <- tidy_par(fit)
#' names(par_tab)
#' par_tab$fixed
#' names(par_tab$random)        # e.g., "log_f", "log_r", ...
#' head(par_tab$random$log_f)
#'
#' @seealso [tidy_array()], [fit_tam()]
#' @export
tidy_par <- function(fit, interval = 0.95) {
  fit <- .require_tam_fit(fit, arg = "fit")

  est <- .tam_parameter_summary(fit, "Estimate")
  se <- .tam_parameter_summary(fit, "Std. Error")
  projected_n <- fit$rep$log_n_projection
  if (!is.null(projected_n)) {
    projected_se <- projected_n
    projected_se[] <- NA_real_
    if (!is.null(fit$sdrep)) {
      report_se <- as.list(fit$sdrep, "Std. Error", report = TRUE)$log_n_projection
      if (!is.null(report_se)) projected_se[] <- report_se
    }
    years <- c(rownames(est$log_n), rownames(projected_n))
    ages <- colnames(est$log_n)
    est$log_n <- rbind(est$log_n, projected_n)
    dimnames(est$log_n) <- list(year = years, age = ages)
    se$log_n <- rbind(se$log_n, projected_se)
  }
  nms <- setdiff(intersect(names(est), names(se)), "eta_n_proj")
  nms <- nms[lengths(est[nms]) > 0L]

  ran_nms <- intersect(fit$obj$env$.random, nms)
  fix_nms <- setdiff(nms, c(ran_nms, "log_y50_index", "log_y50_catch",
    "eta_gengamma_Q_catch", "eta_gengamma_Q_index",
    "logit_tweedie_power_catch", "logit_tweedie_power_index"))
  z <- stats::qnorm(0.5 + interval / 2)
  smooth_columns <- unique(unlist(lapply(.formula_terms(fit$dat),function(term)
    if (term$type == "smooth") colnames(term$smooth_fixed) else character()),use.names=FALSE))

  .par2df <- function(nm) {
    e <- est[[nm]]
    s <- se[[nm]]
    if (nm == "log_r0") {
      df <- data.frame(coef = NA_character_, year = fit$dat$years[1L],
        age = fit$dat$ages[1L], est = e, se = s, is_proj = FALSE)
    } else if (is.matrix(e)) {
      df <- tidy_array(e, value_name = "est")
      if (nm == "log_f" && fit$dat$has_fleet) {
        i <- match(df$age_block, fit$dat$F_states$key)
        df$fleet <- fit$dat$F_states$fleet[i]
        df$age_block <- fit$dat$F_states$block[i]
      }
      df$is_proj <- df$year %in% fit$dat$years[fit$dat$is_proj]
      df$se <- as.vector(s)
    } else {
      if (is.null(names(e))) {
        df <- data.frame(coef = NA, est = e, se = s)
      } else {
        if (nm %in% c("log_r", "log_r_init")) {
          yr <- as.integer(names(e))
          df <- data.frame(year = yr, est = e, se = s, is_proj = yr %in% fit$dat$years[fit$dat$is_proj])
          if (nm == "log_r_init") df$coef <- as.character(yr)
        } else if (nm %in% c("log_n0", "d_n0")) {
          df <- data.frame(coef = names(e), age = as.integer(names(e)), est = e, se = s)
        } else {
          df <- data.frame(coef = names(e), est = e, se = s)
        }
      }
    }
    df <- cbind(data.frame(par = nm), df)
    df$lwr <- df$est - z * df$se
    df$upr <- df$est + z * df$se

    df$se_scale <- if (startsWith(nm, "sd_beta_")) {
      "log SD coefficient"
    } else if (startsWith(nm, "atanh_")) {
      "atanh"
    } else if (startsWith(nm, "logit_")) {
      "logit"
    } else if (startsWith(nm, "log_")) {
      "log"
    } else {
      "reported"
    }
    smooth_fixed <- nm %in% c("log_mu_f", "mu_n", "mu_m", "rec_beta",
      "log_q", "logit_q", "log_sd_catch", "log_sd_index") & df$coef %in% smooth_columns
    original_smooth <- df[smooth_fixed,c("est","lwr","upr","se"),drop=FALSE]

    if (startsWith(nm, "atanh_")) {
      df <- trans_est(df, transform = tanh, scale = 1)
      df$par <- sub("^atanh_", "", df$par)
    } else if (nm == "logit_q") {
      df <- trans_est(df, transform = NULL, scale = 1)
    } else if (startsWith(nm, "logit_")) {
      df <- trans_est(df, transform = plogis, scale = 1)
      df$par <- sub("^logit_", "", df$par)
    } else if (startsWith(nm, "log_")) {
      df <- trans_est(df, transform = exp, scale = 1)
      df$par <- sub("^log_", "", df$par)
    } else {
      df <- trans_est(df, transform = NULL, scale = 1)
    }
    if (any(smooth_fixed)) {
      df[smooth_fixed,c("est","lwr","upr","se")] <- original_smooth
      df$se_scale[smooth_fixed] <- "reported"
      df$par[smooth_fixed] <- switch(nm,
        log_mu_f = "mu_F_smooth",
        mu_n = "mu_N_smooth",
        mu_m = "mu_M_smooth",
        rec_beta = "mu_R_smooth",
        log_sd_catch = "sd_catch_smooth_fixed",
        log_sd_index = "sd_index_smooth_fixed",
        "q_smooth_fixed"
      )
    }
    df$unit <- if (nm %in% c("log_r0", "log_r_init", "log_r", "log_n0", "log_n")) {
      .population_unit(fit$dat, "N")
    } else if (nm == "d_n0") "log abundance difference" else
      if (nm %in% c("log_q_power", "log_sr_shape", "sr_effect")) "unitless" else NA_character_
    if (nm %in% c("log_sr_x50", "log_sr_beta", "log_sr_alpha")) {
      mass <- .population_unit(fit$dat, "S_total")
      numbers <- .population_unit(fit$dat, "N")
      if (!is.na(mass)) df$unit <- switch(nm, log_sr_x50 = mass,
        log_sr_beta = paste("1 /", mass),
        log_sr_alpha = if (!is.na(numbers)) paste(numbers, "/", mass) else NA_character_)
    }
    if (nm %in% c("log_M_x50", "beta_cov")) {
      for (term in .mortality_density_terms(fit$dat)) {
        if (!identical(term$response, "saturating")) next
        df$unit[df$coef == term$label] <- if (nm == "beta_cov") "unitless" else
          .density_unit(fit$dat, term)
      }
    }
    if (any(smooth_fixed)) df$unit[smooth_fixed] <- switch(nm,
      log_mu_f = "log F coefficient",
      mu_n = "log apparent survival coefficient",
      mu_m = "log M coefficient",
      rec_beta = "log recruitment coefficient",
      log_q = "log q coefficient",
      logit_q = "logit q coefficient",
      "log SD coefficient"
    )
    values <- c("est", "lwr", "upr", "se", "se_scale")
    df[, c(
      setdiff(names(df), c(values, "is_proj")), values,
      intersect("is_proj", names(df))
    ), drop = FALSE]
  }

  fixed <- if (length(fix_nms)) {
    stack_list(lapply(fix_nms, .par2df), label = NULL)
  } else {
    data.frame(
      par = character(), est = numeric(), lwr = numeric(), upr = numeric(),
      se = numeric(), se_scale = character(), check.names = FALSE
    )
  }
  if (isTRUE(fit$dat$N_settings$init %in% c("mono", "capped"))) {
    e <- fit$rep$initial_log_N
    s <- if (is.null(fit[["sdrep"]])) rep(NA_real_, length(e)) else
      as.list(fit[["sdrep"]], "Std. Error", report = TRUE)$initial_log_N
    initial <- data.frame(par = "n0", coef = as.character(fit$dat$ages[-1]),
      age = fit$dat$ages[-1], est = exp(e), lwr = exp(e - z * s),
      upr = exp(e + z * s), se = s, se_scale = "log")
    initial$unit <- .population_unit(fit$dat, "N")
    fixed <- stack_list(list(fixed, initial), label = NULL)
  }
  y50 <- .tidy_y50(fit, interval)
  if (is.data.frame(y50) && nrow(y50)) {
    fixed <- stack_list(list(fixed, y50), label = NULL)
  }
  shape <- .tidy_gengamma_Q(fit, z)
  if (!is.null(shape)) fixed <- stack_list(list(fixed, shape), label = NULL)
  power <- .tidy_tweedie_power(fit, interval)
  if (!is.null(power)) fixed <- stack_list(list(fixed, power), label = NULL)
  rownames(fixed) <- NULL
  values <- c("est", "lwr", "upr", "se", "se_scale")
  fixed <- fixed[, c(
    setdiff(names(fixed), c(values, "is_proj")), values,
    intersect("is_proj", names(fixed))
  ), drop = FALSE]

  random <- stats::setNames(lapply(ran_nms, .par2df), ran_nms)

  attr(fixed, "interval") <- interval
  attr(random, "interval") <- interval

  list(fixed = fixed, random = random)
}

.tidy_gengamma_Q <- function(fit, z) {
  series <- fit$dat$gengamma$series
  if (!length(series)) return(NULL)
  name <- vapply(series, `[[`, character(1), "name")
  type <- vapply(series, `[[`, character(1), "type")
  fixed <- vapply(series, `[[`, logical(1), "fixed")
  est <- unname(fit$rep$gengamma_Q_report)
  se <- rep(NA_real_, length(series))
  if (!is.null(fit[["sdrep"]])) {
    report_se <- as.list(fit[["sdrep"]], "Std. Error", report = TRUE)$gengamma_Q_report
    if (!is.null(report_se)) se[!fixed] <- report_se[!fixed]
  }
  data.frame(par = "gengamma_Q", coef = name,
    fleet = ifelse(type == "catch", name, NA_character_),
    survey = ifelse(type == "index", name, NA_character_),
    unit = "unitless", is_fixed = fixed, est = est,
    lwr = est - z * se, upr = est + z * se, se = se, se_scale = "reported")
}

.tam_parameter_summary <- function(fit, what) {
  if (!is.null(fit[["sdrep"]])) {
    return(as.list(fit[["sdrep"]], what))
  }
  estimates <- fit$obj$env$parList(par = fit$parameter_values)
  attr(estimates, "check.passed") <- NULL
  attr(estimates, "what") <- what
  if (what == "Estimate") {
    return(estimates)
  }
  lapply(estimates, function(x) {
    x[] <- NA_real_
    x
  })
}


#' Stack a list of tables with an identifier column
#'
#' @description
#' Convenience wrapper around [base::rbind()] for stacking a (named) list of
#' data frames while recording the source list element in a label column. When
#' the list is named, the names are used as labels; otherwise, integer indices
#' (`"1"`, `"2"`, …) are used. Columns absent in some elements are filled with
#' `NA` so inputs need only share column *names* in common.
#'
#' @param x A list of data frames (or objects coercible to data frames).
#' @param label A character scalar giving the identifier column name to add. Set
#'   to `NULL` to omit the identifier column. Default is `"model"`.
#' @param label_type Desired type for the identifier column: automatic
#'   conversion via [utils::type.convert()] (`"auto"`, the default), or
#'   explicit coercion to `"numeric"`, `"character"`, or `"factor"`.
#'
#' @return A single data frame produced by row-binding the list elements. If
#'   `label` is not `NULL`, the identifier column is the first column in the
#'   output.
#'
#' @examples
#' lst <- list(
#'   retro_1 = data.frame(age = 2:4, rho = runif(3)),
#'   retro_2 = data.frame(age = 2:4, rho = runif(3))
#' )
#' stack_list(lst, label = "retro")
#'
#' @export
stack_list <- function(x, label = "model",
                       label_type = c("auto", "numeric", "character", "factor")) {
  label_type <- match.arg(label_type)

  if (!length(x)) {
    cli::cli_abort("{.arg x} must contain at least one element.")
  }

  ids <- names(x)
  if (is.null(ids)) ids <- as.character(seq_along(x))

  pieces <- lapply(seq_along(x), function(i) {
    df <- x[[i]]
    if (is.null(df)) {
      return(NULL)
    }
    if (!is.data.frame(df)) df <- as.data.frame(df)
    if (!nrow(df)) {
      return(NULL)
    }
    if (!is.null(label)) df[[label]] <- ids[[i]]
    df
  })

  keep <- !vapply(pieces, is.null, logical(1))
  if (!any(keep)) {
    cli::cli_abort("No data frames to stack.")
  }
  pieces <- pieces[keep]
  ids <- ids[keep]

  all_cols <- Reduce(union, lapply(pieces, names))
  pieces <- lapply(pieces, function(df) {
    missing <- setdiff(all_cols, names(df))
    if (length(missing)) {
      for (nm in missing) df[[nm]] <- NA
    }
    df <- df[, all_cols, drop = FALSE]
    df
  })

  out <- do.call(rbind, pieces)
  rownames(out) <- NULL

  if (!is.null(label)) {
    out[[label]] <- switch(label_type,
      auto      = utils::type.convert(out[[label]], as.is = TRUE),
      numeric   = suppressWarnings(as.numeric(out[[label]])),
      character = as.character(out[[label]]),
      factor    = factor(out[[label]], levels = ids)
    )
    ord <- c(label, setdiff(names(out), label))
    out <- out[, ord, drop = FALSE]
  }

  out
}


#' Stack identically named subtables from a nested list
#'
#' @param x A named list of models or simulations. Each element contains a
#'   named list of data frames, such as `list(sim1 = list(ssb = ssb_table))`.
#' @param label Name of the column to add with the outer id. Default "model".
#'   Set to NULL to omit the id column.
#' @param label_type Controls how the label column is coerced. One of:
#'   - `"auto"` (default): numeric when possible, else character.
#'   - `"numeric"`: force numeric conversion (with `NA` for non-numeric).
#'   - `"character"`: keep as character.
#'   - `"factor"`: convert to factor.
#'
#' @return A named list of data.frames. One element per subtable name. Each
#'   data.frame is the row-bound stack across outer ids, with an added column
#'   named by `label` (unless `label = NULL`).
#' @examples
#' res <- list(
#'   sim1 = list(
#'     ssb = data.frame(year = 1:3, est = 1:3),
#'     N = data.frame(year = 1:2, age = 2:3, est = 5:6)
#'   ),
#'   sim2 = list(
#'     ssb = data.frame(year = 1:3, est = 11:13),
#'     N = data.frame(year = 1:2, age = 2:3, est = 15:16)
#'   )
#' )
#' stacked <- stack_nested(res, label = "sim")
#' str(stacked$ssb) # has column 'sim'
#'
#' @importFrom stats setNames
#'
#' @export
stack_nested <- function(x, label = "model",
                         label_type = c("auto", "numeric", "character", "factor")) {
  label_type <- match.arg(label_type)

  outer_ids <- names(x)
  if (is.null(outer_ids)) outer_ids <- as.character(seq_along(x))
  sub_names <- Reduce(union, lapply(x, names))

  out <- stats::setNames(vector("list", length(sub_names)), sub_names)

  for (nm in sub_names) {
    pieces <- lapply(seq_along(x), function(i) {
      if (!is.null(x[[i]][[nm]])) x[[i]][[nm]] else NULL
    })
    names(pieces) <- outer_ids
    pieces <- pieces[!vapply(pieces, is.null, logical(1))]
    if (!length(pieces)) {
      out[[nm]] <- NULL
      next
    }
    nonempty <- vapply(pieces, function(piece) is.data.frame(piece) && nrow(piece) > 0L, logical(1))
    if (!any(nonempty) && all(vapply(pieces, is.data.frame, logical(1)))) {
      columns <- Reduce(union, lapply(pieces, names))
      empty <- pieces[[1L]][0, , drop = FALSE]
      for (column in setdiff(columns, names(empty))) {
        template <- pieces[[which(vapply(pieces, function(piece) column %in% names(piece), logical(1)))[1L]]][[column]]
        empty[[column]] <- template[0]
      }
      empty <- empty[, columns, drop = FALSE]
      if (!is.null(label)) {
        empty[[label]] <- switch(label_type,
          auto = utils::type.convert(names(pieces), as.is = TRUE)[0],
          numeric = numeric(), character = character(),
          factor = factor(character(), levels = names(pieces)))
        empty <- empty[, c(label, setdiff(names(empty), label)), drop = FALSE]
      }
      out[[nm]] <- empty
      next
    }
    out[[nm]] <- stack_list(pieces, label = label, label_type = label_type)
  }
  out
}


# Use the chronological population constructor rather than duplicating survival
# equations. No fitted objective or parameter mode is changed.
.tidy_process_deviations <- function(fit) {
  if (is.null(fit$rep$Z) || (is.null(fit$parameter_values) && is.null(fit$sdrep))) return(list())
  dat <- fit$dat
  par <- .tam_parameter_summary(fit, "Estimate")
  out <- list()
  table <- function(x, process, block = FALSE) {
    x <- x[rownames(x) %in% dat$years[!dat$is_proj], , drop = FALSE]
    walk <- .process_type(process) == "rw"
    if (walk) {
      if (nrow(x) < 2L) return(NULL)
      x <- x[-1L, , drop = FALSE] - x[-nrow(x), , drop = FALSE]
    }
    names(dimnames(x)) <- c("year", if (block) "age_block" else "age")
    d <- tidy_array(x, value_name = "est")
    if (block) d$age_block <- as.character(d$age_block)
    d$is_proj <- FALSE
    d$kind <- if (walk) "Annual log increment" else "Log deviation from mean"
    d
  }
  if (!is.null(par[["log_f"]])) {
    historical <- !dat$is_proj
    mean <- if (dat$has_fleet) .F_matrix(fit$rep$mu_F_fleet, dat) else fit$rep$mu_F
    out$F <- table(par$log_f - log(.f_state_mean(mean[historical, , drop = FALSE], dat)),
      dat$F_settings$process, .f_blocked(dat))
    if (dat$has_fleet && !is.null(out$F)) {
      i <- match(out$F$age_block, dat$F_states$key)
      out$F$fleet <- dat$F_states$fleet[i]; out$F$age_block <- dat$F_states$block[i]
    }
  }
  if (!is.null(par[["log_m"]])) {
    out$M <- table(par[["log_m"]] - log(fit$rep$mu_M[rownames(par[["log_m"]]),
                                                     dat$M_settings$age_block_start, drop = FALSE]), dat$M_settings$process, TRUE)
  }
  if (!is.null(par[["log_n"]])) {
    population <- .population_states(par, dat, fit$rep$Z, F = fit$rep$F, M = fit$rep$M,
                                     covariate_state = fit$rep$covariate_state,
                                     mortality_final = TRUE)
    out$N <- table(log(fit$rep$N[-1L, -1L, drop = FALSE]) -
                     population$pred_log_N[-1L, -1L, drop = FALSE], dat$N_settings$process)
    if (!is.null(out$N) && .process_type(dat$N_settings$process) != "rw") out$N$kind <- "Log deviation from cohort prediction"
  }
  Filter(function(x) is.data.frame(x) && nrow(x), out)
}


#' Stack model outputs across models and retrospective folds
#'
#' @description
#' Collect and stack tables from one or more fitted models. For each model,
#' collect:
#'
#' - observation diagnostics from `$obs_pred`, or [tidy_obs_pred()] when absent;
#' - annual measurements and latent trajectories from [tidy_covariates()];
#' - population summaries from `$pop`, or [tidy_pop()] when absent;
#' - parameter summaries from `$fixed_par`/`$random_par`, or [tidy_par()] when absent.
#'
#' Stack matching components across models: catch tables together, abundance
#' tables together, fixed parameters together, and each random-effect block together.
#'
#' @details
#' **Inputs:** Pass models through `...` or via `model_list =`.
#' Assessment references of class `tam_ref` are also accepted. Retain their
#' existing tables and uncertainty without fitting a model.
#' A `tam_ref` may contain a named `comparison_scales` vector;
#' those factors are applied to the matching tinyAM population estimates and
#' uncertainty so the combined tables use the reference's units.
#'
#' - If `...` supplies **one** model, **no label** column is added.
#' - If `...` supplies **>1** model, a label column is added using the object/expression names from `...`.
#' - If `model_list` is used, it **must be a named list**; its names are always used as labels (even when length 1).
#'
#' Names (from `...` or `model_list`) are passed through [utils::type.convert()] with `as.is = TRUE`,
#' so numeric-like labels (e.g. `"2010"`, `"2011"`) become numeric.
#'
#' Stack components present in any model. Fill absent columns with `NA`, so
#' retained diagnostics such as OSA residuals are preserved. Keep fixed parameters
#' in one data frame and random parameters in one table per block (e.g., `"log_f"`
#' or `"log_r"`).
#'
#' @param ... Fitted models from [fit_tam()], reporting references or
#'   conditional samples from [sample_tam()]. Supply these or `model_list`.
#' @param model_list A named list of the same inputs. The names label each series.
#' @param interval Level for confidence and central credible intervals. Default `0.95`.
#' @param label Character scalar giving the label column name to add when stacking across multiple/named models. Default `"model"`.
#' @param process_residuals Calculate joint-sample process diagnostics? Use
#'   `FALSE` when only the existing fitted summaries are needed.
#' @param residual_seed Optional seed for quantile residuals, as
#'   in [tidy_obs_pred()]. With `NULL`, retain the seed of each fitted model.
#' @param quantile_method Method passed to [tidy_obs_pred()]. With `NULL`, retain
#'   any explicitly stored quantile calculation and otherwise choose by model.
#' @param process_seed Non-negative integer seed for a reproducible local
#'   Gaussian joint sample. Default `123456L`; preserve the caller's random-number state.
#' @inheritParams stack_nested
#'
#' @return
#' The named list includes the following components.
#'
#' - **obs_pred** — stacked `catch` and `index` tables from [tidy_obs_pred()].
#'   Fitted models include both standardized and quantile observation
#'   residuals. Use [residuals.tam_fit()] to extract quantile residuals directly.
#'   For conditional samples, `pred` is the median of the observation
#'   predictions across draws. The central interval (`lwr`, `upr`) describes
#'   uncertainty in these predictions with fixed parameters held constant.
#'   When the original fit accompanies the samples, one retained state supplies
#'   the quantile residuals for all series. `quantile_pred` and `quantile_sd`
#'   identify the prediction and dispersion for that draw. Use `residual_seed`
#'   to reproduce its selection and any randomization of sampled zeros.
#'   When any fit uses a non-lognormal family, all-lognormal fits also get
#'   `family` and `pred_scale` labels. Their other family-specific columns
#'   remain missing.
#' - **residual_summary** — optional statistics across retained states from
#'   [add_residual_summary()]. Each series retains its chosen interval.
#' - **osa** — one-step-ahead residual metadata by model. This list is empty
#'   if no model has these metadata.
#' - **pop** — a named list of stacked data frames (e.g., `ssb`, `N`, `M`, `mu_M`, `F`, `mu_F`, `Z`, …).
#'   Conditional samples contribute annual abundance, biomass, SSB,
#'   recruitment, average F and M, surplus production and its rate, plus
#'   predicted yield and summed survey indices. Totals are calculated within
#'   draws. For these draws, `est` is the
#'   posterior median, `se` is the sample standard deviation and `lwr` and
#'   `upr` are central quantiles. The credible intervals hold fixed parameters
#'   at their fitted values. When samples are included, `interval_type` identifies
#'   the interval for each annual series. Samples alone return `pop` and `obs_pred`.
#' - **deviations** — signed N/F/M process tables, using annual increments for
#'   RW processes and mean deviations for IID/AR1. M rows represent unique state
#'   blocks. These point estimates exclude unpenalized RW boundary rows.
#' - **process_residuals** — standardized joint-sample `recruitment`, `N`, `F`
#'   and `M` tables when available. `est` contains the diagnostic draw and
#'   `fitted` the standardized innovation at the fitted mode. A `status` table
#'   records each model's calculation status, explanation, seed and method.
#'   Disabled processes, projections and unpenalized boundaries have no rows.
#'   M coordinates represent unique state blocks, with `state_block` giving
#'   their order. Missing or invalid joint precision produces a warning and
#'   an unavailable status, retaining fitted deviations. Use [process_residuals()]
#'   to extract these diagnostic tables directly.
#' - **patterns** — population and mortality age-year tables for [plot_matrix()].
#'   Compatible units follow the first fitted model's displayed metric units,
#'   including explicit reference conversions. Unspecified fitted units remain unspecified;
#'   reference tables with unknown units remain missing;
#' - **recruitment** — predictions, residuals and optional stock-recruit curves;
#'   see [tidy_recruitment()];
#' - **mortality_density** and **mortality_response** for saturating M terms
#'   (experimental). The first gives each January input, its log-mean M
#'   contribution and multiplier from year two onward. The second gives the
#'   multiplier at fixed inputs with pointwise delta-method intervals. These
#'   exclude uncertainty in population states and new process variation.
#'   `extrapolated` flags inputs outside the fitted historical range;
#' - **fixed_par** — a single stacked data frame of fixed-effect parameters with columns like `par`, `est`, `se`, `lwr`, `upr`, plus indices (e.g., `coef`, `year`, `age`) and the label column when applicable;
#' - **random_par** — a named list of stacked data frames, one per random-effect block, each with the same schema as `fixed_par` plus block-appropriate indices.
#' - **covariates** — stacked estimates from [tidy_covariates()] when available.
#' - **formula_effects** — when present, signed Gaussian q and F/M mean effects,
#'   log observation-dispersion effects, RW increments and numeric-by contributions, grouped by
#'   term. Intervals use their joint fitted
#'   uncertainty; the zero RW anchor is explicitly marked as fixed.
#'   `smooths` contains complete centered smooth functions, including their
#'   unpenalized directions, with joint uncertainty on the fitted predictor scale.
#'   Log-q and logit-q functions are kept in separate entries. Basis coefficient
#'   tables identify basis indices, which are not biological ages or years.
#'
#' @example inst/examples/example_fit_default.R
#' @examples
#' # Single model: no label column added
#' fit1 <- fit
#' tabs1 <- tidy_tam(fit1)
#' names(tabs1)
#' head(tabs1$fixed_par)
#'
#' # Two models via ...: label uses object names
#' fit2 <- update(fit1, years = 2005:2023)
#' tabs2 <- tidy_tam(fit1, fit2)
#' head(tabs2$obs_pred$catch)      # contains column "model"
#' head(tabs2$fixed_par)           # fixed effects stacked with "model"
#' names(tabs2$random_par)         # e.g. "log_f", "log_r", ...
#' head(tabs2$random_par$log_f)    # random block stacked with "model"
#'
#' # Named list: must be named; names used as labels (even length 1)
#' fits <- list(`2023` = fit2, `2024` = fit1)
#' tabs3 <- tidy_tam(model_list = fits, label = "retro_year")
#' head(tabs3$pop$N) # column "retro_year" has 2023/2024
#'
#' @importFrom utils type.convert
#' @seealso [tidy_obs_pred()], [tidy_pop()], [tidy_par()], [fit_tam()], [fit_retro()]
#' @section Process diagnostics:
#' See [process_residuals()] for the calculation and interpretation of
#' joint-sample process residuals. [plot_process_deviations()] and
#' [plot_process_residuals()] plot the fitted and sampled process tables.
#' @export
tidy_tam <- function(..., model_list = NULL, interval = 0.95, label = "model", label_type = "auto",
                     process_residuals = TRUE, process_seed = 123456L,
                     residual_seed = NULL, quantile_method = NULL) {
  .validate_interval(interval)
  process_seed <- .validate_process_seed(process_seed)
  if (!is.null(residual_seed)) residual_seed <- .observation_residual_seed(residual_seed)
  if (!is.null(quantile_method)) quantile_method <- .quantile_method(quantile_method)
  if (!is.logical(process_residuals) || length(process_residuals) != 1L || is.na(process_residuals)) {
    cli::cli_abort("{.arg process_residuals} must be TRUE or FALSE.")
  }
  dots <- list(...)
  dot_expr <- as.list(substitute(list(...)))[-1]
  fits_info <- .dots_or_list(dots, dot_expr, model_list, allow_samples = TRUE)
  model_list <- Filter(.is_reporting_fit, fits_info$fits)
  samples <- Filter(function(x) inherits(x, "tam_samples") && length(x$predictions), fits_info$fits)
  using_dots <- fits_info$using_dots

  # add label if: multiple via ... OR any named model_list usage
  add_label <- !using_dots || length(fits_info$fits) > 1L
  id_col <- if (add_label) label else NULL

  pop_list <- .population_tables(fits_info$fits, interval)
  pop <- stack_nested(pop_list, label = id_col, label_type = label_type)
  sampled_obs <- lapply(samples, .sample_observations, interval = interval,
    fits = model_list, seed = residual_seed)
  summaries <- Filter(Negate(is.null), lapply(samples, `[[`, "residual_summary"))
  if (length(summaries)) summaries <- stack_list(summaries, label = id_col, label_type = label_type)
  if (!length(model_list)) {
    out <- list(pop = pop)
    if (length(summaries)) out$residual_summary <- summaries
    if (length(sampled_obs)) {
      out$obs_pred <- stack_nested(sampled_obs, label = id_col, label_type = label_type)
    }
    return(structure(out, interval = interval, label = id_col, label_type = label_type))
  }
  pop_list <- pop_list[names(model_list)]

  cached_interval_values <- unlist(lapply(model_list, function(fit) {
    intervals <- list(
      attr(fit$pop, "interval", exact = TRUE),
      attr(fit$fixed_par, "interval", exact = TRUE),
      attr(fit$random_par, "interval", exact = TRUE)
    )
    intervals <- Filter(Negate(is.null), intervals)
    unlist(intervals, use.names = FALSE)
  }), use.names = FALSE)
  cached_interval_values <- as.numeric(cached_interval_values)
  cached_interval_values <- cached_interval_values[!is.na(cached_interval_values)]
  cached_intervals <- unique(cached_interval_values)

  if (length(model_list) > 1L && length(cached_intervals) > 1L) {
    sorted <- sort(cached_intervals)
    interval_msg <- cli::format_inline("{.val {sorted}}")
    cli::cli_inform(c(
      "i" = "tidy_tam detected cached summaries built with different intervals ({interval_msg}).",
      " " = "Recomputing summaries at interval {.val {interval}} to align across models."
    ))
  }

  interval_matches <- function(x) {
    stored <- attr(x, "interval", exact = TRUE)
    !is.null(stored) && isTRUE(all.equal(stored, interval))
  }
  mixed_families <- any(vapply(model_list, function(fit) {
    inherits(fit, "tam_fit") && .obs_has_non_lognormal(fit$dat)
  }, logical(1)))
  obs_list <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_ref")) {
      return(fit$obs_pred)
    }
    tables <- fit$obs_pred
    if (is.null(tables) || !interval_matches(tables)) {
      tables <- tidy_obs_pred(fit, interval = interval, residual_seed = residual_seed,
        quantile_method = quantile_method)
      metadata <- attr(fit$obs_pred, "osa", exact = TRUE)
      if (is.null(metadata)) metadata <- fit$osa
      tables <- .preserve_observation_extras(tables, fit$obs_pred, metadata)
    } else if (!is.null(quantile_method) || !is.null(residual_seed) ||
               is.null(attr(tables, "quantile", exact = TRUE))) {
      tables <- .observation_quantiles(fit, tables, quantile_method, residual_seed)
    }
    if (mixed_families && !.obs_has_non_lognormal(fit$dat)) {
      for (name in names(tables)) {
        tables[[name]]$family <- rep("lognormal", nrow(tables[[name]]))
        tables[[name]]$pred_scale <- rep("median", nrow(tables[[name]]))
      }
    }
    tables
  })

  fitted <- which(vapply(model_list, inherits, logical(1), "tam_fit"))
  pattern_units <- if (length(fitted)) {
    displayed <- pop_list[[fitted[1L]]]
    first_unit <- function(d) utils::head(d$unit[!is.na(d$unit)], 1L)
    list(numbers = first_unit(displayed$N), mass = first_unit(displayed$ssb))
  } else NULL
  patterns <- lapply(seq_along(model_list), function(i) {
    fit <- model_list[[i]]
    .tidy_patterns(pop_list[[i]], reference = inherits(fit, "tam_ref"),
      ssb_definition = if (inherits(fit, "tam_fit")) .ssb_timing_label(fit$dat) else NULL,
      target_units = pattern_units)
  })
  names(patterns) <- names(model_list)
  par_list <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_ref")) {
      return(list(fixed = fit$fixed_par, random = fit$random_par))
    }
    has_fixed <- !is.null(fit$fixed_par)
    has_random <- !is.null(fit$random_par)
    if (has_fixed && has_random && interval_matches(fit$fixed_par) && interval_matches(fit$random_par)) {
      list(fixed = fit$fixed_par, random = fit$random_par)
    } else {
      tidy_par(fit, interval = interval)
    }
  })

  obs_list <- c(obs_list, sampled_obs)
  obs_list <- obs_list[intersect(names(fits_info$fits), names(obs_list))]
  obs_pred <- stack_nested(obs_list, label = id_col, label_type = label_type)
  residual_seeds <- Filter(Negate(is.null), lapply(obs_list, attr, which = "residual_seed", exact = TRUE))
  if (length(residual_seeds)) attr(obs_pred, "residual_seed") <- residual_seeds
  quantile_metadata <- Filter(Negate(is.null), lapply(obs_list, attr, which = "quantile", exact = TRUE))
  if (length(quantile_metadata)) attr(obs_pred, "quantile") <- quantile_metadata
  osa_metadata <- lapply(seq_along(model_list), function(i) {
    metadata <- attr(obs_list[[names(model_list)[i]]], "osa", exact = TRUE)
    if (is.null(metadata)) metadata <- model_list[[i]]$osa
    metadata
  })
  names(osa_metadata) <- names(model_list)
  osa_metadata <- Filter(Negate(is.null), osa_metadata)
  if (length(osa_metadata)) {
    attr(obs_pred, "osa") <- osa_metadata
    for (name in names(obs_pred)) attr(obs_pred[[name]], "osa") <- osa_metadata
  }
  .unit_label(obs_pred$catch, "")
  if (is.data.frame(obs_pred$index)) {
    for (tab in split(obs_pred$index, obs_pred$index$survey)) .unit_label(tab, "")
  }
  fixed_par <- stack_nested(lapply(par_list, `[`, "fixed"), label = id_col, label_type = label_type)
  random_par <- stack_nested(lapply(par_list, `[[`, "random"), label = id_col, label_type = label_type)

  fixed_tbl <- fixed_par$fixed
  attr(fixed_tbl, "interval") <- interval

  random_tbls <- lapply(random_par, function(tab) {
    attr(tab, "interval") <- interval
    tab
  })
  attr(random_tbls, "interval") <- interval

  out <- list(
    obs_pred   = obs_pred,
    osa        = osa_metadata,
    pop        = pop,
    patterns   = stack_nested(patterns, label = id_col, label_type = label_type),
    fixed_par  = fixed_tbl,
    random_par = random_tbls
  )
  if (length(summaries)) out$residual_summary <- summaries
  recruitment <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_ref")) {
      return(list())
    }
    Filter(function(x) is.data.frame(x) && nrow(x) > 0L, tidy_recruitment(fit, interval))
  })
  out$recruitment <- stack_nested(recruitment, label = id_col, label_type = label_type)
  density <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_fit")) .mortality_density_tables(fit, interval)
  })
  if (any(lengths(density))) {
    out <- c(out, stack_nested(density, label = id_col, label_type = label_type))
  }
  covariates <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_fit") && length(fit$dat$covariates)) tidy_covariates(fit, interval)
  })
  if (any(lengths(covariates))) {
    out$covariates <- stack_list(Filter(Negate(is.null), covariates), label = id_col, label_type = label_type)
  }
  deviations <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_ref")) list() else .tidy_process_deviations(fit)
  })
  out$deviations <- stack_nested(deviations, label = id_col, label_type = label_type)
  out$process_residuals <- if (process_residuals) {
    process_residuals(model_list = model_list, process_seed = process_seed,
      label = id_col, label_type = label_type)
  } else {
    .stack_process_residuals(model_list, process_seed, id_col, label_type, enabled = FALSE)
  }
  effects <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_ref")) {
      return(list())
    }
    if (!is.null(fit$formula_effects) && interval_matches(fit$formula_effects)) {
      fit$formula_effects
    } else {
      .tidy_formula_effects(fit, interval = interval)
    }
  })
  if (any(lengths(effects))) {
    components <- c("levels", "increments", "contributions")
    if (any(vapply(effects,function(x)length(x$smooths) > 0L,logical(1)))) components <- c(components,"smooths")
    out$formula_effects <- stats::setNames(lapply(components, function(nm) {
      stack_nested(lapply(effects, `[[`, nm), label = id_col, label_type = label_type)
    }), components)
  }

  attr(out, "interval") <- interval
  attr(out, "label") <- id_col
  attr(out, "label_type") <- label_type

  out
}

# Matrix views use each age-specific table's units, independently of aggregate
# comparison scales. Unknown reference units remain unavailable.
.tidy_patterns <- function(pop, reference = FALSE, ssb_definition = NULL, target_units = NULL) {
  sources <- c(Abundance = "N", Biomass = "B", SSB = "S",
               F = "F", M = "M", Z = "Z")
  tables <- lapply(names(sources), function(metric) {
    name <- sources[[metric]]
    d <- pop[[name]]
    if (!is.data.frame(d) || !all(c("year", "age", "est") %in% names(d))) return(NULL)
    d$age <- suppressWarnings(as.numeric(as.character(d$age)))
    d <- d[is.finite(d$age) & is.finite(d$year), , drop = FALSE]
    if (!nrow(d)) return(NULL)
    d <- d[intersect(c("year", "age", "est", "is_proj", "unit", "definition", "notes"), names(d))]
    # Matrix comparisons use a common scale only when the supplied unit is known.
    kind <- if (metric == "Abundance") "numbers" else if (metric %in% c("Biomass", "SSB")) "mass" else "rate"
    unit <- switch(kind, numbers = target_units$numbers, mass = target_units$mass, rate = "per year")
    units <- if ("unit" %in% names(d)) d$unit else rep(NA_character_, nrow(d))
    if (!length(unit) || is.na(unit)) unit <- units[which(!is.na(units))[1L]]
    multiplier <- .unit_scale(units, kind) / .unit_scale(unit, kind)
    known <- is.finite(multiplier)
    d$est[known] <- d$est[known] * multiplier[known]
    if (reference) d$est[!known] <- NA_real_
    d$unit <- ifelse(known, unit, units)
    d$metric <- metric
    if (metric == "SSB" && !is.null(ssb_definition)) d$definition <- ssb_definition
    d
  })
  names(tables) <- names(sources)
  bind <- function(names) {
    selected <- Filter(Negate(is.null), tables[names])
    if (!length(selected)) return(NULL)
    columns <- unique(unlist(lapply(selected, names)))
    selected <- lapply(selected, function(d) {
      for (name in setdiff(columns, names(d))) d[[name]] <- NA
      d[columns]
    })
    do.call(rbind, unname(selected))
  }
  list(population = bind(c("Abundance", "Biomass", "SSB")), mortality = bind(c("F", "M", "Z")))
}


#' Tidy measurements and trajectories for annual latent covariates
#'
#' Obtain one row per model year and covariate. Annual measurements and their
#' supplied uncertainty are kept separate from the estimated trajectory. A
#' declared series appears even when no population or observation formula uses it.
#'
#' @param fit A model returned by [fit_tam()].
#' @param interval Coverage of the normal-approximation intervals.
#' @return A data frame with native-scale estimates, measurements and intervals,
#' standardized measurement residuals and process innovations. Projected years
#' have missing measurements. Measurement residuals condition on the fitted
#' state and can be affected by shrinkage. An empty data frame indicates that
#' the model has no declared covariates.
#' @details Measurement limits use the supplied observation SD and the chosen
#' interval coverage. On the identity scale they are symmetric about the
#' observation. On the log scale they use `obs_sd / obs` as the log SD,
#' then transform both limits back to the original units. Trajectory limits
#' use the fitted state's standard error when available.
#' @seealso [tidy_tam()], [plot_covariate()], [density_dependent()]
#' @export
tidy_covariates <- function(fit, interval = .95) {
  fit <- .require_tam_fit(fit, arg = "fit")
  if (!length(fit$dat$covariates)) return(data.frame())
  if (length(interval) != 1L || !is.finite(interval) || interval <= 0 || interval >= 1) {
    cli::cli_abort("Supply an interval between zero and one.")
  }
  z <- stats::qnorm((1 + interval) / 2)
  state <- fit$rep$covariate_state
  sdr <- fit[["sdrep"]]
  se <- if (!is.null(sdr) && isTRUE(sdr$pdHess)) {
    as.list(sdr, "Std. Error", report = TRUE)$covariate_state
  }
  if (is.null(se)) se <- matrix(NA_real_, nrow(state), ncol(state))
  innovations <- fit$rep$covariate_innovation
  pieces <- lapply(seq_along(fit$dat$covariates), function(j) {
    s <- fit$dat$covariates[[j]]
    inverse <- if (s$process_scale == "log") exp else identity
    x <- state[, j]
    data.frame(covariate = names(fit$dat$covariates)[j], year = fit$dat$years,
      source = s$source, process = s$process, scale = s$process_scale,
      obs = s$obs, obs_sd = s$obs_sd, obs_lwr = inverse(s$y - z * s$se),
      obs_upr = inverse(s$y + z * s$se), est = inverse(x),
      lwr = inverse(x - z * se[, j]), upr = inverse(x + z * se[, j]),
      measurement_residual = (s$y - x) / s$se, innovation = innovations[, j],
      is_proj = fit$dat$is_proj, row.names = NULL)
  })
  do.call(rbind, pieces)
}


#' Tidy recruitment relationships and residuals
#'
#' @description
#' Collect recruitment predictions and process residuals. For stock-recruit
#' models, also collect the fitted curve and each recruitment estimate paired
#' with the spawning biomass that produced it. Early fixed
#' boundary recruitment states are excluded from process diagnostics.
#'
#' @param fit A fitted `tam_fit` object.
#' @param interval Confidence level, default `0.95`.
#' @return A named list of tables: `mean`, `prediction`, `residual`, `innovation`,
#'   and, for stock-recruit models, `pairs`, `curve`, and `reference`.
#'   If historical parent spawning biomass is invalid, the annual pairs
#'   remain available for diagnosis. The curve and its reference settings
#'   are omitted. See [check_tam()].
#' @details Recruitment and curve estimates are medians with log-scale SEs.
#' Residuals are signed log-scale deviations with SEs on their reported scale.
#' RW residuals are increments; AR1 residuals are deviations from the baseline,
#' while innovations remove the preceding residual's predicted contribution.
#' Deterministic recruitment has no residual/innovation tables; stock-recruit
#' pairs retain missing residual values and available derived uncertainty.
#' The curve uses median historical values for ordinary numeric covariates and
#' the reference levels for factors. For a model with smooths, those settings
#' use the historical years with an eligible stock-recruit relationship.
#' Each smooth contributes zero on the log scale, its average over those years.
#' Annual means and predictions include the fitted smooth for that year.
#' `reference` identifies the settings used for the curve. Curve intervals use the
#' exact curve derivatives and RTMB's fixed-parameter covariance (the delta
#' method), including all estimated curve controls and their covariance.
#' `ssb` is actual parent biomass. `effective_ssb` is the input to the
#' density regulator. `productivity` is median recruitment per unit of actual
#' SSB. Curve intervals for productivity condition on that SSB. On the
#' reference curve `extrapolated` identifies biomass outside the range of
#' eligible historical pairs. `controls` records fixed and estimated response
#' parameters for the experimental variants.
#' Pair, prediction and residual uncertainty comes from RTMB's reported
#' derived quantities. Missing
#' uncertainty remains `NA`. Curve intervals do not include new process noise.
#' Recruitment predictions and curves carry abundance `unit` labels when
#' supplied. Pair/curve `parent_unit` identifies the SSB scale separately.
#' @examples
#' \dontrun{
#' fit <- fit_tam(cod_obs,
#'   N_settings = list(process = "off"),
#'   R_settings = list(process = "iid", mu_form = ~ bh(ssb))
#' )
#' tidy_recruitment(fit)$pairs
#' }
#' @seealso [recruitment_formulas], [tidy_tam()], [vis_tam()]
#' @export
tidy_recruitment <- function(fit, interval = .95) {
  fit <- .require_tam_fit(fit, arg = "fit")
  rec <- fit$dat$rec
  if (is.null(rec)) {
    return(list())
  }
  z <- stats::qnorm(.5 + interval / 2)
  sdr <- fit[["sdrep"]]
  errors <- if (is.null(sdr)) list() else as.list(sdr, "Std. Error", report = TRUE)
  table <- function(name, logarithmic = FALSE) {
    value <- unname(fit$rep[[name]])
    se <- errors[[name]]
    if (is.null(se)) se <- rep(NA_real_, length(value))
    d <- data.frame(
      year = fit$dat$years[rec$eligible], est = value,
      lwr = value - z * se, upr = value + z * se, se = unname(se),
      se_scale = if (logarithmic) "log" else "reported",
      is_proj = fit$dat$is_proj[rec$eligible]
    )
    if (logarithmic) d <- trans_est(d, exp)
    d
  }
  out <- list(
    mean = table("rec_log_mean", TRUE),
    prediction = table("rec_log_prediction", TRUE)
  )
  if (rec$type != "off") {
    out$residual <- table("rec_residual")
    out$innovation <- table("rec_innovation")
  }
  out$mean$unit <- out$prediction$unit <- .population_unit(fit$dat, "N")
  if (!is.null(rec$curve)) {
    parent <- table("rec_log_parent", TRUE)
    R <- tidy_pop(fit, interval)$recruitment
    R <- R[match(parent$year, R$year), ]
    out$pairs <- data.frame(
      year = parent$year,
      parent_year = parent$year - rec$curve$lag,
      ssb = parent$est, ssb_lwr = parent$lwr, ssb_upr = parent$upr,
      recruitment = R$est, recruitment_lwr = R$lwr, recruitment_upr = R$upr,
      mean = out$mean$est, prediction = out$prediction$est,
      residual = if (rec$type == "off") NA_real_ else out$residual$est, is_proj = parent$is_proj
    )
    p <- .tam_parameter_summary(fit, "Estimate")
    out$pairs$effective_ssb <- exp(.rec_log_input(log(parent$est), p, rec$curve))
    out$pairs$productivity <- out$pairs$mean / parent$est
    out$pairs$unit <- .population_unit(fit$dat, "N")
    out$pairs$parent_unit <- .population_unit(fit$dat, "S_total")
    history <- .rec_parent_ssb(fit)
    if (history$valid) {
      curve <- .rec_curve_table(fit, interval, p, history$ssb)
      out$curve <- curve$curve
      out$curve$unit <- out$pairs$unit[1L]
      out$curve$parent_unit <- out$pairs$parent_unit[1L]
      out$reference <- curve$reference
    }
    variant <- rec$curve$variant
    if (variant != "standard") {
      shape <- variant == "sigmoid"
      control <- if (shape) "shape" else "x50"
      fixed <- rec$curve[[control]]
      out$controls <- data.frame(
        family = rec$curve$type, variant = variant, parameter = control,
        value = if (is.null(fixed)) exp(p[[paste0("log_sr_", control)]]) else fixed,
        estimated = is.null(fixed), unit = if (shape) "unitless" else out$pairs$parent_unit[1L])
      if (!shape) out$controls <- rbind(out$controls,
        transform(out$controls, parameter = "effect", value = p$sr_effect,
          estimated = TRUE, unit = "unitless"))
    }
  }
  attr(out, "interval") <- interval
  out
}

.rec_curve_table <- function(fit, interval, p, parent) {
  rec <- fit$dat$rec
  historic <- if (length(fit$dat$R_terms)) {
    .drop_unused_levels(rec$data[rec$historical, , drop = FALSE])
  } else rec$data[!fit$dat$is_proj, , drop = FALSE]
  reference <- historic[1L, , drop = FALSE]
  variables <- all.vars(rec$fixed_form)
  for (name in variables) {
    value <- historic[[name]]
    reference[[name]] <- if (is.numeric(value)) {
      stats::median(value)
    } else {
      levels <- if (is.factor(value)) levels(value) else sort(unique(value))
      factor(levels[1L], levels = levels, ordered = is.ordered(value))
    }
  }
  # A centered smooth averages to zero over the years used to fit its basis.
  # Both its fixed and penalized columns therefore vanish on the reference curve.
  X <- matrix(0, 1L, ncol(rec$matrix), dimnames = list(NULL, colnames(rec$matrix)))
  if (ncol(rec$matrix)) {
    frame <- stats::model.frame(rec$terms, reference, xlev = rec$xlevels, na.action = stats::na.pass)
    ordinary <- stats::model.matrix(rec$terms, frame, contrasts.arg = rec$contrasts)
    columns <- intersect(colnames(ordinary), colnames(X))
    X[, columns] <- ordinary[, columns, drop = FALSE]
  }
  offset <- if (ncol(X)) drop(X %*% p$rec_beta) else 0
  limits <- range(parent) * c(.05, 1.2)
  if (limits[1L] <= 0 || !is.finite(limits[2L])) limits <- range(parent)
  S <- seq(limits[1L], limits[2L], length.out = 100L)
  value <- as.numeric(.rec_log_curve(log(S), p, rec$curve) + offset)
  se <- rep(NA_real_, length(S))
  sdr <- fit[["sdrep"]]
  if (is.list(sdr) && isTRUE(sdr$pdHess)) {
    # Differentiate the fitted curve itself. The linear reference offset
    # has derivative X and shares covariance with the curve coefficients.
    parameters <- names(.rec_curve_parameters(rec$curve))
    indices <- c(match(parameters, names(sdr$par.fixed)), which(names(sdr$par.fixed) == "rec_beta"))
    V <- sdr$cov.fixed[indices, indices, drop = FALSE]
    if (nrow(V) == length(parameters) + ncol(X) && all(is.finite(V))) {
      theta <- unname(unlist(p[parameters]))
      tape <- RTMB::MakeTape(function(x) {
        args <- stats::setNames(lapply(seq_along(parameters), function(j) x[j]), parameters)
        .rec_log_curve(log(S), args, rec$curve)
      }, theta)
      gradient <- cbind(tape$jacobian(theta), matrix(rep(X, each = length(S)), length(S), ncol(X)))
      se <- sqrt(pmax(0, rowSums((gradient %*% V) * gradient)))
    }
  }
  z <- stats::qnorm(.5 + interval / 2)
  settings <- data.frame(
    covariate = variables,
    value = vapply(variables, function(name) as.character(reference[[name]]), character(1))
  )
  for (term in fit$dat$R_terms) {
    settings <- rbind(settings, data.frame(covariate = term$smooth$label,
      value = "0 (centered log recruitment contribution)"))
  }
  curve <- data.frame(
    ssb = S, est = exp(value), lwr = exp(value - z * se),
    upr = exp(value + z * se), se = se, se_scale = "log",
    effective_ssb = exp(.rec_log_input(log(S), p, rec$curve)),
    extrapolated = S < min(parent) | S > max(parent)
  )
  curve$productivity <- curve$est / S
  curve$productivity_lwr <- curve$lwr / S
  curve$productivity_upr <- curve$upr / S
  list(curve = curve, reference = unique(settings))
}
