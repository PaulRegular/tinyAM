#' Extract observation residuals
#'
#' Return catch and survey residuals with their year, age and series labels.
#' Use these rows for plots or further checks. Standardized residuals condition
#' on the fitted population states. Estimating those states from the same data
#' can reduce residual spread. Across-age observation correlation remains.
#' @param object A fitted `tam_fit`.
#' @param type `"quantile"` (default), `"standardized"`, `"log"` (log observation
#'   minus log positive median), `"response"` (observation minus prediction), or
#'   `"osa"`.
#' @param method For `type = "quantile"`, use `"mle-mvn"` for a Gaussian draw of
#'   the random effects, `"mle-mcmc"` for a retained Stan draw, `"mle-eb"` for the
#'   fitted states, or `"auto"` to choose by model. With `NULL`, use the supplied
#'   draws, the retained method or the automatic choice, in that order.
#'   For `type = "osa"`, select an algorithm from [add_osa_residuals()].
#'   Supplying a method explicitly requests a fresh calculation.
#' @param ... For `type = "osa"`, controls passed to [RTMB::oneStepPredict()], such as
#'   `trace = FALSE` or `parallel = FALSE`.
#'   `subset` and `conditional` index included observations in likelihood order;
#'   unrequested rows retain missing residuals.
#'   Explicit controls request a fresh calculation; other residual types reject them.
#' @param residual_seed Optional nonnegative integer for `type = "quantile"`.
#'   Controls the Gaussian state draw or the selection from retained draws
#'   and the randomization of recorded zeros.
#'   Defaults to the stored seed, or 123456. Supplying a seed requests a fresh
#'   calculation. The caller's random-number state is preserved.
#' @param draws Optional [sample_tam()] output from this fit. The method
#'   defaults to the one used by the sampler. Required for `"mle-mcmc"`.
#' @param iteration,chain Optional one-based positions in `draws`. Iteration
#'   counts from the first retained draw after warmup. The seed selects
#'   each position that you leave unspecified.
#' @details
#' ## Residual scales
#' For lognormal, Gamma and generalized gamma families, standardized residuals
#' compare the log observation with its mean on the log scale, divided by its
#' log-scale SD. Delta versions use only the positive component for this
#' calculation; sampled zeros have missing standardized residuals.
#' Tweedie uses response-scale Pearson residuals: the observation minus its mean,
#' divided by its SD. These include sampled zeros.
#' Log residuals compare positive observations with the positive median.
#' Response residuals subtract `pred`, as defined by [tidy_obs_pred()].
#' For delta and Tweedie families this prediction is the mean including zeros.
#'
#' ## Quantile residuals
#' Transform each observation's cumulative probability to a standard Normal
#' quantile. These residuals account for each family's distribution shape.
#' For `"mle-mvn"` and `"mle-mcmc"`, fixed effects stay at their estimates and
#' all fitted random effects are sampled together. The Gaussian approximation uses their
#' conditional mode and precision (inverse covariance). Evaluate the catch and
#' survey distributions at this draw, using the approach described in the
#' [sdmTMB residual documentation](https://sdmtmb.github.io/sdmTMB/reference/residuals.sdmTMB.html).
#' With `draws`, use one complete Gaussian or Stan state for all ages, years,
#' fisheries and surveys. Use the same `residual_seed` to randomize recorded
#' zeros consistently between methods. Check Stan convergence before interpreting
#' these diagnostics. Changing the selected draw can change residual patterns.
#'
#' The fitted-state method `"mle-eb"` evaluates the same distributions at the
#' mode, the fitted states. For lognormal observations at the mode, quantile and standardized
#' residuals agree. All quantile methods randomize uniformly across the
#' cumulative probability step at each sampled zero. Positive continuous
#' observations do not need this randomization. Missing observations,
#' projections and structural zeros have missing quantile residuals.
#' These are marginal quantiles: they retain across-age observation correlation
#' rather than removing it.
#'
#' The automatic choice uses `"mle-mvn"` when there are fitted random effects and
#' the conditional draw is usable. Otherwise it uses `"mle-eb"`. If a draw
#' fails, the returned metadata records the reason. An explicit request for
#' `"mle-mvn"` in that case gives an error.
#'
#' ## One-step-ahead residuals
#' `type = "osa"` reuses retained residuals when no method or computation
#' controls are supplied. Otherwise it recalculates catch and survey residuals
#' together with one algorithm at fitted parameter values. This can be expensive,
#' but does not refit the model or re-estimate fixed parameters. OSA is available
#' for all-lognormal fits without measured latent covariates.
#'
#' The supplied fit is unchanged. Use `vis_tam(fit, draws)` to compare the
#' fitted model and conditional samples. Use [add_residuals()] to retain
#' fitted-model diagnostics for later extraction and dashboard use.
#' @return A data frame with year, age, type (catch/index), survey, observations,
#'   predictions, residuals, and available unit/fleet columns. OSA output also
#'   identifies `osa_method`. The `residual_type` attribute names the requested
#'   scale. Quantile output identifies the method and any fallback in the table.
#'   The `quantile` attribute records the requested and used methods, status and
#'   seed, plus the iteration and chain for retained draws. For sampled states,
#'   `quantile_pred` and `quantile_sd` give the prediction and dispersion used
#'   for the quantile residual. The `osa` attribute retains available method,
#'   settings and coverage.
#' @examples
#' \dontrun{
#' residuals(fit)
#' residuals(fit, type = "log")
#' residuals(fit, type = "standardized")
#' residuals(fit, method = "mle-eb")
#' draws <- sample_tam(fit)
#' residuals(fit, method = "mle-mcmc", draws = draws, iteration = 1, chain = 1)
#' residuals(fit, type = "osa", method = "oneStepGeneric", trace = FALSE)
#' }
#' @seealso [process_residuals()], [tidy_obs_pred()], [plot_bubbles()]
#' @importFrom stats residuals
#' @export
residuals.tam_fit <- function(object, type = c("quantile", "standardized", "log", "response", "osa"),
                             method = NULL, ..., residual_seed = NULL, draws = NULL,
                             iteration = NULL, chain = NULL) {
  object <- .require_tam_fit(object, arg = "object")
  type <- match.arg(type)
  controls <- list(...)
  .validate_residual_controls(type, method, controls)
  if (type != "quantile" && !is.null(residual_seed)) {
    cli::cli_abort("{.arg residual_seed} is only used with type = 'quantile'.")
  }
  if (is.null(draws) && (!is.null(iteration) || !is.null(chain) || identical(method, "mle-mcmc"))) {
    cli::cli_abort("Supply {.arg draws} from {.fn sample_tam} to select a retained draw.")
  }
  if (!is.null(draws) && type != "quantile") {
    cli::cli_abort("{.arg draws} is only used with type = 'quantile'.")
  }
  if (type == "osa") {
    .check_osa_family(object)
    explicit <- !is.null(method) || length(controls) > 0L
    if (is.null(method)) method <- "oneStepGaussianOffMode"
    .osa_method(method, controls)
  }
  tables <- if (is.null(draws)) .observation_tables(object) else
    .draw_observation_quantiles(object, draws, residual_seed, iteration, chain, method)
  if (type == "quantile") {
    if (is.null(draws)) tables <- .observation_quantiles(object, tables, method, residual_seed)
    quantile <- attr(tables, "quantile", exact = TRUE)
    if (quantile$status == "fallback") {
      cli::cli_inform("Using fitted-state quantile residuals: {quantile$detail}")
    }
  }
  metadata <- attr(tables, "osa", exact = TRUE)
  if (is.null(metadata)) metadata <- object$osa
  missing_osa <- vapply(tables, function(d) is.data.frame(d) && nrow(d) > 0L &&
    !"osa_res" %in% names(d) && any(is.finite(d$obs) & d$obs > 0 & if (is.null(d$is_proj)) TRUE else !d$is_proj), logical(1))
  if (type == "osa" && (explicit || any(missing_osa))) {
    computed <- .compute_osa_residuals(object, method, controls)
    metadata <- computed$metadata
    tables <- .attach_osa_tables(tables, computed$tables, metadata)
  }

  out <- .bind_rows(lapply(names(tables), function(name) {
    d <- tables[[name]]
    if (!is.data.frame(d) || !nrow(d)) return(NULL)
    zero_capable <- .is_zero_family(d$family)
    residual <- switch(type, standardized = d$std_res, osa = d$osa_res,
      quantile = d$quantile_res,
      response = d$obs - d$pred, log = {
        if (!is.null(d$log_res)) {
          d$log_res
        } else {
          value <- suppressWarnings(log(d$obs) - log(d$pred))
          if (!is.null(d$sd) && !is.null(d$std_res)) {
            underflow <- which(d$pred == 0 & d$obs > 0 & is.finite(d$std_res) & is.finite(d$sd))
            value[underflow] <- d$std_res[underflow] * d$sd[underflow]
          }
          value
        }
      })
    if (is.null(residual)) residual <- rep(NA_real_, nrow(d))
    keep <- is.finite(d$obs) & d$obs > 0 & is.finite(residual)
    if (type %in% c("quantile", "response", "standardized")) {
      zero <- which(d$obs == 0 & if (type == "standardized") d$family %in% "tweedie" else zero_capable)
      keep[zero] <- is.finite(residual[zero])
    }
    if ("is_proj" %in% names(d)) keep <- keep & !d$is_proj
    residual[!keep] <- NA_real_
    if (type == "osa" && !"osa_method" %in% names(d)) {
      d$osa_method <- rep(if (is.null(metadata$method)) NA_character_ else metadata$method, nrow(d))
    }
    columns <- c("year", "age", "survey", "fleet", "obs", "pred", "unit", "is_proj",
      "family", "delta_type", "pred_scale")
    if (type == "osa") columns <- c(columns, "osa_method")
    if (type == "quantile") columns <- c(columns, "quantile_method", "quantile_status",
      "quantile_detail", "quantile_pred", "quantile_sd", "quantile_iteration", "quantile_chain")
    d <- d[intersect(columns, names(d))]
    d$type <- name; d$residual <- residual
    if (!"survey" %in% names(d)) d$survey <- NA_character_
    d
  }))
  attr(out, "residual_type") <- type
  if (type == "osa" && !is.null(metadata)) attr(out, "osa") <- metadata
  if (type == "quantile") {
    attr(out, "residual_seed") <- quantile$seed
    attr(out, "quantile") <- quantile
  }
  out
}

#' Calculate and retain observation residuals
#'
#' Store residuals in a returned copy of a fitted model for use with
#' [residuals()] and [vis_tam()]. One-step-ahead residuals are available
#' for all-lognormal fits without measured latent covariates. Standardized
#' residuals are already in the fit. See [residuals.tam_fit()] for the methods
#' and their interpretation.
#'
#' @param fit A fitted `tam_fit`.
#' @param type `"quantile"` (default) or `"osa"`.
#' @param ... For `type = "osa"`, arguments to [add_osa_residuals()].
#' @param method For quantile residuals use `"auto"`, `"mle-mvn"` or `"mle-eb"`.
#'   Use [residuals.tam_fit()] with `draws` to inspect retained Stan samples.
#'   For one-step-ahead residuals see [add_osa_residuals()].
#' @param residual_seed Optional nonnegative integer for the Gaussian draw and
#'   randomization of observed zeros. Defaults to the stored seed or 123456.
#' @return A `tam_fit` with retained `quantile_res` or `osa_res` columns in
#'   `$obs_pred`. The supplied fit and the caller's random-number state are
#'   unchanged by the quantile calculation.
#' @seealso [residuals.tam_fit()], [add_osa_residuals()], [tidy_obs_pred()]
#' @export
add_residuals <- function(fit, type = c("quantile", "osa"), ..., residual_seed = NULL, method = NULL) {
  fit <- .require_tam_fit(fit, arg = "fit")
  type <- match.arg(type)
  .validate_residual_controls(type, method, list(...))
  if (type == "osa") {
    if (!is.null(residual_seed)) cli::cli_abort("{.arg residual_seed} is only used for quantile residuals.")
    if (is.null(method)) return(add_osa_residuals(fit, ...))
    return(add_osa_residuals(fit, method = method, ...))
  }
  fit$obs_pred <- .observation_quantiles(fit, .observation_tables(fit), method, residual_seed)
  fit
}

.validate_residual_controls <- function(type, method, controls) {
  if ("methods" %in% names(controls)) cli::cli_abort("Use {.arg method}, not {.arg methods}.")
  if (type != "osa" && length(controls)) {
    cli::cli_abort("Additional computation controls are only used with type = 'osa'.")
  }
  if (!is.null(method) && !type %in% c("osa", "quantile")) {
    cli::cli_abort("{.arg method} is only used with type = 'osa' or type = 'quantile'.")
  }
}

.quantile_method <- function(method) {
  choices <- c("auto", "mle-mvn", "mle-eb")
  if (!is.character(method) || length(method) != 1L || !method %in% choices) {
    cli::cli_abort("Quantile method must be one of {.val {choices}}.")
  }
  method
}

.fitted_random_indices <- function(fit) {
  random <- fit$obj$env$lrandom
  if (is.function(random)) which(random()) else integer()
}

# Evaluate one joint state, including observation parameters that depend on it.
.state_observation_quantiles <- function(fit, state, seed, uniforms = NULL) {
  random <- .fitted_random_indices(fit)
  if (length(state) != length(random) || any(!is.finite(state))) {
    cli::cli_abort("The sampled random effects are incomplete or non-finite.")
  }
  par <- fit$parameter_values
  par[random] <- state
  sampled <- list(dat = fit$dat, rep = fit$obj$report(par))
  tables <- .add_quantile_residuals(.tidy_obs_predictions(sampled, positive_medians = FALSE),
    seed, uniforms = uniforms)
  map <- fit$dat$obs_map
  for (name in names(tables)) {
    included <- map$is_observed[map$type == name]
    if (any(!is.finite(tables[[name]]$quantile_res[included]))) {
      cli::cli_abort("The sampled predictions did not yield finite residuals for all likelihood observations.")
    }
    tables[[name]]$quantile_res[!included] <- NA_real_
    tables[[name]]$quantile_pred <- tables[[name]]$pred
    tables[[name]]$quantile_sd <- tables[[name]]$sd
  }
  tables
}

.draw_observation_quantiles <- function(fit, draws = NULL, seed = NULL, iteration = NULL,
                                        chain = NULL, method = NULL) {
  random <- .fitted_random_indices(fit)
  if (!length(random)) cli::cli_abort("There are no fitted random effects to sample.")
  if (is.null(seed)) seed <- attr(fit$obs_pred, "residual_seed", exact = TRUE)
  seed <- .observation_residual_seed(seed)
  if (!is.null(draws)) {
    .validate_sample_fit(fit, draws)
    if (!is.null(method) && !identical(method, "auto") && !identical(method, draws$method)) {
      cli::cli_abort("{.arg method} must match the supplied {.arg draws} ({.val {draws$method}}).")
    }
    states <- .sample_states(draws)
  }
  map <- fit$dat$obs_map
  .with_diagnostic_seed(seed, {
    # Use the same uniforms in likelihood order regardless of the state sampler.
    zero <- which(map$is_observed & .is_zero_family(map$family) & fit$dat$obs_values == 0)
    uniforms <- stats::runif(length(zero))
    if (is.null(draws)) {
      # At fixed MLEs the random/random block of the joint precision is conditional.
      precision <- .diagnostic_joint_precision(fit)
      factor <- .precision_factor(precision[random, random, drop = FALSE])
      state <- fit$parameter_values[random] + .precision_perturbation(factor)
    } else {
      position <- function(x, n, arg) {
        # A supplied iteration must leave the seeded chain choice unchanged.
        selected <- sample.int(n, 1L)
        if (is.null(x)) return(selected)
        if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 || x > n || x != floor(x)) {
          cli::cli_abort("{.arg {arg}} must be an integer between 1 and {n}.")
        }
        as.integer(x)
      }
      iteration <- position(iteration, dim(states)[1L], "iteration")
      chain <- position(chain, dim(states)[2L], "chain")
      state <- states[iteration, chain, ]
    }
  })
  tables <- .state_observation_quantiles(fit, state, seed, uniforms)
  if (is.null(draws)) return(tables)
  if (is.null(method)) method <- draws$method
  .record_observation_quantiles(tables, draws$method, method, seed, iteration = iteration, chain = chain)
}

.copy_observation_quantiles <- function(tables, source, columns) {
  for (name in names(tables)) {
    rows <- .observation_match(tables[[name]], source[[name]])
    copy <- intersect(columns, names(source[[name]]))
    tables[[name]][copy] <- source[[name]][rows, copy, drop = FALSE]
  }
  tables
}

.observation_quantiles <- function(fit, tables, method = NULL, seed = NULL) {
  cached <- fit$obs_pred
  retained <- attr(cached, "quantile", exact = TRUE)
  if (is.null(method) && is.null(seed) && !is.null(retained)) {
    tables <- .copy_observation_quantiles(tables, cached,
      c("quantile_res", "quantile_method", "quantile_status", "quantile_detail",
        "quantile_pred", "quantile_sd"))
    attr(tables, "quantile") <- retained
    attr(tables, "residual_seed") <- retained$seed
    return(tables)
  }
  if (is.null(seed)) seed <- attr(cached, "residual_seed", exact = TRUE)
  seed <- .observation_residual_seed(seed)
  if (is.null(method)) method <- if (is.null(retained)) "auto" else retained$requested
  requested <- .quantile_method(method)
  method <- requested
  if (requested == "auto") {
    method <- if (length(.fitted_random_indices(fit))) "mle-mvn" else "mle-eb"
  }
  detail <- NA_character_
  if (method == "mle-mvn") {
    sampled <- tryCatch(.draw_observation_quantiles(fit, seed = seed), error = identity)
    if (inherits(sampled, "error")) {
      detail <- conditionMessage(sampled)
      if (requested == "mle-mvn") cli::cli_abort(c("Sampled-state quantile residuals are unavailable.",
        "x" = "{detail}", "i" = "Use method = 'mle-eb' to evaluate quantiles at the fitted states."))
      method <- "mle-eb"
    } else {
      tables <- .copy_observation_quantiles(tables, sampled, c("quantile_res", "quantile_pred", "quantile_sd"))
    }
  }
  if (method == "mle-eb") tables <- .add_quantile_residuals(tables, seed)
  .record_observation_quantiles(tables, method, requested, seed, detail)
}

.record_observation_quantiles <- function(tables, method, requested, seed,
                                          detail = NA_character_, iteration = NULL, chain = NULL) {
  status <- if (is.na(detail)) "ok" else "fallback"
  metadata <- list(method = method, requested = requested, status = status, detail = detail, seed = seed)
  metadata$iteration <- iteration
  metadata$chain <- chain
  for (name in names(tables)) {
    n <- nrow(tables[[name]])
    tables[[name]]$quantile_method <- rep(method, n)
    tables[[name]]$quantile_status <- rep(status, n)
    tables[[name]]$quantile_detail <- rep(detail, n)
    if (!is.null(iteration)) {
      tables[[name]]$quantile_iteration <- rep(iteration, n)
      tables[[name]]$quantile_chain <- rep(chain, n)
    }
    if (method == "mle-eb") {
      tables[[name]]$quantile_pred <- tables[[name]]$quantile_sd <- NULL
    }
  }
  attr(tables, "quantile") <- metadata
  attr(tables, "residual_seed") <- seed
  tables
}

.observation_residual_seed <- function(seed = NULL) {
  if (is.null(seed)) return(123456L)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    cli::cli_abort("{.arg residual_seed} must be a nonnegative integer.")
  }
  as.integer(seed)
}

.residual_uniform <- function(n, seed) {
  if (!n) return(numeric())
  .with_diagnostic_seed(seed, stats::runif(n))
}

.add_quantile_residuals <- function(tables, seed = NULL, uniforms = NULL) {
  if (is.null(seed)) seed <- attr(tables, "residual_seed", exact = TRUE)
  seed <- .observation_residual_seed(seed)
  index <- lapply(tables, function(d) {
    if (is.null(d$family)) return(integer())
    which(.is_zero_family(d$family) & d$is_observed & !d$is_structural & d$obs == 0)
  })
  if (is.null(uniforms)) uniforms <- .residual_uniform(sum(lengths(index)), seed)
  offset <- 0L
  for (name in names(tables)) {
    d <- tables[[name]]
    values <- if (is.null(d$std_res)) rep(NA_real_, nrow(d)) else d$std_res
    positive <- if (is.null(d$family)) integer() else
      which(d$family != "lognormal" & d$is_observed & !d$is_structural & d$obs > 0)
    for (family in unique(d$family[positive])) {
      rows <- positive[d$family[positive] == family]
      if (family == "tweedie") {
        log_mean <- d$log_obs_positive_mean[rows] + d$log_p_positive[rows]
        log_obs <- log(d$obs[rows])
        log_upper <- .tweedie_log_cdf(log_obs, log_mean, d$sd[rows], d$tweedie_power[rows],
          lower.tail = FALSE)
        values[rows] <- stats::qnorm(log_upper, lower.tail = FALSE, log.p = TRUE)
        use_lower <- which(log_upper > log(.5) | is.na(log_upper))
        if (length(use_lower)) {
          i <- rows[use_lower]
          log_lower <- .tweedie_log_cdf(log_obs[use_lower], log_mean[use_lower],
            d$sd[i], d$tweedie_power[i], lower.tail = TRUE)
          values[i] <- stats::qnorm(log_lower, log.p = TRUE)
        }
        next
      }
      tail <- if (family == "delta_lognormal") {
        function(lower) stats::pnorm(values[rows], lower.tail = lower, log.p = TRUE)
      } else {
        function(lower) .positive_log_cdf(family, log(d$obs[rows]),
          d$log_obs_positive_mean[rows], d$sd[rows], d$gengamma_Q[rows], lower.tail = lower)
      }
      log_lower <- tail(TRUE)
      log_upper <- d$log_p_positive[rows] + tail(FALSE)
      values[rows] <- stats::qnorm(log_upper, lower.tail = FALSE, log.p = TRUE)
      use_lower <- which(log_upper > log(.5))
      if (length(use_lower)) {
        i <- rows[use_lower]
        lower_component <- d$log_p_positive[i] + log_lower[use_lower]
        zero_component <- d$log_p_zero[i]
        largest <- pmax(zero_component, lower_component)
        lower <- largest + log1p(exp(pmin(zero_component, lower_component) - largest))
        lower[which(largest == -Inf)] <- -Inf
        values[i] <- stats::qnorm(lower, log.p = TRUE)
      }
    }
    zero <- index[[name]]
    if (length(zero)) {
      u <- uniforms[offset + seq_along(zero)]
      offset <- offset + length(zero)
      # A zero probability can underflow on the ordinary probability scale.
      values[zero] <- stats::qnorm(d$log_p_zero[zero] + log(u), log.p = TRUE)
    }
    values[!is.finite(values)] <- NA_real_
    if ("is_proj" %in% names(d)) values[which(d$is_proj)] <- NA_real_
    d$quantile_res <- values
    tables[[name]] <- d
  }
  attr(tables, "residual_seed") <- seed
  tables
}

