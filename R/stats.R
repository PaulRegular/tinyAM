#' Compute Mohn's rho for retrospective analyses
#'
#' @description
#' Measure how terminal estimates change when recent years are removed.
#' Mohn's rho is the average proportional difference between each shorter
#' fit and the reference fit in the same year.
#'
#' @param data A data frame with columns (e.g., data frames in `pop` output from [fit_retro()]):
#'
#' - **year**: integer or numeric assessment year of the estimate.
#' - **fold**: integer or numeric label for the retrospective peel
#'   (typically the terminal year of the dataset used for that run).
#' - **est**: numeric estimate (e.g., SSB, F, recruitment) on which
#'   Mohn's rho is calculated.
#' - **is_proj**: logical; `TRUE` for projection rows, `FALSE` otherwise.
#'
#' @details
#' Projection rows are excluded. The largest retained `fold` is the reference
#' assessment. Each earlier peel contributes its estimate at `year == fold`,
#' compared with the reference estimate for that same year:
#' \deqn{\rho=\frac{1}{K}\sum_{k=1}^K
#' \frac{\widehat X^{(k)}_{y_k}-\widehat X^{(ref)}_{y_k}}
#' {\widehat X^{(ref)}_{y_k}}.}
#' Positive values mean the peeled fits tend to estimate higher values than
#' the reference fit. Supply a single quantity and, for age-specific output,
#' one age at a time. `fold` must already identify terminal historical years;
#' no year shifting or relabeling is performed. Each matched peel has equal weight.
#' If failed fits were dropped, the reference is the latest retained fit.
#' Missing differences are omitted; zero reference estimates can yield infinite
#' or undefined differences.
#'
#' @return A single numeric proportional difference. Returns `NaN` (a missing
#'   numeric value) if there are no non-missing comparisons.
#'
#' @examples
#' df <- data.frame(
#'   year = rep(2010:2015, each = 3),
#'   fold = rep(c(2013, 2014, 2015), times = 6),
#'   est = c(
#'     100, 105, 110, 90, 95, 100, 85, 92, 98,
#'     80, 90, 95, 78, 88, 93, 76, 86, 91
#'   ),
#'   is_proj = FALSE
#' )
#' compute_mohns_rho(df)
#'
#' @references
#' Mohn, R. (1999). The retrospective problem in sequential population analysis:
#' An investigation using cod fishery and simulated data. *ICES Journal of
#' Marine Science*, 56(4), 473–488.
#'
#' @export
compute_mohns_rho <- function(data) {
  d <- data[!data$is_proj, ]
  td <- d[d$fold == max(d$fold), c("year", "est")] # terminal data
  rd <- d[
    d$fold != max(d$fold) &
      d$year == d$fold,
    c("year", "est", "fold")
  ] # retrospective data
  cd <- merge(rd, td, by = "year", suffixes = c("_r", "_t")) # combined data (r = retro, t = terminal)
  cd$pdiff <- (cd$est_r - cd$est_t) / cd$est_t
  mean(cd$pdiff, na.rm = TRUE)
}



# Scoring uses original held-out observations, never a subsequent fitted state.
.bind_rows <- function(rows) {
  rows <- Filter(function(x) is.data.frame(x) && nrow(x), rows)
  if (!length(rows)) return(data.frame())
  keys <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(x) {
    for (key in setdiff(keys, names(x))) x[[key]] <- NA
    x[keys]
  })
  rownames_out <- do.call(rbind, rows)
  rownames(rownames_out) <- NULL
  rownames_out
}

.forecast_pairs <- function(predictions, observations) {
  keys <- c("year", "age", intersect(c("survey", "fleet"), names(observations)))
  observations <- observations[!observations$is_proj, , drop = FALSE]
  obs <- unique(observations[c(keys, "obs", intersect("unit", names(observations)))])
  if (anyDuplicated(obs[keys])) cli::cli_abort("Forecast scoring requires unique observations by year, age and series.")
  p <- predictions[predictions$is_proj, , drop = FALSE]
  p$obs <- p$unit <- NULL
  if (!nrow(p)) return(data.frame())
  d <- merge(p, obs, by = keys, all.x = TRUE, sort = FALSE)
  .add_persistence(d, obs, setdiff(keys, "year"), positive = "survey" %in% keys)
}

.add_persistence <- function(pairs, history, keys, positive = FALSE) {
  pairs$baseline <- NA_real_
  pairs$baseline_year <- NA_real_
  for (i in seq_len(nrow(pairs))) {
    keep <- is.finite(history$obs) & history$year <= pairs$fold[i]
    if (positive) keep <- keep & history$obs > 0
    for (key in keys) keep <- keep & as.character(history[[key]]) == as.character(pairs[[key]][i])
    d <- history[which(keep), , drop = FALSE]
    if (nrow(d)) {
      j <- which.max(d$year)
      pairs$baseline[i] <- d$obs[j]
      pairs$baseline_year[i] <- d$year[j]
    }
  }
  pairs$baseline_gap <- pairs$year - pairs$baseline_year
  pairs
}

.forecast_log_pred <- function(d) {
  positive <- is.finite(d$pred) & d$pred > 0
  prediction <- rep(NA_real_, length(d$pred))
  prediction[positive] <- log(d$pred[positive])
  if (!is.null(d$log_pred_positive)) {
    has_positive_median <- !is.na(d$family) & d$family != "lognormal"
    prediction[has_positive_median] <- d$log_pred_positive[has_positive_median]
    if (!is.null(d$is_structural)) {
      prediction[has_positive_median & d$is_structural %in% TRUE] <- NA_real_
    }
  }
  prediction
}

.forecast_log_cases <- function(d, prediction = .forecast_log_pred(d)) {
  is.finite(d$obs) & d$obs > 0 & is.finite(prediction)
}

.score_forecasts <- function(d, log = TRUE) {
  prediction <- if (log) .forecast_log_pred(d) else d$pred
  valid <- if (log) .forecast_log_cases(d, prediction) else is.finite(d$obs) & is.finite(prediction)
  baseline_valid <- valid & is.finite(d$baseline)
  if (log) baseline_valid <- baseline_valid & d$baseline > 0
  transform <- if (log) base::log else identity
  error <- transform(d$obs[valid]) - prediction[valid]
  e <- abs(transform(d$obs[baseline_valid]) - prediction[baseline_valid])
  b <- abs(transform(d$obs[baseline_valid]) - transform(d$baseline[baseline_valid]))
  denominator <- sum(b)
  data.frame(RMSE = if (length(error)) sqrt(mean(error^2)) else NA_real_,
             MAE = if (length(error)) mean(abs(error)) else NA_real_,
             MASE = if (length(b) && denominator > 0) sum(e) / denominator else NA_real_,
             n = sum(valid), n_mase = sum(baseline_valid),
             mase_reason = if (!length(b)) "No valid forecast/persistence pairs" else if (denominator == 0) "Zero persistence error" else NA_character_)
}

.forecast_index_mean <- function(d) {
  prediction <- d$pred
  lognormal <- if (is.null(d$family)) rep(TRUE, nrow(d)) else
    is.na(d$family) | d$family == "lognormal"
  sd <- if (is.null(d[["sd"]])) rep(NA_real_, nrow(d)) else d$sd
  prediction[lognormal] <- prediction[lognormal] * exp(sd[lognormal]^2 / 2)
  if (!is.null(d$pred_mean)) {
    reported <- !is.na(d$pred_mean)
    prediction[reported] <- d$pred_mean[reported]
  }
  prediction
}

.aggregate_indices <- function(data, supports, predicted = FALSE) {
  if (!nrow(data)) return(data.frame())
  groups <- intersect(c("model", "fold", "horizon", "year", "survey"), names(data))
  if (predicted) data$pred <- .forecast_index_mean(data)
  .bind_rows(lapply(split(data, interaction(data[groups], drop = TRUE)), function(d) {
    ages <- supports[[as.character(d$survey[1])]]
    if (anyDuplicated(d$age) || !setequal(d$age, ages)) return(NULL)
    if (length(unique(d$unit)) > 1L) return(NULL)
    if (any(!is.finite(d$obs) | d$obs < 0)) return(NULL)
    if (predicted && any(!is.finite(d$pred) | d$pred < 0)) return(NULL)
    out <- d[1, groups, drop = FALSE]
    if ("unit" %in% names(d)) out$unit <- d$unit[1]
    out$obs <- sum(d$obs)
    if (predicted) out$pred <- sum(d$pred)
    if (!is.finite(out$obs) || (predicted && !is.finite(out$pred))) return(NULL)
    out
  }))
}

.add_index_lag <- function(pairs, history) {
  if (!nrow(pairs)) return(pairs)
  pairs$baseline_year <- pairs$year - pairs$horizon
  if (!nrow(history)) {
    pairs$baseline <- NA_real_
    return(pairs)
  }
  series <- intersect(c("survey", "unit", "age"), names(history))
  lagged <- history[c(series, "year", "obs")]
  names(lagged) <- c(series, "baseline_year", "baseline")
  merge(pairs, lagged, by = c(series, "baseline_year"), all.x = TRUE, sort = FALSE)
}

.index_benchmarks <- function(history, windows) {
  if (!nrow(history) || !nrow(windows)) return(data.frame())
  .bind_rows(lapply(seq_len(nrow(windows)), function(i) {
    h <- windows$horizon[i]
    # The benchmark in Kell et al. (2021, Eq. 5) starts h years before the forecast window.
    d <- history[history$year >= windows$first_year[i] - h &
                 history$year <= windows$last_year[i], , drop = FALSE]
    if (!nrow(d)) return(NULL)
    d$horizon <- h
    d <- .add_index_lag(d, history)
    d[is.finite(d$baseline), , drop = FALSE]
  }))
}

.valid_aggregate_index <- function(d) {
  is.finite(d$obs) & d$obs >= 0 & is.finite(d$pred) & d$pred >= 0
}

.score_index_series <- function(pairs, benchmark, level) {
  if (!nrow(pairs)) return(data.frame())
  groups <- intersect(c("model", "survey", "unit", "horizon"), names(pairs))
  if (level == "age") groups <- c(groups, "age")
  cases <- split(pairs, lapply(pairs[groups], addNA, ifany = TRUE), drop = TRUE)
  .bind_rows(lapply(cases, function(d) {
    b <- benchmark
    for (key in intersect(groups, names(b))) {
      b <- b[b[[key]] %in% d[[key]][1L], , drop = FALSE]
    }
    lag_error <- abs(b$obs - b$baseline)
    lag_error <- lag_error[is.finite(lag_error)]
    valid <- .valid_aggregate_index(d)
    error <- d$obs[valid] - d$pred[valid]
    mae <- if (length(error)) mean(abs(error)) else NA_real_
    benchmark_mae <- if (length(lag_error)) mean(lag_error) else NA_real_
    reason <- if (!length(error)) "No valid forecasts" else
      if (!length(lag_error)) "No observed persistence pairs" else
      if (benchmark_mae == 0) "Zero persistence error" else NA_character_
    key <- d[1, setdiff(groups, "age"), drop = FALSE]
    cbind(key, data.frame(
      level = level, age = if (level == "age") d$age[1L] else NA_real_, scale = "natural",
      RMSE = if (length(error)) sqrt(mean(error^2)) else NA_real_,
      MAE = mae, MASE = if (is.na(reason)) mae / benchmark_mae else NA_real_,
      n = length(error), n_mase = if (is.na(reason)) length(error) else 0L,
      n_benchmark = length(lag_error), benchmark_MAE = benchmark_mae, mase_reason = reason))
  }))
}

.score_index_ages <- function(pairs, benchmark) {
  age <- .score_index_series(pairs, benchmark, "age")
  if (!nrow(age)) return(list(age = age, pooled = data.frame()))
  groups <- intersect(c("model", "survey", "unit", "horizon"), names(age))
  cases <- split(age, lapply(age[groups], addNA, ifany = TRUE), drop = TRUE)
  pooled <- .bind_rows(lapply(cases, function(a) {
    # Average forecast errors over ages. Use ages with both forecast and
    # persistence errors for the MASE ratio.
    eligible <- is.finite(a$MAE) & a$n_benchmark > 0L
    benchmark_mae <- if (any(eligible)) mean(a$benchmark_MAE[eligible]) else NA_real_
    reason <- if (!any(eligible)) "No observed persistence pairs" else
      if (benchmark_mae == 0) "Zero persistence error" else NA_character_
    cbind(a[1, groups, drop = FALSE], data.frame(
      level = "pooled_age", age = NA_real_, scale = "natural",
      RMSE = sqrt(mean(a$RMSE^2)), MAE = mean(a$MAE),
      MASE = if (is.na(reason)) mean(a$MAE[eligible]) / benchmark_mae else NA_real_,
      n = sum(a$n), n_mase = if (is.na(reason)) sum(a$n[eligible]) else 0L,
      n_benchmark = sum(a$n_benchmark[eligible]), benchmark_MAE = benchmark_mae,
      mase_reason = reason))
  }))
  list(age = age, pooled = pooled)
}

.index_score_tables <- function(pairs, observations = NULL, windows = NULL) {
  if (!nrow(pairs)) {
    return(list(pairs = pairs, aggregate = data.frame(), scores = data.frame(),
                benchmark = data.frame(), age_pairs = data.frame(), age_benchmark = data.frame()))
  }
  aggregate <- benchmark <- age_benchmark <- data.frame()
  age_pairs <- pairs
  age_pairs$pred <- .forecast_index_mean(age_pairs)
  age_pairs <- age_pairs[.valid_aggregate_index(age_pairs), , drop = FALSE]
  age_pairs$baseline <- age_pairs$baseline_year <- age_pairs$baseline_gap <- NULL
  if (!is.null(observations)) {
    supports <- lapply(split(observations$age, observations$survey), function(x) sort(unique(x)))
    history <- .aggregate_indices(observations[!observations$is_proj, ], supports)
    aggregate <- .add_index_lag(.aggregate_indices(pairs, supports, TRUE), history)
    if (is.null(windows)) {
      windows <- .bind_rows(lapply(sort(unique(pairs$horizon)), function(h) {
        years <- pairs$year[pairs$horizon %in% h]
        data.frame(horizon = h, first_year = min(years), last_year = max(years))
      }))
    }
    benchmark <- .index_benchmarks(history, windows)
    age_history <- unique(observations[!observations$is_proj & is.finite(observations$obs) &
      observations$obs >= 0, intersect(c("year", "survey", "unit", "age", "obs"), names(observations)),
      drop = FALSE])
    age_pairs <- .add_index_lag(age_pairs, age_history)
    age_benchmark <- .index_benchmarks(age_history, windows)
  }
  tables <- list()
  for (h in c(0, sort(unique(pairs$horizon)))) {
    x <- if (h == 0) pairs else pairs[pairs$horizon == h, ]
    tables <- c(tables, lapply(split(x, interaction(x[c("survey", "age")], drop = TRUE)), function(z) {
      cbind(data.frame(level = "age", survey = as.character(z$survey[1]), age = z$age[1],
                       horizon = if (h == 0) NA_real_ else h, scale = "log"), .score_forecasts(z))
    }))
  }
  scores <- .bind_rows(tables)
  for (h in c(0, sort(unique(pairs$horizon)))) {
    x <- if (h == 0) pairs else pairs[pairs$horizon == h, ]
    s <- scores[scores$level == "age" & !is.na(scores$horizon), ]
    if (h != 0) s <- s[s$horizon == h, ]
    # Equal weights for ages within survey, surveys within horizon, then horizons.
    means <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
    survey <- if (nrow(s)) aggregate(s$MASE, s[c("survey", "horizon")], means) else data.frame()
    hs <- if (nrow(survey)) vapply(split(survey$x, survey$horizon), means, numeric(1)) else numeric()
    score <- .score_forecasts(x)
    score$MASE <- means(hs)
    score$mase_reason <- if (is.finite(score$MASE)) NA_character_ else "No eligible series"
    scores <- rbind(scores, cbind(data.frame(level = "overall", survey = NA_character_, age = NA_real_,
                                             horizon = if (h == 0) NA_real_ else h, scale = "log"), score))
  }
  age_scores <- .score_index_ages(age_pairs, age_benchmark)
  aggregate_scores <- .score_index_series(aggregate, benchmark, "aggregate")
  scores <- .bind_rows(c(list(scores, aggregate_scores), age_scores))
  list(pairs = pairs, aggregate = aggregate, scores = scores, benchmark = benchmark,
       age_pairs = age_pairs, age_benchmark = age_benchmark)
}

.occurrence_forecasts <- function(pairs) {
  if (!nrow(pairs) || is.null(pairs$p_zero)) return(data.frame())
  structural <- pairs$is_structural %in% TRUE
  if (!length(structural)) structural <- rep(FALSE, nrow(pairs))
  eligible <- .is_zero_family(pairs$family) & !structural &
    is.finite(pairs$obs) & pairs$obs >= 0 &
    is.finite(pairs$p_zero) & pairs$p_zero >= 0 & pairs$p_zero <= 1
  out <- pairs[eligible, , drop = FALSE]
  out$zero <- out$obs == 0
  out$brier <- (out$zero - out$p_zero)^2
  out
}

.occurrence_score_table <- function(pairs, series) {
  if (!nrow(pairs)) return(data.frame())
  if (!series %in% names(pairs)) pairs[[series]] <- "Fishery"
  score <- function(d, level, horizon) {
    data.frame(level = level, horizon = horizon,
      series = if (level == "overall") NA_character_ else as.character(d[[series]][1]),
      age = if (level == "age") d$age[1] else NA_real_,
      Brier = mean(d$brier), n = nrow(d), n_zero = sum(d$zero))
  }
  .bind_rows(lapply(c(NA_real_, sort(unique(pairs$horizon))), function(h) {
    d <- if (is.na(h)) pairs else pairs[pairs$horizon == h, , drop = FALSE]
    series_values <- d[[series]]
    groups <- split(d, series_values, drop = TRUE)
    .bind_rows(c(list(score(d, "overall", h)),
      lapply(groups, score, level = "series", horizon = h),
      lapply(split(d, interaction(series_values, d$age, drop = TRUE)), score,
        level = "age", horizon = h)))
  }))
}

.catch_compositions <- function(pairs, observations, ages) {
  if (!nrow(pairs)) return(list(pairs = data.frame(), mean_age = data.frame(), scores = data.frame()))
  groups <- intersect(c("model", "fold", "horizon", "year", "fleet"), names(pairs))
  proportions <- .bind_rows(lapply(split(pairs, interaction(pairs[groups], drop = TRUE)), function(d) {
    if (anyDuplicated(d$age) || !setequal(d$age, ages) ||
        any(!is.finite(d$obs) | d$obs < 0 | !is.finite(d$pred) | d$pred < 0) ||
        sum(d$obs) <= 0 || sum(d$pred) <= 0) return(NULL)
    d$obs <- d$obs / sum(d$obs); d$pred <- d$pred / sum(d$pred)
    d$unit <- "proportion"
    d
  }))
  if (!nrow(proportions)) return(list(pairs = proportions, mean_age = data.frame(), scores = data.frame()))
  history_groups <- c("year", intersect("fleet", names(observations)))
  history <- .bind_rows(lapply(split(observations[!observations$is_proj, ],
                                     interaction(observations[!observations$is_proj, history_groups, drop = FALSE], drop = TRUE)), function(d) {
                                       if (!setequal(d$age, ages) || anyDuplicated(d$age) || any(!is.finite(d$obs) | d$obs < 0) || sum(d$obs) <= 0) return(NULL)
                                       d$obs <- d$obs / sum(d$obs); d
                                     }))
  proportions <- .add_persistence(proportions, history, c("age", intersect("fleet", names(history))))
  means <- function(d, groups, prediction) .bind_rows(lapply(split(d, interaction(d[groups], drop = TRUE)), function(z) {
    x <- z[1, groups, drop = FALSE]; x$obs <- sum(z$age * z$obs)
    if (prediction) x$pred <- sum(z$age * z$pred)
    x
  }))
  mean_age <- means(proportions, groups, TRUE)
  mean_age$unit <- "years"
  mean_history <- if (nrow(history)) means(history, history_groups, FALSE) else data.frame()
  mean_age <- .add_persistence(mean_age, mean_history, intersect("fleet", names(mean_history)))
  scores <- list()
  for (h in c(0, sort(unique(proportions$horizon)))) {
    p <- if (h == 0) proportions else proportions[proportions$horizon == h, ]
    m <- if (h == 0) mean_age else mean_age[mean_age$horizon == h, ]
    scores <- c(scores, list(cbind(data.frame(metric = "composition", age = NA_real_, horizon = if (h == 0) NA_real_ else h), .score_forecasts(p, FALSE)),
                             cbind(data.frame(metric = "mean_age", age = NA_real_, horizon = if (h == 0) NA_real_ else h), .score_forecasts(m, FALSE))))
    scores <- c(scores, lapply(split(p, p$age), function(z) cbind(data.frame(metric = "proportion", age = z$age[1], horizon = if (h == 0) NA_real_ else h), .score_forecasts(z, FALSE))))
  }
  scores <- .bind_rows(scores)
  scores$scale <- ifelse(scores$metric == "mean_age", "years", "proportion")
  list(pairs = proportions, mean_age = mean_age, scores = scores)
}


#' Measure hindcast prediction error
#'
#' @description
#' Calculate the root mean squared error (RMSE) between held-out observations
#' and hindcast predictions (for example, a data frame from
#' `hindcasts$obs_pred$catch` or `hindcasts$obs_pred$index`).
#'
#' @param data A long-format data frame with columns (e.g., from `obs_pred` in
#'   [fit_hindcast()] output):
#'
#' - **year**: integer assessment year.
#' - **age**: integer model age.
#' - **obs**: numeric observed value for the given `year` × `age`.
#' - **pred**: numeric projected value for the given `year` × `age`.
#' - **fold**: integer or numeric label for the hindcast peel
#'   (typically the terminal year used in that run).
#' - **is_proj**: logical; `TRUE` for projection rows, `FALSE` otherwise.
#'
#' @param log Logical; if `TRUE` (default), compute RMSE on the log scale.
#'   Zeros in `obs`/`pred` are converted to `NA` before logging.
#'
#' @details
#' Matches projected rows (`is_proj == TRUE`) with available historical
#' observations by year and age, also using `type` and `survey` when present.
#' Include `type` when combining catch and index tables, and `survey` when
#' combining surveys. Conflicting observations for the same key cause an error.
#' Repeated copies of the same observation across folds count only once per
#' prediction. Each matched forecast receives equal weight.
#' With `log = FALSE`, the function scores `pred` as supplied. For lognormal
#' survey indices, pass `result$forecast_pairs$index` to score conditional
#' medians or `result$forecast_pairs$index_age` to score conditional arithmetic
#' means. The [fit_hindcast()] summary also matches cases across models and
#' gives each age equal weight.
#'
#' On the natural scale,
#' \deqn{\mathrm{RMSE}=\sqrt{\frac{1}{K}\sum_i(Y_i-\widetilde Y_i)^2}.}
#' With `log = TRUE`, both values are logged first. Log RMSE measures departures
#' on a relative scale and is often more useful when catch and survey units differ.
#' It still combines errors from different series and is not a likelihood score.
#' Zeros and missing pairs are omitted for log RMSE. Delta, Tweedie, Gamma
#' and generalized gamma fits use the positive conditional median for log RMSE
#' and the arithmetic mean for natural-scale RMSE. Natural-scale scores retain
#' genuine zeros.
#' Predictions beyond the available observations do not contribute.
#' All projection rows are eligible; use [fit_hindcast()] for one-year horizons
#' or subset the input to the desired forecast horizon.
#'
#' @return A single numeric RMSE. Returns `NaN` (a missing numeric value) if
#'   there are no non-missing matched forecast errors.
#'
#' @examples
#' \dontrun{
#' # Suppose `hindcasts <- fit_hindcast(fit, folds = 3)`
#' # Overall RMSE for the index series on the log scale
#' compute_hindcast_rmse(hindcasts$obs_pred$index, log = TRUE)
#'
#' # RMSE for catch on the natural scale
#' compute_hindcast_rmse(hindcasts$obs_pred$catch, log = FALSE)
#' }
#'
#' @export
compute_hindcast_rmse <- function(data, log = TRUE) {
  if (!"is_proj" %in% names(data) || "baseline" %in% names(data)) {
    if (!"baseline" %in% names(data)) data$baseline <- rep(NA_real_, nrow(data))
    return(.score_forecasts(data, log)$RMSE)
  }
  keys <- c("year", "age", intersect(c("model", "type", "survey", "fleet"), names(data)))
  predictions <- intersect(c("pred", "family", "log_pred_positive", "is_structural"), names(data))
  proj_d <- data[data$is_proj, c(keys, predictions), drop = FALSE]
  obs_d <- unique(data[!data$is_proj & !is.na(data$obs), c(keys, "obs"), drop = FALSE])
  if (anyDuplicated(obs_d[keys])) {
    cli::cli_abort("Hindcast scoring requires one observed value per year, age, and series. Separate distinct series with {.field type} or {.field survey}.")
  }
  d <- merge(obs_d, proj_d, by = keys)
  if (log) {
    d$obs[d$obs == 0] <- NA
    d$obs <- log(d$obs)
    d$pred <- .forecast_log_pred(d)
  }
  d$sq_error <- (d$obs - d$pred)^2
  sqrt(mean(d$sq_error, na.rm = TRUE))
}


#' Persistence-relative hindcast forecast error
#'
#' Compare forecasts with holding the last observation available at the forecast
#' origin constant. Values below one indicate smaller absolute errors than
#' persistence. This uses the evaluation-period convention of Carvalho et al.,
#' rather than a training-period scaling denominator.
#' The natural-scale survey scores in [fit_hindcast()] use the calendar-lag
#' benchmark from Kell et al. (2021) with their own set of observed index pairs.
#' @param data Matched forecast rows containing `obs`, `pred` and `baseline`.
#'   The baseline must use observations available at the forecast origin.
#' @param log Use log-scale errors (default); observations and baselines must
#'   then be positive. Use `FALSE` for proportions or mean modeled age.
#' @return A number, or `NA` when there are no valid pairs or persistence has
#'   zero error. See the score tables from [fit_hindcast()] for counts and reasons.
#' @details Numerator and denominator use the same forecast cases:
#'   \deqn{\mathrm{MASE}=\sum_i|z_i-\widehat z_i|/\sum_i|z_i-z_{0,i}|.}
#'   For multiple horizons the baseline remains fixed at the origin. This is
#'   an extension of the paper's one-year calculation. Log MASE uses the same
#'   predictions as log RMSE, including the positive conditional median for
#'   delta, Tweedie, Gamma and generalized gamma fits.
#' @references Carvalho et al. (2021). A cookbook for using model diagnostics in
#'   integrated stock assessments. Fisheries Research 240, 105959.
#'   \doi{10.1016/j.fishres.2021.105959}.
#' @examples
#' compute_hindcast_mase(data.frame(obs = c(2, 4), pred = c(2.1, 3.8),
#'                                 baseline = c(1, 2)))
#' @export
compute_hindcast_mase <- function(data, log = TRUE) {
  if (!all(c("obs", "pred", "baseline") %in% names(data))) {
    cli::cli_abort("MASE requires matched {.field obs}, {.field pred} and {.field baseline} columns.")
  }
  .score_forecasts(data, log)$MASE
}

