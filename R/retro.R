.retro_projection <- function(settings) {
  defaults <- eval(formals(fit_hindcast)$proj_settings)
  defaults["F_mult"] <- list(NULL)
  out <- .merge_settings(defaults, if (is.null(settings)) list() else settings, "proj_settings")
  if (out$n_proj < 1) cli::cli_abort("Hindcasts require n_proj of at least one.")
  if (!is.null(out$catch)) {
    if (!identical(out$catch, "observed")) {
      cli::cli_abort("Hindcasts support catch = 'observed' or one F_mult, not numeric catch targets. Ordinary projections retain numeric catch controls.")
    }
  } else {
    x <- out$F_mult
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) || x < 0) {
      cli::cli_abort("Hindcast F_mult must be one finite, non-negative multiplier, applied at every forecast horizon in each fold.")
    }
    out$F_mult <- unname(x)
  }
  out
}

# Resolve removals from raw biological ages before plus-group pooling.
.hindcast_controls <- function(fit, years, settings) {
  kind <- if (is.null(settings$catch)) "F_mult" else "catch"
  observed <- identical(settings$catch, "observed")
  out <- data.frame(year = years, horizon = seq_along(years), control = kind,
    target = if (observed) rep(NA_real_, length(years)) else rep(settings[[kind]], length(years)),
    target_source = if (observed) "observed catch-at-age x catch weight (stock fallback)" else if (kind == "catch") "supplied catch" else "F multiplier",
    target_unit = if (kind == "catch") .population_unit(fit$dat, "total_yield") else "multiplier", error = NA_character_)
  source <- fit$refit_args$data
  ages <- sort(unique(c(fit$dat$ages, fit$dat$plus_ages)))
  if (observed) for (i in seq_along(years)) {
    d <- source$catch[source$catch$year == years[i], ]
    fleets <- if ("fleet" %in% names(source$catch)) unique(as.character(source$catch$fleet)) else "Fishery"
    pieces <- lapply(fleets, function(f) {
      w <- .select_weights(source$weight[source$weight$year == years[i], ], "catch", f)
      c <- if ("fleet" %in% names(d)) d[d$fleet == f, ] else d
      counts <- c$obs[match(ages, c$age)]; weights <- w$obs[match(ages, w$age)]
      data.frame(counts, weights)
    })
    pieces <- do.call(rbind, pieces)
    counts <- pieces$counts; weights <- pieces$weights
    if (any(!is.finite(counts) | counts < 0) || any(!is.finite(weights) | weights < 0)) {
      out$error[i] <- "Observed catch biomass unavailable: incomplete catch-at-age or weights; supply complete inputs or use F_mult."
    } else out$target[i] <- sum(counts * weights)
  }
  out
}

.retro_fold <- function(fit, terminal, final_year, settings, start_from_fit, grad_tol) {
  reference <- terminal == final_year
  n_proj <- if (reference || is.null(settings)) 0 else min(settings$n_proj, final_year - terminal)
  diagnostic <- data.frame(fold = terminal, is_reference = reference,
    requested_n_proj = if (is.null(settings) || reference) 0 else settings$n_proj,
    available_n_proj = n_proj, n_mean = if (is.null(settings)) NA_real_ else settings$n_mean,
    is_converged = FALSE, n_scored_index = 0L, error = NA_character_,
    warnings = "", messages = "")
  controls <- data.frame()
  warnings <- messages <- character()
  result <- withCallingHandlers(tryCatch({
    projection <- NULL
    if (n_proj > 0) {
      controls <- .hindcast_controls(fit, terminal + seq_len(n_proj), settings)
      if (any(!is.na(controls$error))) cli::cli_abort(paste(unique(stats::na.omit(controls$error)), collapse = "; "))
      projection <- list(n_proj = n_proj, n_mean = settings$n_mean)
      projection[[controls$control[1]]] <- controls$target
    }
    r <- if (reference && !any(fit$dat$is_proj)) fit else update(fit,
      years = min(fit$dat$years[!fit$dat$is_proj]):terminal, ages = fit$dat$ages,
      proj_settings = projection, start_par = if (start_from_fit) fit else NULL, silent = TRUE)
    r$grad_tol <- grad_tol
    r$diagnostics <- check_tam(r, grad_tol = grad_tol)
    r$is_converged <- isTRUE(r$diagnostics$is_converged)
    diagnostic$is_converged <- r$is_converged
    if (!r$is_converged) diagnostic$error <- "Numerical convergence checks did not pass."
    if (n_proj && r$is_converged) {
      d <- r$obs_pred$index; d$fold <- terminal; d$horizon <- d$year - terminal
      p <- .forecast_pairs(d, fit$obs_pred$index)
      diagnostic$n_scored_index <- sum(.forecast_log_cases(p))
    }
    r
  }, error = function(e) { diagnostic$error <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      tryInvokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      tryInvokeRestart("muffleMessage")
    }
  )
  warnings <- unique(trimws(warnings))
  messages <- unique(trimws(messages))
  diagnostic$warnings <- paste(warnings, collapse = "\n")
  diagnostic$messages <- paste(messages, collapse = "\n")
  list(fit = result, diagnostic = diagnostic, controls = controls,
    warnings = warnings, messages = messages)
}

.retro_fold_locations <- function(diagnostics) {
  model <- factor(diagnostics$model, levels = unique(diagnostics$model))
  years <- split(diagnostics$fold, model)
  ranges <- vapply(years, function(x) {
    runs <- split(x, cumsum(c(TRUE, diff(x) != 1L)))
    paste(vapply(runs, function(y) {
      if (length(y) == 1L) as.character(y) else paste(range(y), collapse = "-")
    }, character(1)), collapse = ", ")
  }, character(1))
  paste(sprintf("%s (%s)", names(years), ranges), collapse = ", ")
}

# Report conditions after progress completes and keep the details for each fold.
.report_retro_conditions <- function(results, diagnostics) {
  for (kind in c("messages", "warnings")) {
    per_fold <- lapply(results, `[[`, kind)
    entries <- unique(unlist(per_fold, use.names = FALSE))
    lines <- vapply(entries[nzchar(entries)], function(entry) {
      affected <- vapply(per_fold, function(x) entry %in% x, logical(1))
      paste0(entry, " [", .retro_fold_locations(diagnostics[affected, ]), "]")
    }, character(1))
    heading <- if (kind == "messages") "Messages from retrospective folds." else
      "Warnings from retrospective folds."
    if (kind == "warnings" && any(!diagnostics$is_converged)) {
      heading <- "Some retrospective fits or projections failed."
      locations <- .retro_fold_locations(diagnostics[!diagnostics$is_converged, ])
      lines <- c(paste0("Excluded ", locations, " from scores."), lines)
    }
    if (!length(lines)) next
    bullets <- stats::setNames(sprintf("{lines[[%d]]}", seq_along(lines)),
      rep("*", length(lines)))
    report <- c(heading, bullets, "i" = "See fold_diagnostics for details by model and terminal year.")
    if (kind == "messages") cli::cli_inform(report) else cli::cli_warn(report)
  }
}

.retro_labels <- function(models, expressions) {
  labels <- names(models)
  if (is.null(labels)) labels <- rep("", length(models))
  empty <- is.na(labels) | !nzchar(labels)
  labels[empty] <- vapply(expressions[empty], function(x) paste(deparse(x), collapse = ""), character(1))
  if (anyDuplicated(labels)) cli::cli_abort("Supply distinct names for the fitted models, e.g. fit_retro(fit, alternative = fit2).")
  labels
}

.hindcast_survey_windows <- function(diagnostics) {
  peels <- diagnostics[!diagnostics$is_reference, , drop = FALSE]
  .bind_rows(lapply(seq_len(max(c(0L, peels$available_n_proj))), function(horizon) {
    targets <- peels$fold[peels$available_n_proj >= horizon] + horizon
    data.frame(horizon = horizon, first_year = min(targets), last_year = max(targets))
  }))
}

.hindcast_survey_scores <- function(pairs, fit, diagnostics) {
  scored <- .index_score_tables(pairs, fit$obs_pred$index,
    windows = .hindcast_survey_windows(diagnostics))
  # Identical age labels can describe different biological ages in the plus group.
  age_definition <- paste(paste(fit$dat$ages, collapse = ","),
    paste(fit$dat$plus_ages, collapse = ","), sep = "/")
  for (type in c("aggregate", "benchmark", "age_pairs", "age_benchmark")) {
    if (nrow(scored[[type]])) scored[[type]]$age_definition <- age_definition
  }
  scored
}

.hindcast_signature <- function(d) {
  # Appending scenario rows can promote integer years or ages to doubles.
  for (nm in names(d)) if (is.integer(d[[nm]])) d[[nm]] <- as.numeric(d[[nm]])
  if (nrow(d)) d <- d[do.call(order, d), , drop = FALSE]
  rownames(d) <- NULL
  d
}

.run_retros <- function(models, folds, start_from_fit, hindcast, proj_settings, grad_tol, progress, globals) {
  for (model in models) .require_tam_fit(model, arg = "fit")
  # Each fold makes its own forecast from the available historical data.
  models <- lapply(models, .historical_refit)
  for (flag in list(start_from_fit, hindcast, progress)) {
    if (!is.logical(flag) || length(flag) != 1 || is.na(flag)) cli::cli_abort("Retrospective flags must be single TRUE/FALSE values.")
  }
  if (!hindcast && !is.null(proj_settings)) cli::cli_abort("proj_settings apply only when hindcast = TRUE.")
  if (!is.null(grad_tol) && (!is.numeric(grad_tol) || length(grad_tol) != 1 || !is.finite(grad_tol) || grad_tol <= 0)) cli::cli_abort("grad_tol must be positive and finite.")
  settings <- if (hindcast) .retro_projection(proj_settings) else NULL
  jobs <- .bind_rows(lapply(seq_along(models), function(i) {
    fit <- models[[i]]; final <- .terminal_year(fit)
    first <- min(fit$dat$years[!fit$dat$is_proj])
    if (!is.numeric(folds) || length(folds) != 1 || !is.finite(folds) || folds != trunc(folds) || folds < 0 || folds > final - first - 1) {
      cli::cli_abort("folds must be a non-negative integer leaving at least two historical years in every fit.")
    }
    data.frame(model_index = i, fold = seq.int(final - folds, final), final = final)
  }))
  results <- progressr::with_progress({
    tick <- progressr::progressor(steps = nrow(jobs))
    furrr::future_map(seq_len(nrow(jobs)), function(i) {
      fit <- models[[jobs$model_index[i]]]
      tolerance <- if (!is.null(grad_tol)) grad_tol else fit$grad_tol
      result <- .retro_fold(fit, jobs$fold[i], jobs$final[i], settings, start_from_fit, tolerance)
      tick(); result
    }, .options = furrr::furrr_options(stdout = FALSE, seed = 1,
      packages = "tinyAM", globals = globals))
  }, enable = progress)
  out <- list(fits = list(), pop = list(), obs_pred = list(), fold_diagnostics = data.frame(),
    projection_controls = data.frame(), mohns_rho = data.frame(), scores = data.frame(),
    forecast_pairs = list(index = data.frame(), index_age = data.frame(), aggregate_index = data.frame(),
      catch = data.frame(), mean_age = data.frame()),
    hindcast = hindcast, proj_settings = settings, survey_benchmark = data.frame(),
    survey_age_benchmark = data.frame())
  stacks <- list(pop = list(), obs_pred = list()); signatures <- list()
  occurrence_pairs <- list(); occurrence_scores <- list(); occurrence_signatures <- list()
  for (i in seq_along(models)) {
    label <- names(models)[i]; fit <- models[[i]]
    attempt <- results[jobs$model_index == i]; terminals <- jobs$fold[jobs$model_index == i]
    diagnostics <- .bind_rows(lapply(attempt, `[[`, "diagnostic")); diagnostics$model <- label
    out$fold_diagnostics <- .bind_rows(list(out$fold_diagnostics, diagnostics))
    controls <- .bind_rows(lapply(seq_along(attempt), function(j) {
      d <- attempt[[j]]$controls
      if (nrow(d)) { d$model <- label; d$fold <- terminals[j] }; d
    }))
    out$projection_controls <- .bind_rows(list(out$projection_controls, controls))
    all_fits <- lapply(attempt, `[[`, "fit"); names(all_fits) <- terminals
    out$fits[[label]] <- all_fits
    retained <- all_fits[diagnostics$is_converged]
    tidy <- if (length(retained)) tidy_tam(model_list = retained, label = "fold", process_residuals = FALSE) else list(pop = list(), obs_pred = list())
    for (section in names(stacks)) for (metric in names(tidy[[section]])) {
      d <- tidy[[section]][[metric]]
      if (!nrow(d)) next
      d$fold <- as.numeric(as.character(d$fold)); d$model <- label
      d$horizon <- ifelse(d$is_proj, d$year - d$fold, 0)
      stacks[[section]][[metric]] <- c(stacks[[section]][[metric]], list(d))
    }
    for (metric in names(tidy$pop)) {
      d <- tidy$pop[[metric]]
      if (!nrow(d)) next
      d$fold <- as.numeric(as.character(d$fold))
      groups <- if ("age" %in% names(d)) split(d, d$age) else list(d)
      rows <- lapply(groups, function(x) data.frame(model = label, metric = metric,
        age = if ("age" %in% names(x)) x$age[1] else NA_real_,
        rho = if (as.character(.terminal_year(fit)) %in% names(retained)) compute_mohns_rho(x) else NA_real_))
      out$mohns_rho <- .bind_rows(c(list(out$mohns_rho), rows))
    }
    pairs <- lapply(out$forecast_pairs, function(x) data.frame())
    benchmarks <- list(survey_benchmark = data.frame(), survey_age_benchmark = data.frame())
    if (hindcast && length(retained)) for (type in c("index", "catch")) {
      p <- tidy$obs_pred[[type]]
      if (is.null(p) || !nrow(p)) next
      p$fold <- as.numeric(as.character(p$fold)); p$horizon <- ifelse(p$is_proj, p$year - p$fold, 0)
      matched <- .forecast_pairs(p, fit$obs_pred[[type]])
      occurrence <- .occurrence_forecasts(matched)
      if (nrow(occurrence)) {
        s <- .occurrence_score_table(occurrence, if (type == "index") "survey" else "fleet")
        s$type <- occurrence$type <- type
        s$model <- occurrence$model <- label
        occurrence_scores <- c(occurrence_scores, list(s))
        occurrence_pairs <- c(occurrence_pairs, list(occurrence))
        fields <- intersect(c("fold", "horizon", "year", "age", "survey", "fleet", "obs", "unit"), names(occurrence))
        occurrence_signatures[[label]][[type]] <- .hindcast_signature(occurrence[fields])
      }
      if (type == "index") {
        scored <- .hindcast_survey_scores(matched, fit, diagnostics)
        pairs$index_age <- scored$age_pairs
        pairs$aggregate_index <- scored$aggregate
        benchmarks$survey_benchmark <- scored$benchmark
        benchmarks$survey_age_benchmark <- scored$age_benchmark
      } else {
        scored <- .catch_compositions(matched, fit$obs_pred$catch, fit$dat$ages)
        pairs$mean_age <- scored$mean_age
      }
      pairs[[type]] <- scored$pairs
      s <- scored$scores
      if (nrow(s)) { s$type <- type; s$model <- label; out$scores <- .bind_rows(list(out$scores, s)) }
    }
    for (type in names(pairs)) {
      d <- pairs[[type]]
      if (nrow(d)) d$model <- label
      out$forecast_pairs[[type]] <- .bind_rows(list(out$forecast_pairs[[type]], d))
    }
    for (kind in names(benchmarks)) {
      d <- benchmarks[[kind]]
      if (nrow(d)) {
        d$model <- label
        benchmarks[[kind]] <- d
        out[[kind]] <- .bind_rows(list(out[[kind]], d))
      }
    }
    evaluations <- c(pairs, benchmarks)
    signatures[[label]] <- Map(function(d, type) {
      if (!nrow(d)) return(data.frame())
      valid <- switch(type,
        index = .forecast_log_cases(d),
        survey_benchmark = rep(TRUE, nrow(d)),
        survey_age_benchmark = rep(TRUE, nrow(d)),
        is.finite(d$obs) & is.finite(d$pred))
      fields <- intersect(c("fold", "horizon", "year", "age", "survey", "fleet",
        "obs", "baseline", "baseline_year", "unit", "age_definition"), names(d))
      .hindcast_signature(d[valid, fields, drop = FALSE])
    }, evaluations, names(evaluations))
  }
  for (section in names(stacks)) out[[section]] <- lapply(stacks[[section]], .bind_rows)
  out$comparable <- length(models) == 1 || all(vapply(signatures[-1], identical, logical(1), signatures[[1]]))
  if (length(occurrence_pairs)) {
    out$forecast_pairs$occurrence <- .bind_rows(occurrence_pairs)
    out$occurrence_scores <- .bind_rows(occurrence_scores)
    per_model <- occurrence_signatures[names(models)]
    out$occurrence_comparable <- all(vapply(per_model[-1L], identical, logical(1), per_model[[1L]]))
    if (!out$occurrence_comparable) {
      cli::cli_inform("Models differ in which zero occurrence cases can be scored. Compare Brier scores only for matching cases.")
    }
  }
  .report_retro_conditions(results, out$fold_diagnostics)
  if (hindcast && !out$comparable) {
    cli::cli_warn("Detailed scores are not directly comparable across models. Use the printed summary to compare matching forecast cases.")
  }
  class(out) <- c("tam_retro", "list"); out
}

.shared_survey_cases <- function(rows, models, keys) {
  if (!nrow(rows) || length(models) == 1L) return(rows)
  keys <- intersect(keys, names(rows))
  signatures <- lapply(models, function(model) {
    unique(rows[rows$model == model, keys, drop = FALSE])
  })
  shared <- Reduce(function(a, b) merge(a, b, by = keys, sort = FALSE), signatures)
  merge(rows, shared, by = keys, sort = FALSE)
}

.saved_hindcast_survey_ages <- function(x) {
  all_pairs <- x$forecast_pairs$index
  if (!NROW(all_pairs)) return(list(pairs = data.frame(), benchmark = data.frame()))
  scores <- lapply(names(x$fits), function(model) {
    diagnostic <- x$fold_diagnostics[x$fold_diagnostics$model == model, , drop = FALSE]
    reference <- diagnostic$fold[diagnostic$is_reference]
    if (length(reference) != 1L) return(NULL)
    fit <- x$fits[[model]][[as.character(reference)]]
    if (!inherits(fit, "tam_fit")) return(NULL)
    pairs <- all_pairs[all_pairs$model == model, , drop = FALSE]
    scored <- .hindcast_survey_scores(pairs, fit, diagnostic)
    if (nrow(scored$age_benchmark)) scored$age_benchmark$model <- model
    scored
  })
  list(pairs = .bind_rows(lapply(scores, `[[`, "age_pairs")),
       benchmark = .bind_rows(lapply(scores, `[[`, "age_benchmark")))
}

.retro_rho_table <- function(pop, models, common, references) {
  table <- data.frame(model = models)
  for (metric in c("ssb", "recruitment", "F_bar")) {
    d <- pop[[metric]]
    table[[paste0("rho_", metric)]] <- vapply(models, function(model) {
      ref <- references$fold[references$model == model]
      if (!length(ref) || !length(common) || !NROW(d)) return(NA_real_)
      historical <- d[d$model == model & d$fold %in% c(common, ref) & !d$is_proj, ]
      if (!all(c(common, ref) %in% historical$fold)) return(NA_real_)
      compute_mohns_rho(historical)
    }, numeric(1))
  }
  table
}

.retro_summary <- function(x) {
  models <- names(x$fits)
  diagnostics <- x$fold_diagnostics
  peels <- diagnostics[!diagnostics$is_reference, , drop = FALSE]
  attempted <- lapply(models, function(model) peels$fold[peels$model == model])
  passed <- lapply(models, function(model) {
    peels$fold[peels$model == model & peels$is_converged %in% TRUE]
  })
  common <- Reduce(intersect, passed)
  references <- diagnostics[diagnostics$is_reference & diagnostics$is_converged %in% TRUE, ]
  rho <- .retro_rho_table(x$pop, models, common, references)
  table <- rho
  scored_peels <- 0L
  pairs <- data.frame()
  age_scores <- data.frame()
  if (x$hindcast) {
    ages <- if (is.null(x$survey_age_benchmark)) .saved_hindcast_survey_ages(x) else
      list(pairs = x$forecast_pairs$index_age, benchmark = x$survey_age_benchmark)
    pairs <- ages$pairs[ages$pairs$fold %in% common, , drop = FALSE]
    keys <- c("horizon", "year", "survey", "age", "unit", "obs", "age_definition")
    pairs <- .shared_survey_cases(pairs, models, c("fold", keys))
    scored_peels <- length(unique(pairs$fold))
    benchmark <- .shared_survey_cases(ages$benchmark, models, c(keys, "baseline_year", "baseline"))
    scored <- .score_index_ages(pairs, benchmark)
    age_scores <- scored$age
    scores <- scored$pooled
    if (nrow(scores)) {
      if (is.null(scores$unit)) scores$unit <- NA_character_
      table <- scores[order(match(scores$model, models), scores$survey, scores$horizon),
        c("model", "survey", "horizon", "unit", "RMSE", "MASE", "n", "n_benchmark")]
    } else {
      table <- data.frame(model = models)
      table$survey <- NA_character_
      table$horizon <- NA_integer_
      table$unit <- NA_character_
      table$RMSE <- NA_real_
      table$MASE <- NA_real_
      table$n <- 0L
      table$n_benchmark <- 0L
    }
  }
  table$scored_folds <- if (!nrow(pairs)) scored_peels else vapply(seq_len(nrow(table)), function(i) {
    same_unit <- if (is.null(pairs$unit)) rep(TRUE, nrow(pairs)) else pairs$unit %in% table$unit[i]
    length(unique(pairs$fold[same_unit & pairs$model == table$model[i] &
      pairs$survey == table$survey[i] & pairs$horizon == table$horizon[i]]))
  }, integer(1))
  table$failed_folds <- vapply(table$model, function(model) {
    sum(diagnostics$model == model & !diagnostics$is_converged)
  }, integer(1))
  list(table = table, rho = rho, requested_peels = max(lengths(attempted)),
       common_peels = length(common), scored_peels = scored_peels,
       pairs = pairs, age_scores = age_scores)
}

#' Retrospective fits and observation hindcasts
#'
#' Refit models after removing recent years, a procedure called peeling.
#' Hindcasts also predict observations excluded from each fit. By default,
#' these forecasts are conditional on observed removals.
#' @param fit,... One or more `tam_fit` objects. Name additional models for distinct
#'   labels. All other controls must be named.
#' @param folds Number of peels, leaving at least two historical years per fit.
#' @param start_from_fit By default, each peel starts from the matching
#'   parameter estimates in the supplied fit. tinyAM refits the model using
#'   the retained years. To check sensitivity to starting values, set this
#'   to `FALSE` to start each peel from the model's defaults.
#' @param hindcast Project peeled fits? Defaults to `FALSE` for `fit_retro()`
#'   and `TRUE` for `fit_hindcast()`.
#' @param proj_settings Hindcast settings: `n_proj` (default 1), `n_mean` (default 1),
#'   and either `catch = "observed"` (default) or one non-negative `F_mult`.
#'   Partial lists inherit these defaults; supplying `F_mult` clears `catch`.
#'   Numeric catch targets and control vectors are not accepted in hindcasts.
#'   Forecasts are shortened to available validation years. Ordinary
#'   retrospectives reject projection settings. `NULL` uses hindcast defaults
#'   when `hindcast = TRUE`. [prepare_tam()] also supports fleet-specific
#'   controls for ordinary projections. Hindcasts use a shared control.
#' @param grad_tol Numerical check tolerance; defaults to each fit's stored value.
#' @param progress Show progress using progressr?
#' @param globals Global names passed to furrr workers. Configure your own future plan.
#' @details Only observed years determine folds. Historical references have no
#'   forecasts. Each fold fits catch numbers at age and survey indices in its
#'   training years. The refits exclude rows marked `is_proj = TRUE` in
#'   the original input. Forecast biology uses training years and `n_mean`.
#'
#' **Forecast assumptions.** The hindcast default `catch = "observed"` conditions
#' each forecast on total catch biomass in the held-out year. tinyAM calculates
#' it from complete catch numbers at age and catch weights across all fleets,
#' using stock weights if catch weights are absent. Forecast stock and catch
#' weights are averaged separately by type and fleet using training years only.
#' The forecast scales the terminal fishing mortality pattern to meet the biomass
#' target. Agreement with the imposed catch biomass does not measure forecast skill.
#' Missing catch or weight coverage fails that fold.
#' An alternative is `proj_settings = list(F_mult = 1)`, retaining the F-at-age
#' estimated at each fold's terminal year. Any scalar multiplier applies to
#' that terminal profile at every available horizon, rather than compounding
#' annually. Controls therefore follow each fold's shifting calendar window.
#' Use `F_mult` if catch counts were supplied only for a pooled plus group
#' and separate weights for its constituent ages are retained. The pooled
#' counts alone cannot recover observed catch biomass for those ages.
#'
#' **Printed summary.** The summary uses peels with the same terminal year that
#' pass numerical checks for every model. Both summaries show Mohn's rho
#' for spawning stock biomass, recruitment and average fishing mortality.
#' Rho uses historical estimates and each model's unpeeled reference.
#' It uses all common successful peels, even when survey forecasts are unavailable.
#'
#' Hindcast summaries compare survey indices at age on the original scale for
#' each survey and forecast horizon. Match by peel, survey, year, age, units
#' and observed value, using the same modeled ages and plus-group definition.
#' Include sampled zeros. Missing observations at other ages do not exclude
#' a valid observation. The summary scores the arithmetic mean of the survey
#' observation given the projected population states and fitted parameters.
#' For lognormal indices, this is the predicted median times
#' \eqn{\exp(\sigma^2/2)}, where \eqn{\sigma} is the observation SD on the
#' log scale. This conversion does not average over uncertainty in the
#' population states or parameters.
#'
#' Calculate mean squared error within each age. The pooled root mean squared
#' error (RMSE) is the square root of the mean of those errors across ages.
#' Mean absolute scaled error (MASE) uses the exact calendar lag of
#' Kell et al. (2021, Eq. 5, \doi{10.1093/icesjms/fsab104}). For age
#' \eqn{a} at horizon \eqn{h}, compare the mean absolute forecast error
#' \eqn{E_a = \mathrm{mean}_{t\in\mathcal{F}_a}|I_{a,t}-\widehat{I}_{a,t|t-h}|}
#' with persistence error
#' \eqn{B_a = \mathrm{mean}_{t\in\mathcal{B}_a}|I_{a,t}-I_{a,t-h}|}.
#' The pooled score is \eqn{\sum_a E_a/\sum_a B_a}, using ages with both errors
#' available. Taking absolute errors within ages keeps overestimates and
#' underestimates at different ages from cancelling.
#' The forecast set \eqn{\mathcal{F}_a} contains matching successful forecasts.
#' The benchmark set \eqn{\mathcal{B}_a} starts \eqn{h} years before the
#' first requested target year and ends at the last target year. It uses
#' observed pairs at the same age and in the same units across models.
#' Skip a benchmark pair if either observation is missing.
#' MASE below one indicates lower average error than the persistence benchmark.
#' MASE is unavailable if the benchmark is empty or its summed error is zero.
#'
#' In the printed table, `n` counts forecast age-year cases and `n_benchmark`
#' counts observed age-year pairs in the benchmark. `scored_folds` counts peels
#' contributing forecasts. `failed_folds` counts failed attempts, including a failed reference.
#' The summary warns when fewer than half of the requested peels can be
#' compared across models. Inspect `fold_diagnostics` for failed peels.
#'
#' The detailed `scores` and `mohns_rho` tables use each model's own eligible
#' peels. For original-scale survey scores (`scale = "natural"`), select
#' `level = "age"`, `"pooled_age"` or `"aggregate"`. The aggregate score compares
#' survey totals summed across ages. A missing age makes that year's total
#' unavailable. Log-scale scores use positive observations. The log-scale
#' persistence baseline carries forward the last positive observation at each
#' age. The overall log-scale MASE averages ages within survey, surveys within
#' horizon and then horizons. For Gamma, generalized gamma, delta and Tweedie
#' fits, these log scores use the conditional median of positive observations.
#'
#' Quotas can constrain catch biomass, while the ages caught depend on cohort
#' abundance and fishing selectivity. Composition scores assess how well
#' projected cohorts and the assumed fishing pattern reproduce the age mix.
#' The scores compare proportions derived from observed and predicted catch
#' numbers at age within each fleet. Both the observed and predicted catch must
#' cover all modeled ages and have a positive total. The scores retain zeros at
#' individual ages and also assess mean age, using the lower bound for the plus group.
#' Overlapping forecasts are distinct origin/horizon cases from the same data
#' history.
#'
#' For delta and Tweedie models, `occurrence_scores` reports the mean squared
#' error of predicted zero probabilities (Brier score), with numbers of scored
#' observations and zeros. This score includes observed zeros and positives at
#' eligible ages. It excludes missing and known structural-zero rows. Survey
#' and catch scores are separate. Catch occurrence predictions with
#' `catch = "observed"` are conditional on the observed total removal.
#'
#' Failed numerical fits remain in `fits`. Stacked results and scores use
#' successful fits.
#'
#' @section Parallel execution:
#' Set the execution plan before calling either function, for example
#' `future::plan(future::multisession, workers = 4)`. Without a parallel plan,
#' folds run sequentially. Neither function changes your plan or worker count.
#' Use `future::plan(future::sequential)` afterwards to shut down the workers.
#' Messages and warnings from folds appear once per distinct message after
#' progress finishes. The summary identifies the affected models and terminal
#' years. See `fold_diagnostics` for messages, warnings and errors for each fold.
#' @return A `tam_retro` list with `fits` nested by model and terminal year;
#'   stacked `pop` and `obs_pred` with model, fold and horizon (zero historically);
#'   `mohns_rho`; detailed `scores`; `forecast_pairs`; `fold_diagnostics`;
#'   and resolved `projection_controls`. For lognormal indices, `pred` holds
#'   conditional medians in `forecast_pairs$index` and conditional arithmetic
#'   means in `forecast_pairs$index_age`. Observed lag pairs are in
#'   `survey_age_benchmark`. Survey totals are in `forecast_pairs$aggregate_index`
#'   and `survey_benchmark`. Failed references make rho unavailable.
#'   When there are eligible forecasts from delta or Tweedie models, also returns
#'   `occurrence_scores`, `occurrence_comparable` and
#'   `forecast_pairs$occurrence` with the individual cases.
#'   All-failed runs still return diagnostics.
#' @examples
#' \dontrun{
#' future::plan(future::multisession, workers = 4)
#' retro <- fit_retro(fit, alternative = other_fit, folds = 5)
#' hind <- fit_hindcast(fit, folds = 10,
#'   proj_settings = list(n_proj = 3, n_mean = 3, catch = "observed"))
#' print(hind)
#' hind$scores
#' vis_tam(hind)
#' vis_tam(retro, model = names(retro$fits)[1])
#' future::plan(future::sequential)
#' }
#' @seealso [fit_tam()], [compute_mohns_rho()], [compute_hindcast_mase()], [compute_hindcast_rmse()]
#' @importFrom future plan multisession
#' @importFrom furrr future_map furrr_options
#' @importFrom progressr with_progress progressor
#' @importFrom stats update
#' @export
fit_retro <- function(fit, ..., folds = 2, start_from_fit = TRUE, hindcast = FALSE,
                      proj_settings = NULL, grad_tol = NULL, progress = TRUE, globals = NULL) {
  models <- list(fit, ...)
  names(models) <- .retro_labels(models, as.list(substitute(list(fit, ...)))[-1])
  .run_retros(models, folds, start_from_fit, hindcast, proj_settings, grad_tol, progress, globals)
}

#' @rdname fit_retro
#' @export
fit_hindcast <- function(fit, ..., folds = 2, start_from_fit = TRUE, hindcast = TRUE,
                         proj_settings = list(n_proj = 1, n_mean = 1, catch = "observed"),
                         grad_tol = NULL, progress = TRUE, globals = NULL) {
  if (identical(hindcast, FALSE) && missing(proj_settings)) proj_settings <- NULL
  models <- list(fit, ...)
  names(models) <- .retro_labels(models, as.list(substitute(list(fit, ...)))[-1])
  .run_retros(models, folds, start_from_fit, hindcast, proj_settings, grad_tol, progress, globals)
}

#' @rdname fit_retro
#' @param x A `tam_retro` object.
#' @export
print.tam_retro <- function(x, ...) {
  summary <- .retro_summary(x)
  cli::cli_h1("Retrospectives")
  if (x$hindcast) {
    print(summary$rho, row.names = FALSE, digits = 4)
    cli::cli_h1("Survey index forecast skill")
  }
  print(summary$table, row.names = FALSE, digits = 4)
  requested <- summary$requested_peels
  common <- summary$common_peels
  scored <- summary$scored_peels
  multiple <- length(x$fits) > 1L
  if (multiple) cli::cli_inform("All models passed in {common} of {requested} requested peel{?s}.")
  if (x$hindcast) {
    if (scored) {
      cli::cli_inform("Scores use matching survey observations at age from {scored} peel{?s}.")
    } else {
      cli::cli_inform("No matching survey forecasts at age are available. See {.field scores} for the detailed results.")
    }
  }
  comparable <- if (x$hindcast) scored else common
  if (multiple && 2L * comparable < requested) {
    cli::cli_warn(c(
      "Fewer than 50% of requested peels could be compared ({comparable} of {requested}).",
      "i" = if (x$hindcast) "A comparable peel has a successful fit and a matching survey forecast case for every model." else
        "A comparable peel has a successful fit for every model.",
      "i" = "See {.field fold_diagnostics} for model and peel details."
    ))
  }
  invisible(x)
}
