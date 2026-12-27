.assessment_translation <- function(assessment_id, tier = NULL, required = TRUE) {
  entries <- tinyAM::list_translations(tier)
  entries <- entries[entries$assessment_id == assessment_id, , drop = FALSE]
  if (nrow(entries) != 1L) {
    if (!required && !nrow(entries)) return(NULL)
    cli::cli_abort("No unique {if (is.null(tier)) '' else tier} translation is registered for {.val {assessment_id}}.")
  }
  entries
}

.assessment_results <- function(tier = "curated") {
  tier <- match.arg(tier, c("curated", "preliminary"))
  file.path(if (exists(".assessment_root", inherits = TRUE)) .assessment_root else
    file.path("analysis", "comp_assessments"), "results", tier)
}

.assessment_cache_key <- function(database = NULL) {
  if (is.null(database)) return(.saio_release_source()$key)
  key <- if (is.null(database$database_key)) database$commit else database$database_key
  if (!is.character(key) || length(key) != 1L || is.na(key) ||
      !grepl("^[[:xdigit:]]{40}$", key)) {
    cli::cli_abort("A cache requires a recorded SAIO source key. Read the source database first.")
  }
  key
}

.assessment_cache <- function(assessment_id, tier = NULL, database = NULL) {
  if (is.null(tier)) tier <- .assessment_translation(assessment_id)$tier[[1]]
  file.path(.assessment_cache_root(tier, database), assessment_id)
}

.assessment_cache_root <- function(tier = "curated", database = NULL) {
  file.path(.assessment_results(tier), "cache", .assessment_cache_key(database))
}

.assessment_cached_fit <- function(assessment_id, tier = NULL, database = NULL) {
  file <- file.path(.assessment_cache(assessment_id, tier, database), "fit.rds")
  if (!file.exists(file)) return(NULL)
  fit <- readRDS(file)
  if (!identical(fit$assessment_provenance$database_key, .assessment_cache_key(database))) {
    cli::cli_abort("Cached fit {.file {file}} lacks matching source provenance; regenerate it from the selected data revision.")
  }
  fit
}

.assessment_result_key <- function(result) {
  key <- result$diagnostics$database_key
  if (is.null(key)) key <- result$diagnostics$database_revision
  if (is.null(key)) return(.assessment_cache_key(result$source))
  .assessment_cache_key(list(database_key = key))
}

.assessment_cached_runs <- function(tier = "curated", database = NULL) {
  file <- file.path(.assessment_cache_root(tier, database), "assessment_runs.rds")
  if (!file.exists(file)) return(NULL)
  runs <- readRDS(file)
  if (length(runs) && any(vapply(runs, .assessment_result_key, character(1)) != .assessment_cache_key(database))) {
    cli::cli_abort("Cached assessment runs do not match the selected SAIO revision; retain them as historical results and run the current batch separately.")
  }
  runs
}

.assessment_check_results_revision <- function(folder, database = NULL) {
  file <- file.path(folder, "fit_diagnostics.csv")
  if (!file.exists(file)) cli::cli_abort("Run the selected assessment batch before plotting; its source-revision diagnostics are unavailable.")
  diagnostics <- readr::read_csv(file, show_col_types = FALSE)
  keys <- if ("database_key" %in% names(diagnostics)) diagnostics$database_key else diagnostics$database_revision
  # The five tables for these 41 curated cases were byte-identical at publication.
  # Allow this batch for overview plots only. Keep the original keys for fit lookup.
  if (identical(folder, .assessment_results("curated")) && nrow(diagnostics) == 41L &&
      identical(unique(diagnostics$translation_tier), "curated") &&
      identical(unique(diagnostics$tinyAM_revision), "7a7d838da5a35169a28329a2382b9dca45be2f6e") &&
      identical(unique(keys), "38de444195f685e416ff4afd8f5a053723ec235c") &&
      identical(.assessment_cache_key(database), "10063e04ce46ddb1c2a0f902549fd5f87af60d0b")) {
    return(diagnostics)
  }
  if (!length(keys) || anyNA(keys) || any(keys != .assessment_cache_key(database))) {
    cli::cli_abort("These result tables use another or unknown SAIO revision. Regenerate the selected batch before plotting current results, or explicitly select its historical revision.")
  }
  diagnostics
}

# Use the same checked stock set for the heatmap, trends and manuscript tables.
.assessment_overview <- function(tier, database) {
  folder <- .assessment_results(tier)
  checks <- .assessment_check_results_revision(folder, database)
  if (!all(checks$translation_tier %in% tier)) {
    cli::cli_abort("The saved diagnostics do not match the selected translation tier.")
  }
  registry <- tinyAM::list_translations(tier)
  ids <- if (tier == "curated") .manuscript_stocks()$assessment_id else registry$assessment_id
  metrics <- c("ssb", "recruitment", "abundance", "F_bar")
  estimates <- readr::read_csv(file.path(folder, "comparison_summary.csv"), show_col_types = FALSE)
  estimates <- estimates[estimates$metric %in% metrics, ]
  series <- readr::read_csv(file.path(folder, "population_timeseries.csv"), show_col_types = FALSE)
  if (tier == "preliminary") {
    estimates <- estimates[estimates$assessment_id %in% ids, ]
    series <- series[series$assessment_id %in% estimates$assessment_id, ]
  } else {
    # The December 2026 audit included three reviewed refits with unchanged package code.
    archived <- ifelse(checks$assessment_id == "nafo_cod_3m_2026",
                       "6412a0338ea71793c3501d0281c8f25f3c744f4f",
                       "409962b3b1b3c591c73f0388ed5fbe0820e31938")
    revised <- c("dfo_american_plaice_4t_2016", "afsc_yellowfin_sole_ebs_2024")
    archived[checks$assessment_id %in% revised] <- "8b0f1f80486f3e6d775c3da3a7ee6d27c3fdd6e7"
    if (anyNA(checks$tinyAM_revision) || (length(unique(checks$tinyAM_revision)) != 1L &&
        !identical(checks$tinyAM_revision, archived))) {
      cli::cli_abort("Use one tinyAM revision for the curated comparison.")
    }
    blocked <- intersect(ids, registry$assessment_id[registry$blocked])
    if (!setequal(ids, checks$assessment_id) || anyDuplicated(checks$assessment_id) ||
        !setequal(checks$assessment_id[checks$status == "translation_failed"], blocked) ||
        !all(checks$status %in% c("translation_failed", "not_converged", "timed_out", "converged"))) {
      cli::cli_abort("Review the fit diagnostics and run the complete curated batch before updating the comparison.")
    }
    passed <- checks$assessment_id[checks$status == "converged"]
    if (!length(passed) || !setequal(estimates$assessment_id, passed) ||
        anyDuplicated(estimates[c("assessment_id", "metric")]) ||
        nrow(estimates) != length(passed) * length(metrics)) {
      cli::cli_abort("Each converged assessment needs one comparison for each of the four population metrics.")
    }
    # Check the trends before any script replaces a manuscript table or figure.
    paired <- series |>
      dplyr::filter(is.finite(source), is.finite(tinyAM)) |>
      dplyr::summarise(n = dplyr::n(), terminal_year = max(year),
        mean_absolute_difference = mean(abs(tinyAM - source)),
        .by = c(assessment_id, metric, comparison_status, unit)) |>
      dplyr::arrange(assessment_id, metric)
    expected <- estimates[estimates$n > 0, names(paired)] |>
      dplyr::arrange(assessment_id, metric)
    if (anyDuplicated(series[c("assessment_id", "metric", "year")]) ||
        !isTRUE(all.equal(paired, expected, check.attributes = FALSE))) {
      cli::cli_abort("The annual comparisons do not match the curated summary. Rebuild both from the same batch.")
    }
  }
  list(checks = checks, estimates = estimates, series = series, metrics = metrics,
       figure_dir = file.path(if (tier == "curated") dirname(folder) else folder, "figures"))
}

.assessment_diagnostics <- function(assessment_id, database, status,
                                    fit = NULL, elapsed = NA_real_, reason = "") {
  opt <- if (is.list(fit$opt)) fit$opt else NULL
  sdrep_ok <- is.list(fit$sdrep) && !inherits(fit$sdrep, "try-error")
  if (!is.null(fit) && is.null(opt)) {
    status <- "fit_failed"
    reason <- paste("Optimizer did not return a result:", paste(as.character(fit$opt), collapse = " "))
  }
  checks <- if (inherits(fit, "tam_fit")) tinyAM::check_tam(fit) else NULL
  attempts <- attr(fit, "initialization_attempts")
  if (!is.null(attempts)) {
    reason <- paste(c(reason, paste0(attempts$initialization, ": ",
      ifelse(attempts$is_converged, "converged", "failed numerical checks"),
      "; gradient=", signif(attempts$max_abs_gradient, 3),
      "; ", attempts$notes)), collapse = " | ")
  }
  data.frame(
    assessment_id = assessment_id,
    database_revision = if (length(database$commit)) database$commit[[1]] else NA_character_,
    database_source = if (length(database$database_source)) database$database_source[[1]] else NA_character_,
    database_ref = if (length(database$database_ref)) database$database_ref[[1]] else NA_character_,
    database_selection = if (length(database$database_selection)) database$database_selection[[1]] else NA_character_,
    database_key = if (length(database$database_key)) database$database_key[[1]] else
      if (length(database$commit)) database$commit[[1]] else NA_character_,
    tinyAM_revision = .database_head("."),
    translation_tier = if (length(database$translation_tier)) database$translation_tier[[1]] else NA_character_,
    status = status,
    is_converged = if (is.null(checks)) NA else checks$is_converged,
    optimizer_code = if (is.null(opt)) NA_integer_ else opt$convergence,
    optimizer_message = if (is.null(opt) || is.null(opt$message)) "" else opt$message,
    objective = if (is.null(opt)) NA_real_ else opt$objective,
    max_abs_gradient = if (is.null(checks)) NA_real_ else checks$max_gradient,
    raw_max_abs_gradient = if (is.null(checks)) NA_real_ else checks$raw_max_gradient,
    sdreport_success = if (is.null(fit)) NA else sdrep_ok,
    positive_definite_hessian = if (is.null(fit)) NA else sdrep_ok && isTRUE(fit$sdrep$pdHess),
    n_fixed_effects = if (is.null(opt)) NA_integer_ else length(opt$par),
    n_random_effects = if (is.null(fit)) NA_integer_ else length(fit$obj$env$random),
    elapsed_seconds = elapsed,
    reason = reason,
    stringsAsFactors = FALSE
  )
}

# Rebuild complete-run tables without fitting or changing comparison eligibility.
.assessment_result_tables <- function(runs, save_results = FALSE, tier = "curated") {
  tiers <- unique(vapply(runs, function(x) {
    if (is.null(x$translation_tier)) tier else x$translation_tier
  }, character(1)))
  if (save_results && any(tiers != tier)) cli::cli_abort("Cannot save mixed translation tiers into one result set.")
  if (save_results && length(unique(vapply(runs, .assessment_result_key, character(1)))) > 1L) {
    cli::cli_abort("Cannot save mixed SAIO revisions into one current result set; keep historical batches separate.")
  }
  diagnostics <- if (length(runs)) {
    do.call(rbind, lapply(runs, `[[`, "diagnostics"))
  } else {
    data.frame()
  }
  summaries <- Filter(
    function(x) is.data.frame(x) && nrow(x),
    lapply(runs, `[[`, "summary")
  )
  comparison_summary <- if (length(summaries)) {
    do.call(rbind, summaries)
  } else {
    data.frame(
      assessment_id = character(), metric = character(), unit = character(),
      comparison_status = character(), definition = character(), reason = character(),
      figure_derived = logical(), n = integer(), mean_absolute_difference = numeric(),
      mean_absolute_percent_difference = numeric(),
      median_absolute_percent_difference = numeric(),
      terminal_year = integer(), terminal_mean_percent_difference = numeric(),
      trend_correlation = numeric()
    )
  }
  rownames(diagnostics) <- NULL
  rownames(comparison_summary) <- NULL

  # Assemble annual population comparisons across stocks.
  population_metrics <- c("ssb", "recruitment", "abundance", "F_bar")
  series <- Filter(Negate(is.null), lapply(runs, function(x) {
    if (!is.data.frame(x$differences)) return(NULL)
    historical_years <- x$fit$dat$years[!x$fit$dat$is_proj]
    d <- subset(
      x$differences,
      metric %in% population_metrics & year %in% historical_years
    )
    if (!nrow(d)) return(NULL)
    data.frame(assessment_id = x$assessment_id, d)
  }))

  population_timeseries <- if (length(series)) {
    do.call(rbind, series)
  } else {
    data.frame(
      assessment_id = character(),
      metric = character(),
      year = integer(),
      age = character(),
      source = numeric(),
      tinyAM = numeric(),
      absolute_difference = numeric(),
      percent_difference = numeric(),
      unit = character(),
      comparison_status = character(),
      definition = character(),
      reason = character(), figure_derived = logical()
    )
  }
  rownames(population_timeseries) <- NULL

  if (save_results) {
    results_dir <- .assessment_results(tier)
    dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(diagnostics, file.path(results_dir, "fit_diagnostics.csv"),
      row.names = FALSE, na = ""
    )
    write.csv(comparison_summary,
      file.path(results_dir, "comparison_summary.csv"),
      row.names = FALSE, na = ""
    )
    write.csv(
      population_timeseries,
      file.path(results_dir, "population_timeseries.csv"),
      row.names = FALSE,
      na = ""
    )
  }
  attr(runs, "diagnostics") <- diagnostics
  attr(runs, "comparison_summary") <- comparison_summary
  attr(runs, "population_timeseries") <- population_timeseries
  runs
}
