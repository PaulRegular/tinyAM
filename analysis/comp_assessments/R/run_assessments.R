.assessment_root <- file.path("analysis", "comp_assessments")
for (.assessment_helper in c(
  "read_database.R", "results.R", "dashboards.R", "audit_assumptions.R",
  "observation_readiness.R", "plot_stock_order.R"
)) {
  sys.source(file.path(.assessment_root, "R", .assessment_helper),
    envir = environment()
  )
}
rm(.assessment_helper)

.assessment_catch_reporting <- function(fit, reporting) {
  if (is.null(reporting)) {
    return(fit)
  }
  # Some assessments report annual tonnage even when ages were not sampled.
  # Retain the model's own predictions and fleet-specific catch weights.
  annual <- reporting$annual_tonnes
  if (!is.null(annual)) {
    if (anyDuplicated(annual$year) || any(!is.finite(annual$value) | annual$value < 0)) {
      cli::cli_abort("Annual catch totals must be non-negative tonnes with one value per year.")
    }
    fit$pop$total_yield$est <- annual$value[match(fit$pop$total_yield$year, annual$year)]
    fit$rep$total_yield <- fit$pop$total_yield$est
    return(fit)
  }
  catch <- fit$obs_pred$catch
  weights <- reporting$weights
  key <- function(x) paste(x$year, x$age)
  index <- match(key(catch), key(weights))
  if (anyDuplicated(key(weights)) || anyNA(index) ||
    any(!is.finite(weights$weight) | weights$weight <= 0)) {
    cli::cli_abort("Catch reporting requires one positive catch weight for every predicted year and age.")
  }
  count_scale <- tinyAM:::.unit_scale(unique(catch$unit), "numbers")
  if (length(count_scale) != 1L || !is.finite(count_scale)) {
    cli::cli_abort("Catch reporting requires known, consistent abundance units in the fitted catch table.")
  }
  predicted <- tapply(catch$pred * count_scale * weights$weight[index] / 1000, catch$year, sum)
  totals <- reporting$totals
  if (anyDuplicated(totals$year) || any(!is.finite(totals$yield) | totals$yield < 0)) {
    cli::cli_abort("Catch reporting requires unique years and non-negative total yields in kg.")
  }
  # Reporting only: source total biomass and all-age predictions use catch weights.
  fit$pop$total_yield$est <- totals$yield[match(fit$pop$total_yield$year, totals$year)] / 1000
  fit$pop$total_yield_pred$est <- as.numeric(predicted[as.character(fit$pop$total_yield_pred$year)])
  fit$pop$total_yield$unit <- fit$pop$total_yield_pred$unit <- "tonnes"
  fit$rep$total_yield <- fit$pop$total_yield$est
  fit$rep$total_yield_pred <- fit$pop$total_yield_pred$est
  fit
}

# The package owns the recipe. Retain its comparison settings so an edited fit
# can be previewed against the same source without refitting or reloading SAIO.
.assessment_stock <- function(source, do_fit, silent, tier = NULL, ...,
                              entry = .assessment_translation(source$assessment$assessment_id, tier)) {
  id <- source$assessment$assessment_id[[1L]]
  keys <- tinyAM:::.comparison_fields
  stock <- list(assessment_id = id, source = source, translation_tier = entry$tier,
    comparison = stats::setNames(vector("list", length(keys)), keys),
    fit_stage = "translation", fit_started = Sys.time(), fit = NULL)
  links <- print_sources(source$assessment)
  if (entry$blocked) {
    block <- tinyAM:::.translation_block(entry)
    stock$fit_stage <- block$stage
    stock$background <- c(block$background, "", links)
    stock$error <- simpleError(block$reason)
    return(stock)
  }

  error <- tryCatch({
    recipe <- tinyAM:::.load_translation(entry)
    stock$background <- c(tinyAM:::.translation_note(entry), "", links)
    spec <- tinyAM:::.prepare_translation(entry, recipe, source, ...)
    stock$spec <- spec
    stock$obs <- spec$data
    settings <- tinyAM:::.comparison_settings(entry, recipe, source, spec)
    stock$background <- c(settings$background, stock$background)
    settings$background <- NULL
    stock$comparison[names(settings)] <- settings
    if (do_fit) {
      stock$fit_stage <- "fit"
      stock$fit_started <- Sys.time()
      stock$fit <- tinyAM::fit_translation(spec, silent = silent)
      if (!is.null(recipe$ssb_warning) && any(!is.finite(stock$fit$pop$ssb$upr))) {
        cli::cli_warn(recipe$ssb_warning)
        stock$background <- c(paste0("**", recipe$ssb_warning, "**"), "", stock$background)
      }
    }
    NULL
  }, error = identity)
  if (inherits(error, "tinyAM_warm_start_failed")) stock$fit_stage <- "warm_start"
  stock$error <- error
  stock
}

.assessment_comparison <- function(fit, assessment) {
  if (!inherits(fit, "tam_fit")) cli::cli_abort("Supply a fitted tinyAM model as {.arg fit}.")
  if (!is.list(assessment) || is.null(assessment$source$assessment) ||
    !is.list(assessment$comparison)) {
    cli::cli_abort("Supply an assessment returned by {.fn run_assessments}.")
  }
  if (!all(c("dat", "pop", "rep", "obs_pred", "fixed_par", "random_par") %in% names(fit)) ||
    !any(vapply(fit$obs_pred, function(x) {
      is.data.frame(x) &&
        "pred" %in% names(x) && any(is.finite(x$pred))
    }, logical(1)))) {
    cli::cli_abort("This fit has no usable reporting predictions. Inspect {.code check_tam(fit)} and refit before previewing.")
  }
  provenance <- list(
    assessment_id = assessment$source$assessment$assessment_id[[1L]],
    database_release = assessment$source$database_release,
    database_key = assessment$source$database_key,
    translation_tier = assessment$translation_tier
  )
  tinyAM:::.check_reference_source(fit$assessment_provenance, provenance)
  fit <- .assessment_catch_reporting(fit, assessment$comparison$catch_reporting)
  # The runner already holds the translated source and any review edits.
  # Use the same constructor as make_tam_ref() without reloading the recipe.
  ref <- tinyAM:::.reference_from_source(
    assessment$source, fit$refit_args, assessment$comparison, fit, provenance
  )
  c(list(fit = fit, ref = ref), tinyAM::compare_estimates(fit, ref))
}

.assessment_log <- function(path, text) {
  if (!is.null(path)) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), text, "\n",
    file = path, append = TRUE)
}

.assessment_save_rds <- function(object, file) {
  # Keep the previous complete checkpoint if serialization is interrupted.
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  # Long stock IDs leave little room for a temporary name on Windows.
  temporary <- tempfile(".", tmpdir = dirname(file))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, file)) cli::cli_abort("Could not replace checkpoint {.file {file}}.")
  invisible(file)
}

.run_assessment <- function(assessment_id, database = NULL, fit = TRUE,
                           cache = FALSE, silent = TRUE,
                           log_file = NULL, tier = NULL) {
  entry <- .assessment_translation(assessment_id, tier, required = FALSE)
  if (!is.null(entry)) tier <- entry$tier[[1]]
  if (is.null(tier)) tier <- "curated"
  if (is.null(database)) database <- read_database(assessment_id = assessment_id)
  database$translation_tier <- tier
  if (length(fit) != 1L || is.na(fit) || !is.logical(fit) ||
    length(cache) != 1L || is.na(cache) || !is.logical(cache)) {
    stop("fit and cache must each be one TRUE/FALSE value.", call. = FALSE)
  }

  source <- read_assessment(assessment_id, database)
  audit <- audit_assumptions(assessment_id, source$assumptions)
  result <- list(
    assessment_id = assessment_id,
    translation_tier = tier,
    source = source,
    obs = NULL,
    fit = NULL,
    ref = NULL,
    audit = audit,
    diagnostics = NULL,
    differences = NULL,
    summary = NULL,
    background = NULL,
    dashboard_file = NULL
  )

  if (is.null(entry)) {
    result$diagnostics <- .assessment_diagnostics(
      assessment_id, database, "blocked_no_stock_spec",
      reason = "No stock translation recipe is available."
    )
    return(result)
  }

  .assessment_log(log_file, if (fit) "Translating inputs and fitting model." else "Translating inputs.")
  stock <- .assessment_stock(source, do_fit = fit, silent = silent, entry = entry)
  result$obs <- stock$obs
  result$background <- stock$background
  result$comparison <- stock$comparison
  sourced <- stock$error
  elapsed <- as.numeric(difftime(Sys.time(), stock$fit_started, units = "secs"))
  if (inherits(sourced, "error")) {
    attempts <- sourced$initialization_attempts
    result$initialization_attempts <- attempts
    failure_reason <- conditionMessage(sourced)
    if (!is.null(attempts)) {
      failure_reason <- paste(failure_reason, paste(attempts$initialization,
        attempts$optimizer_message, attempts$notes, sep = ": ", collapse = " | "))
    }
    result$diagnostics <- .assessment_diagnostics(
      assessment_id, database, paste0(stock$fit_stage, "_failed"),
      elapsed = elapsed, reason = failure_reason
    )
    return(result)
  }
  if (!fit) {
    result$diagnostics <- .assessment_diagnostics(
      assessment_id, database, "not_fitted",
      reason = "fit = FALSE."
    )
    return(result)
  }
  fitted <- stock$fit
  .assessment_log(log_file, "Model returned; checking diagnostics.")
  fitted <- .assessment_catch_reporting(fitted, stock$comparison$catch_reporting)
  provenance <- list(
    database_revision = database$commit, database_source = database$database_source,
    database_ref = database$database_ref, database_selection = database$database_selection,
    database_key = .assessment_cache_key(database), translation_tier = tier,
    tinyAM_revision = .database_head("."))
  fitted$assessment_provenance[names(provenance)] <- provenance
  result$fit <- fitted
  result$diagnostics <- .assessment_diagnostics(
    assessment_id, database,
    if (isTRUE(fitted$is_converged)) "converged" else "not_converged",
    fit = fitted, elapsed = elapsed
  )
  if (cache) {
    cache_dir <- .assessment_cache(assessment_id, tier, database)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    .assessment_log(log_file, "Saving fitted object.")
    .assessment_save_rds(fitted, file.path(cache_dir, "fit.rds"))
  }
  if (!isTRUE(fitted$is_converged)) {
    return(result)
  }

  .assessment_log(log_file, "Building reference comparisons.")
  comparison <- tryCatch(.assessment_comparison(fitted, result), error = identity)
  if (inherits(comparison, "error")) {
    result$diagnostics$status <- "reference_failed"
    result$diagnostics$reason <- conditionMessage(comparison)
    return(result)
  }
  result[c("ref", "differences", "summary")] <- comparison[c("ref", "differences", "summary")]

  result
}

.failed_assessment_run <- function(assessment_id, database, error) {
  result <- list(
    assessment_id = assessment_id,
    translation_tier = database$translation_tier,
    source = NULL,
    obs = NULL,
    fit = NULL,
    ref = NULL,
    audit = NULL,
    diagnostics = .assessment_diagnostics(
      assessment_id, database, "runner_failed",
      reason = conditionMessage(error)
    ),
    differences = NULL,
    summary = NULL,
    background = NULL,
    dashboard_file = NULL
  )
  result
}

# Load the current checkout in each isolated R session. Pass only one stock.
.fit_in_session <- function(id, database, repo_root, fit, cache, log_file, tier) {
  pkgload::load_all(repo_root, quiet = TRUE, export_all = FALSE)
  runner <- new.env(parent = globalenv())
  sys.source(file.path(repo_root, "analysis", "comp_assessments", "R",
    "run_assessments.R"), envir = runner)
  runner$.run_assessment(id, database, fit, cache, log_file = log_file, tier = tier)
}

.assessment_worker <- function(database, repo_root, fit, cache = FALSE,
                               timeout = Inf, tier = NULL, isolated = TRUE, tick = NULL) {
  id <- database$assessment$assessment_id[[1]]
  if (!is.null(tick)) tick(amount = 0, message = paste(id, "started"))
  log_file <- NULL
  if (cache) {
    cache_dir <- .assessment_cache(id, tier, database)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    log_file <- file.path(cache_dir, "run.log")
    writeLines(character(), log_file)
  }
  .assessment_log(log_file, paste(id, "started; timeout", timeout, "seconds."))
  original_wd <- getwd()
  on.exit(setwd(original_wd), add = TRUE)
  begun <- Sys.time()
  result <- tryCatch({
    # A subprocess deadline can also interrupt native optimizer code.
    if (is.finite(timeout)) {
      callr::r(.fit_in_session, args = list(id, database, repo_root, fit, cache, log_file, tier),
        wd = repo_root, libpath = .libPaths(), timeout = timeout,
        stdout = if (is.null(log_file)) NULL else paste0(log_file, ".output"),
        stderr = "2>&1")
    } else {
      # A direct .run_assessment() call makes future follow read_database()
      # and export the entire SAIO cache, even for an unused serial branch.
      if (isolated) {
        setwd(repo_root)
        .fit_in_session(id, database, repo_root, fit, cache, log_file, tier)
      } else {
        runner <- environment(.assessment_worker)
        runner$.run_assessment(id, database, fit, cache, log_file = log_file, tier = tier)
      }
    }
  }, error = function(e) {
    result <- .failed_assessment_run(id, database, e)
    result$diagnostics$elapsed_seconds <- as.numeric(difftime(Sys.time(), begun, units = "secs"))
    if (inherits(e, "callr_timeout_error")) {
      result$diagnostics$status <- "timed_out"
      result$diagnostics$reason <- paste("Time limit of", timeout,
        "seconds exceeded; model settings were not changed.")
    }
    result
  })
  if (cache) {
    .assessment_log(log_file, "Saving completed assessment checkpoint.")
    .assessment_save_rds(result, file.path(cache_dir, "result.rds"))
  }
  .assessment_log(log_file, paste(id, "finished:", result$diagnostics$status))
  if (!is.null(tick)) tick(message = paste(id, result$diagnostics$status))
  result
}

run_assessments <- function(assessment_ids = NULL, database = NULL,
                            fit = TRUE, cache = FALSE,
                            save_results = FALSE, timeout = Inf, progress = TRUE,
                            tier = "curated") {
  tier <- match.arg(tier, c("curated", "preliminary"))
  if (is.null(database)) database <- read_database()
  if (!is.logical(fit) || length(fit) != 1L || is.na(fit) ||
    !is.logical(cache) || length(cache) != 1L || is.na(cache) ||
    !is.logical(save_results) || length(save_results) != 1L || is.na(save_results)) {
    stop("fit, cache, and save_results must each be one TRUE/FALSE value.",
      call. = FALSE
    )
  }
  if (!is.numeric(timeout) || length(timeout) != 1L || is.na(timeout) || timeout <= 0) {
    cli::cli_abort("{.arg timeout} must be positive seconds or Inf.")
  }
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    cli::cli_abort("{.arg progress} must be TRUE or FALSE.")
  }
  if (is.finite(timeout) && !requireNamespace("callr", quietly = TRUE)) {
    cli::cli_abort("Install callr to use an assessment time limit.")
  }

  database$translation_tier <- tier
  eligible <- tinyAM::list_translations(tier)$assessment_id
  eligible <- eligible[eligible %in% database$assessments$assessment_id]
  if (is.null(assessment_ids)) {
    assessment_ids <- eligible
  } else {
    if (!is.character(assessment_ids) || !length(assessment_ids) ||
      anyNA(assessment_ids) || any(!nzchar(assessment_ids)) ||
      anyDuplicated(assessment_ids)) {
      stop("assessment_ids must be a non-empty character vector without missing or duplicate values.",
        call. = FALSE
      )
    }
    unknown <- setdiff(assessment_ids, eligible)
    if (length(unknown)) {
      stop("Unknown or unregistered assessment_id in the selected tier: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
  }

  if (!length(assessment_ids)) return(.assessment_result_tables(list(), save_results, tier))
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!requireNamespace("pkgload", quietly = TRUE)) cli::cli_abort("Install pkgload to load the current tinyAM checkout in assessment workers.")
  use_worker <- is.finite(timeout) || !inherits(future::plan(), "sequential")
  jobs <- lapply(assessment_ids, read_assessment, database = database)
  runs <- progressr::with_progress({
    tick <- progressr::progressor(steps = length(assessment_ids))
    furrr::future_map(jobs, .assessment_worker, repo_root = repo_root, fit = fit,
      cache = cache, timeout = timeout, tier = tier, isolated = use_worker, tick = tick,
      .options = furrr::furrr_options(seed = TRUE, scheduling = Inf))
  }, enable = progress, handlers = progressr::make_progression_handler(
    "assessment", interval = 0, enable = progress,
    reporter = list(update = function(config, state, progression, ...) {
      if (length(progression$message)) cli::cli_inform("{progression$message}")
    })
  ))
  names(runs) <- assessment_ids

  .assessment_result_tables(runs, save_results, tier)
}
