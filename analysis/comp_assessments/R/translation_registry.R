assessment_translations <- function(tier = NULL) {
  registry <- read.csv(file.path("analysis", "comp_assessments", "translations.csv"),
    stringsAsFactors = FALSE)
  if (anyNA(registry[c("assessment_id", "tier")]) ||
      any(!registry$tier %in% c("curated", "preliminary")) ||
      anyDuplicated(paste(registry$assessment_id, registry$tier))) {
    cli::cli_abort("The translation registry needs unique assessment IDs within each tier.")
  }
  if (!is.null(tier)) {
    tier <- match.arg(tier, c("curated", "preliminary"))
    registry <- registry[registry$tier == tier, , drop = FALSE]
  }
  registry$script <- file.path("analysis", "comp_assessments", "scripts",
    registry$tier, paste0(registry$assessment_id, ".R"))
  registry
}

.assessment_translation <- function(assessment_id, tier = NULL, required = TRUE) {
  entries <- assessment_translations(tier)
  entries <- entries[entries$assessment_id == assessment_id, , drop = FALSE]
  if (is.null(tier) && any(entries$tier == "curated")) {
    entries <- entries[entries$tier == "curated", , drop = FALSE]
  }
  if (nrow(entries) != 1L) {
    if (!required && !nrow(entries)) return(NULL)
    cli::cli_abort("No unique {if (is.null(tier)) '' else tier} translation is registered for {.val {assessment_id}}.")
  }
  entries
}

.assessment_script <- function(assessment_id, tier = NULL) {
  .assessment_translation(assessment_id, tier)$script[[1]]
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
  ids <- assessment_translations(tier)$assessment_id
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
    # These five translations deliberately stop before fitting.
    blocked <- c("dfo_herring_sog_2025", "afsc_cod_ai_2024", "afsc_arrowtooth_flounder_bsai_2022",
                 "dfo_petrale_bc_2024", "dfo_pop_bc_2023")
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

.index_assessment_dashboards <- function(tier = "curated", database = NULL) {
  selected <- .assessment_cache_key(database)
  folder <- .assessment_results(tier)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(folder, "[.]html$", recursive = TRUE, full.names = TRUE)
  relative <- substring(gsub("\\", "/", files, fixed = TRUE), nchar(gsub("\\", "/", folder, fixed = TRUE)) + 2L)
  keep <- (basename(files) == "dashboard.html" | grepl("(^|/)dashboards/[^/]+[.]html$", relative)) &
    !grepl("/(check|source|tinyAM[.]Rcheck|experiments)/", relative)
  relative <- sort(relative[keep])
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
  }
  links <- vapply(relative, function(file) {
    key <- if (grepl("^cache/([[:xdigit:]]{40}|working-[[:xdigit:]]{32})/", file)) {
      strsplit(file, "/", fixed = TRUE)[[1]][[2]]
    } else NA_character_
    status <- if (is.na(key)) "historical output; source revision unknown" else
      if (identical(key, selected)) paste0("selected source ", key) else
        paste0("historical source ", key)
    paste0('<li><a href="', escape(utils::URLencode(file)), '">',
      escape(file), '</a> — ', escape(status), '</li>')
  }, character(1))
  output <- file.path(folder, "index.html")
  writeLines(c('<!doctype html><html><head><meta charset="utf-8">',
    paste0('<title>', tier, ' assessment dashboards</title></head><body>'),
    paste0('<h1>', tier, ' assessment dashboards</h1>'),
    paste0('<p>Selected SAIO source: ', escape(selected),
      '. Source labels identify cached data revisions, not current-script validation.</p>'),
    '<p>Historical dashboards retain their original estimates and HTML. They are not results from the selected source; review them against their original data and model revisions.</p>',
    '<ul>', links, '</ul></body></html>'), output, useBytes = TRUE)
  invisible(output)
}
