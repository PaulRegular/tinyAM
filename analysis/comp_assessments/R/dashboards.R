print_sources <- function(assessment) {
  fields <- c(
    assessment_url = "Assessment report",
    framework_url = "Framework / methodology",
    data_url = "Assessment data",
    model_url = "Native model / fitted run",
    repository_url = "Assessment repository"
  )
  if (is.null(assessment) || is.null(names(assessment))) {
    return(character())
  }

  urls <- vapply(names(fields), function(field) {
    if (!field %in% names(assessment) ||
      length(assessment[[field]]) != 1L) {
      return(NA_character_)
    }
    value <- assessment[[field]][[1L]]
    if (length(value) != 1L || is.na(value)) {
      return(NA_character_)
    }
    as.character(value)
  }, character(1))

  keep <- !is.na(urls) & nzchar(trimws(urls))
  if (!any(keep)) {
    return(character())
  }

  available_urls <- urls[keep]
  available_labels <- unname(fields[keep])
  unique_urls <- unique(available_urls)
  links <- vapply(unique_urls, function(url) {
    labels <- available_labels[available_urls == url]
    paste0("- [", paste(labels, collapse = " / "), "](", url, ")")
  }, character(1), USE.NAMES = FALSE)

  c("#### Assessment documentation", links)
}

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

# Preview a supplied fit without refitting or exporting results.
.view_assessment <- function(fit, assessment, output_file = NULL, open_file = TRUE) {
  if (!is.logical(open_file) || length(open_file) != 1L || is.na(open_file)) {
    cli::cli_abort("{.arg open_file} must be TRUE or FALSE.")
  }
  if (!is.null(output_file) && (!is.character(output_file) || length(output_file) != 1L ||
    is.na(output_file) || !nzchar(output_file))) {
    cli::cli_abort("{.arg output_file} must be NULL or one HTML file path.")
  }
  source_key <- if (!is.null(assessment$source$database_key)) {
    .assessment_cache_key(assessment$source)
  } else NA_character_
  fit_key <- fit$assessment_provenance$database_key
  if (length(fit_key) && !is.na(source_key) && !identical(fit_key, source_key)) {
    cli::cli_abort("The supplied fit and assessment use different SAIO source revisions. Supply the original matching assessment context or refit from the selected data; a preview must not relabel historical estimates.")
  }
  result <- .assessment_comparison(fit, assessment)
  result$diagnostics <- .assessment_diagnostics(assessment$assessment_id,
    assessment$source, "preview",
    fit = result$fit
  )
  result$diagnostics$status <- if (isTRUE(result$diagnostics$is_converged)) {
    "converged"
  } else {
    "not_converged"
  }
  if (!isTRUE(result$diagnostics$is_converged)) {
    cli::cli_warn("This fit has not passed numerical convergence checks. The dashboard is exploratory; inspect {.code check_tam(fit)} before interpreting estimates or uncertainty.")
  }
  result$dashboard_file <- if (is.null(output_file)) {
    tempfile("assessment_preview_", fileext = ".html")
  } else {
    output_file
  }
  provenance <- paste0("### Source provenance\n\nAssessment source: ",
    if (is.na(source_key)) "unrecorded" else source_key,
    ". Fit source: ", if (length(fit_key)) fit_key else
      "unrecorded; supplied fit provenance has not been verified", ".")
  digitized <- result$summary$metric[which(result$summary$figure_derived)]
  if (length(digitized)) {
    provenance <- c(provenance, "", paste(
      "† Official values read from published graphs may contain digitization error.",
      "Affected comparisons include", paste(digitized, collapse = ", ")))
  }
  # Reporting adjustments belong only to the dashboard. Keep the saved fit
  # and its production estimates on the model's original catch basis.
  display_fit <- .assessment_catch_reporting(fit, assessment$comparison$catch_reporting)
  if (!is.null(assessment$comparison$catch_reporting$weights)) {
    provenance <- c(provenance, "",
      "The yield panel uses reporting weights. Production uses the catch weights in the fitted model.")
  }
  tinyAM::vis_tam(
    model_list = list(Official = result$ref, tinyAM = display_fit),
    background = c(if (!isTRUE(result$diagnostics$is_converged)) c(
      "### Troubleshooting fit", "Numerical checks did not pass. Inspect Diagnostics before interpreting estimates or uncertainty.", ""),
      assessment$background, "", provenance), output_file = result$dashboard_file,
    open_file = open_file
  )
  invisible(result)
}

# Rendering is deliberately separate from fitting and numerical eligibility.
render_assessment_dashboards <- function(runs, open_file = FALSE) {
  if (!is.list(runs) || any(!vapply(runs, is.list, logical(1)))) {
    cli::cli_abort("Supply the results returned by run_assessments().")
  }
  if (!is.logical(open_file) || length(open_file) != 1L || is.na(open_file)) {
    cli::cli_abort("open_file must be TRUE or FALSE.")
  }
  if (!length(runs)) return(data.frame(assessment_id = character(), status = character(),
    file = character(), error = character()))
  tiers <- unique(vapply(runs, function(x) x$translation_tier, character(1)))
  keys <- unique(vapply(runs, .assessment_result_key, character(1)))
  if (length(tiers) != 1L || length(keys) != 1L) {
    cli::cli_abort("Render one translation tier and SAIO snapshot at a time.")
  }
  tier <- tiers[[1]]
  database <- list(database_key = keys[[1]])
  manifest <- lapply(names(runs), function(id) {
    result <- runs[[id]]
    row <- data.frame(assessment_id = id, status = "skipped_no_fit", file = NA_character_,
      error = "No usable fitted model was returned.", stringsAsFactors = FALSE)
    if (!inherits(result$fit, "tam_fit")) {
      reason <- result$diagnostics$reason
      if (length(reason) && !is.na(reason[[1]]) && nzchar(reason[[1]])) row$error <- reason[[1]]
      return(row)
    }
    row$file <- file.path(.assessment_cache(id, tier, database), "dashboard.html")
    dir.create(dirname(row$file), recursive = TRUE, showWarnings = FALSE)
    troubleshooting <- !isTRUE(result$fit$is_converged)
    cli::cli_inform("Rendering {id}{if (troubleshooting) ' (troubleshooting: numerical checks did not pass)' else ''}.")
    error <- tryCatch({
      .view_assessment(result$fit, result, output_file = row$file, open_file = FALSE)
      NULL
    }, error = conditionMessage)
    row$status <- if (!is.null(error)) "render_failed" else if (troubleshooting) "troubleshooting" else "rendered"
    row$error <- if (is.null(error)) NA_character_ else error
    if (identical(row$status, "troubleshooting")) cli::cli_inform("Troubleshooting dashboard: {.file {row$file}}")
    row
  })
  manifest <- do.call(rbind, manifest)
  folder <- .assessment_cache_root(tier, database)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  write.csv(manifest, file.path(folder, "dashboard_manifest.csv"), row.names = FALSE, na = "")
  index <- .index_assessment_dashboards(tier, database)
  cli::cli_inform(c("Dashboards: {sum(manifest$status == 'rendered')} rendered; {sum(manifest$status == 'troubleshooting')} for troubleshooting; {sum(manifest$status == 'render_failed')} failed; {sum(manifest$status == 'skipped_no_fit')} skipped.",
    "i" = "Fits and numerical comparison eligibility are unchanged. Inspect dashboard_manifest.csv and fit_diagnostics.csv before interpreting results."))
  if (open_file) utils::browseURL(index)
  manifest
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
