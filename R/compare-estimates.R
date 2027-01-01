#' Compare population estimates with a reference
#'
#' Pair estimates by historical year and, where appropriate, age.
#' Compare a fitted model with an official assessment or another fitted model.
#'
#' @param fit A fitted model returned by [fit_tam()] or [fit_translation()].
#' @param reference An official assessment from [make_tam_ref()] or another
#'   fitted tinyAM model for the same stock.
#'
#' @details
#' Percent differences are 100 times the difference (fit minus reference)
#' divided by the reference. A zero reference gives an undefined percentage
#' but still contributes to the count and absolute differences.
#' Correlations are Pearson correlations across years. For age-specific
#' quantities, the summary averages the correlations of the age groups
#' with enough variation to estimate them.
#'
#' Check convergence with [check_tam()] first. Inspect the status, biological
#' definition and reason before using a comparison. Approximate comparisons
#' may involve proxies. An unavailable or non-equivalent quantity can have
#' no pairs. Agreement measures similarity, not forecast accuracy.
#'
#' @return A list with `summary` (one row per metric) and `differences`
#'   (paired estimates with the reference in `source` and the fit in
#'   `tinyAM`). Both tables retain units, comparison status, definitions
#'   and flags for estimates digitized from figures.
#' @examples
#' \dontrun{
#' fit <- fit_translation("ices_herring_north_sea_2026")
#' official <- make_tam_ref(fit)
#' compare_estimates(fit, reference = official)$summary
#' alternative <- update(fit, R_settings = list(process = "ar1", mu_form = ~ 1))
#' compare_estimates(alternative, reference = fit)$summary
#' }
#' @export
compare_estimates <- function(fit, reference) {
  fit <- .require_tam_fit(fit, "fit")
  if (!.is_reporting_fit(reference)) {
    cli::cli_abort("Supply a {.cls tam_ref} or {.cls tam_fit} as {.arg reference}.")
  }
  .check_reference_source(fit$assessment_provenance, reference$assessment_provenance)
  if (.is_tam_fit(reference)) {
    pairs <- .compare_fitted_estimates(fit, reference)
  } else {
    if (!identical(as.integer(fit$dat$ages), as.integer(reference$dat$ages))) {
      cli::cli_abort("Age ranges differ. Rebuild the reference with {.code make_tam_ref(fit)}.")
    }
    pairs <- .reference_pairs(fit, reference)
  }
  historical <- function(x) x$dat$years[!x$dat$is_proj]
  years <- intersect(historical(fit), historical(reference))
  if (!length(years)) cli::cli_abort("The models have no historical years in common.")
  differences <- .estimate_differences(pairs)
  id <- reference$assessment_provenance$assessment_id
  if (is.null(id)) id <- fit$assessment_provenance$assessment_id
  if (is.null(id)) id <- NA_character_
  keep <- is.na(differences$year) | differences$year %in% years
  differences <- differences[keep, , drop = FALSE]
  list(summary = .assessment_comparison_summary(differences, id), differences = differences)
}

.estimate_differences <- function(common) {
  common$absolute_difference <- abs(common$tinyAM - common$source)
  common$percent_difference <- ifelse(is.finite(common$source) & common$source != 0,
    100 * (common$tinyAM - common$source) / common$source, NA_real_
  )
  common[c(
    "metric", "year", "age", "source", "tinyAM", "absolute_difference",
    "percent_difference", "unit", "comparison_status", "definition", "reason", "figure_derived"
  )]
}

.assessment_comparison_summary <- function(differences, assessment_id) {
  if (!nrow(differences)) {
    return(data.frame())
  }
  summary <- do.call(rbind, lapply(split(differences, differences$metric), function(x) {
    valid <- x[is.finite(x$source) & is.finite(x$tinyAM), , drop = FALSE]
    percent <- valid$percent_difference[is.finite(valid$percent_difference)]
    terminal_year <- if (nrow(valid)) max(valid$year) else NA_integer_
    terminal <- if (nrow(valid)) valid[valid$year == terminal_year, , drop = FALSE] else valid
    trends <- if (nrow(valid)) split(valid, ifelse(is.na(valid$age), "all", valid$age)) else list()
    has_variation <- function(value) {
      diff(range(value)) > sqrt(.Machine$double.eps) * max(1, max(abs(value)))
    }
    correlations <- vapply(trends, function(z) {
      if (nrow(z) > 1L && has_variation(z$source) && has_variation(z$tinyAM)) {
        stats::cor(z$source, z$tinyAM)
      } else {
        NA_real_
      }
    }, numeric(1))
    trend_correlation <- if (any(is.finite(correlations))) {
      mean(correlations[is.finite(correlations)])
    } else {
      NA_real_
    }
    data.frame(
      assessment_id = assessment_id,
      metric = x$metric[[1]],
      unit = if ("unit" %in% names(x)) x$unit[[1]] else "",
      comparison_status = if ("comparison_status" %in% names(x)) x$comparison_status[[1]] else "matched",
      definition = if ("definition" %in% names(x)) x$definition[[1]] else "",
      reason = if ("reason" %in% names(x)) x$reason[[1]] else "",
      figure_derived = if (nrow(valid)) any(valid$figure_derived %in% TRUE) else NA,
      n = nrow(valid),
      mean_absolute_difference = if (nrow(valid)) mean(abs(valid$tinyAM - valid$source)) else NA_real_,
      mean_absolute_percent_difference = if (length(percent)) mean(abs(percent)) else NA_real_,
      median_absolute_percent_difference = if (length(percent)) stats::median(abs(percent)) else NA_real_,
      terminal_year = terminal_year,
      terminal_mean_percent_difference = if (any(is.finite(terminal$percent_difference))) {
        mean(terminal$percent_difference[is.finite(terminal$percent_difference)])
      } else {
        NA_real_
      },
      trend_correlation = trend_correlation
    )
  }))
  rownames(summary) <- NULL
  summary
}
