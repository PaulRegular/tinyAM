#' Prepare official stock assessment estimates for comparison
#'
#' Create a reporting reference from a registered SAIO assessment. This
#' reads the official estimates and applies the recipe's age groups, units
#' and biological definitions without fitting a model.
#'
#' @param assessment_id One identifier from [list_translations()] or a model
#'   fitted with [fit_translation()]. Supply the fitted model to use its
#'   actual age range, years, observations and recipe options.
#' @inheritParams translate_assessment
#'
#' @details
#' Use the same SAIO release as the fit. The ID alone selects the default
#' translation. A fitted translation already records its review tier.
#' The reporting tables use thousands of fish and tonnes. Some series are
#' recalculated from official estimates at age to align definitions. For
#' example, recruitment can be abundance at the model's youngest age.
#' Reference estimates are model outputs and may share data with the fit.
#'
#' @return A `tam_ref` reporting reference with population estimates,
#'   source information and comparison settings. Use it in [vis_tam()]
#'   or with population getters such as [get_ssb()]. It has no optimizer.
#' @examples
#' \dontrun{
#' id <- "ices_herring_north_sea_2026"
#' official <- make_tam_ref(id)
#' fit <- fit_translation(id)
#' get_ssb(official, fit)
#' }
#' @export
make_tam_ref <- function(assessment_id, database = NULL, database_dir = NULL,
                         tier = "curated") {
  fit <- NULL
  if (.is_tam_fit(assessment_id)) {
    fit <- assessment_id
    provenance <- fit$assessment_provenance
    if (is.null(provenance$assessment_id)) {
      cli::cli_abort("Supply an assessment ID or a model fitted with {.fn fit_translation}.")
    }
    if (!missing(tier)) cli::cli_abort("A fitted translation records its tier. Omit {.arg tier}.")
    tier <- provenance$translation_tier
    assessment_id <- provenance$assessment_id
  }
  entry <- .translation_entry(assessment_id, tier)
  recipe <- .load_translation(entry)
  database <- .translation_database(assessment_id, database, database_dir)
  source <- .translation_record(database, assessment_id)
  if (is.null(fit)) {
    spec <- .translation_spec(entry, source, database, recipe)
    provenance <- attr(spec, "assessment_provenance")
    template <- .reference_template(spec)
  } else {
    .check_reference_source(provenance, database)
    spec <- fit$refit_args
    attr(spec, "assessment_provenance") <- provenance
    template <- fit
  }
  comparison <- .comparison_settings(entry, recipe, source, spec)
  .reference_from_source(source, spec, comparison, template, provenance)
}

.check_reference_source <- function(a, b) {
  for (key in c("assessment_id", "database_release", "database_key")) {
    x <- a[[key]]
    y <- b[[key]]
    if (length(x) && length(y) && !is.na(x) && !is.na(y) && !identical(unname(x), unname(y))) {
      cli::cli_abort("Different {.field {key}} values. Use the same assessment and SAIO release.")
    }
  }
}

# An ID needs only the observation and population grids. Leave all predictions
# missing until an official estimate can be placed on a matching cell.
.reference_template <- function(spec) {
  dat <- do.call(prepare_tam, spec[intersect(names(spec), names(formals(prepare_tam)))])
  grid <- expand.grid(year = dat$years, age = dat$ages, KEEP.OUT.ATTRS = FALSE)
  annual <- data.frame(year = dat$years)
  fields <- c("N", "F", "M", "B", "S", "ssb", "recruitment", "abundance", "biomass", "F_bar", "M_bar")
  pop <- lapply(fields, function(metric) {
    x <- if (metric %in% c("N", "F", "M", "B", "S")) grid else annual
    if (metric == "recruitment") x$age <- min(dat$ages)
    x$is_proj <- dat$is_proj[match(x$year, dat$years)]
    x$est <- x$se <- x$lwr <- x$upr <- NA_real_
    x$unit <- if (metric %in% c("F", "M", "F_bar", "M_bar")) "per year" else
      if (metric %in% c("N", "recruitment", "abundance")) "thousand fish" else "tonnes"
    x
  })
  names(pop) <- fields
  obs <- lapply(spec$data[c("catch", "index")], function(x) {
    if (is.null(x)) return(NULL)
    x <- x[x$year %in% dat$years & x$age %in% dat$ages, , drop = FALSE]
    x$is_proj <- dat$is_proj[match(x$year, dat$years)]
    x$pred <- x$sd <- x$std_res <- rep(NA_real_, nrow(x))
    if ("survey" %in% names(x)) x$q <- x$q_se <- x$pred
    x
  })
  list(dat = dat, pop = pop, obs_pred = obs, rep = list(),
    fixed_par = data.frame(par = character(), coef = character(), est = numeric()),
    random_par = list())
}

.comparison_fields <- c(
  "age_plus_group", "comparison_scales", "comparison_outputs",
  "comparison_aggregates", "comparison_age_groups", "comparison_definitions",
  "catch_reporting"
)

.comparison_settings <- function(entry, recipe, source, spec) {
  settings <- list()
  if (entry$plus_group) settings$age_plus_group <- max(spec$ages)
  if (is.function(recipe$comparison)) {
    overrides <- recipe$comparison(source, spec)
    if (!is.list(overrides) || is.null(names(overrides)) || anyDuplicated(names(overrides)) ||
        !all(names(overrides) %in% c(.comparison_fields, "background"))) {
      cli::cli_abort("Check the named comparison settings for {.val {entry$assessment_id}}.")
    }
    settings[names(overrides)] <- overrides
  }
  settings
}

.reference_from_source <- function(source, spec, comparison, template, provenance) {
  plus <- comparison$age_plus_group
  source_ages <- suppressWarnings(as.numeric(c(
    source$inputs$age,
    source$outputs$age
  )))
  if (!is.null(plus)) {
    if (!is.numeric(plus) || length(plus) != 1L || !is.finite(plus) ||
      plus != trunc(plus) || !plus %in% c(source_ages, template$dat$ages)) {
      cli::cli_abort("The comparison plus age must be a recorded source age or the fitted plus age.")
    }
    # The supplied fit determines the terminal group, including for age subsets.
    plus <- max(template$dat$ages)
  }
  mappings <- comparison$comparison_age_groups
  if (!is.null(mappings) && (!is.list(mappings) || (length(mappings) &&
    (is.null(names(mappings)) || anyNA(names(mappings)) || any(!nzchar(names(mappings))) ||
      anyDuplicated(names(mappings)))))) {
    cli::cli_abort("{.code comparison_age_groups} must be a uniquely named list of metrics.")
  }
  for (metric in names(mappings)) {
    groups <- comparison$comparison_age_groups[[metric]]
    if (!is.list(groups) || (length(groups) &&
      (is.null(names(groups)) || anyNA(names(groups)) || any(!nzchar(names(groups))) ||
        anyDuplicated(names(groups))))) {
      cli::cli_abort("Comparison age groups for {metric} must be a uniquely named list.")
    }
    valid <- vapply(groups, function(ages) {
      is.numeric(ages) && length(ages) > 0L &&
        all(is.finite(ages)) && all(ages == trunc(ages)) &&
        all(ages %in% c(source_ages, template$dat$ages)) &&
        !anyDuplicated(ages)
    }, logical(1))
    if (!all(valid) || anyDuplicated(unlist(groups, use.names = FALSE))) {
      cli::cli_abort("Comparison age groups for {metric} must map to distinct fitted ages. Update {.code comparison_age_groups} for this age range.")
    }
  }
  outputs <- comparison$comparison_outputs
  if (is.null(outputs)) outputs <- source$outputs
  ref <- .database_to_tam_ref(
    source$assessment$assessment_id[[1L]], outputs, obs = spec$data,
    years = template$dat$years, ages = template$dat$ages,
    terminal_year = source$assessment$terminal_year[[1L]],
    age_plus_group = plus, comparison_scales = comparison$comparison_scales,
    template = template, assumptions = source$assumptions,
    comparison_aggregates = comparison$comparison_aggregates,
    comparison_age_groups = comparison$comparison_age_groups,
    comparison_definitions = comparison$comparison_definitions
  )
  ref$assessment_provenance <- provenance
  ref
}
