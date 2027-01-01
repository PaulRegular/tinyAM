#' Extract common population estimates
#'
#' Return a ready-to-plot table of abundance, biomass, recruitment or mortality,
#' without navigating the nested tidy output. These functions select the same
#' estimates, uncertainty and units used in [tidy_tam()] and the dashboard.
#'
#' @param ... One or more fitted `tam_fit` models or `tam_ref` reporting
#'   references, or one named list of these objects. Annual getters also
#'   accept conditional draws from [sample_tam()].
#' @param model_list A named list of models, instead of `...`.
#' @param interval Interval level in `(0, 1)`, default `0.95`. Fitted summaries
#'   are rebuilt when their cached interval differs. Reference uncertainty is
#'   retained as supplied, because it cannot be recalculated from a reporting
#'   reference.
#' @details
#' `get_abundance()` returns annual total numbers of fish across the modeled
#' ages. `get_biomass()` returns annual total stock biomass at the start of
#' each year. `get_ssb()` returns annual spawning stock biomass at the
#' specified spawning time. `get_recruitment()` returns annual recruitment.
#' `get_fbar()` and `get_mbar()` return abundance-weighted means over the ages
#' chosen by `F_settings$mean_ages` and `M_settings$mean_ages`, respectively.
#' `get_f()` and `get_m()` return year-by-age surfaces; F is total fishing
#' mortality, summed over fleets. They do not return process deviations.
#'
#' A single fit returns its table without a model column. Multiple fits and
#' named-list inputs add `model`, using the supplied names. Missing reference
#' quantities are omitted rather than reconstructed. Explicit reference
#' `comparison_scales` follow [tidy_tam()]'s conversion rules; otherwise known
#' incompatible units must be converted before combining models.
#'
#' For conditional samples, `est` is the median, `lwr` and `upr` are central
#' quantiles and `se` is the sample standard deviation on the reported scale.
#' These credible intervals exclude uncertainty in fitted fixed parameters.
#' When samples are present, `interval_type` identifies the interpretation
#' of each annual series. Reference intervals are retained as supplied.
#' For example, use `get_ssb(Fitted = fit, Conditional = draws)`.
#'
#' These are lightweight selectors. They never refit models or calculate
#' observation OSA residuals or joint-sample process diagnostics. Supplied
#' objects are not modified.
#'
#' @return A data frame retaining available keys, `est`, confidence limits,
#'   `se`, `se_scale`, `unit` and `is_proj`. Available metadata, such as SSB
#'   timing, is retained. Annual summaries have `year`; surfaces also have `age`.
#' @examples
#' \dontrun{
#' get_ssb(fit)
#' get_abundance(fit)
#' get_biomass(fit)
#' get_recruitment(fit, interval = 0.8)
#' get_fbar(Base = fit, Alternative = other_fit)
#' get_f(model_list = list(Base = fit, Alternative = other_fit))
#' }
#' @seealso [tidy_pop()], [tidy_tam()], [plot_trend()], [plot_matrix()]
#' @name get_population
NULL

#' @rdname get_population
#' @export
get_ssb <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("ssb", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_abundance <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("abundance", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_biomass <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("biomass", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_recruitment <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("recruitment", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_fbar <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("F_bar", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_mbar <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("M_bar", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_f <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("F", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

#' @rdname get_population
#' @export
get_m <- function(..., model_list = NULL, interval = 0.95) {
  .get_population_quantity("M", list(...), as.list(substitute(list(...)))[-1L],
    model_list, interval)
}

.get_population_quantity <- function(quantity, dots, expressions, model_list, interval) {
  .validate_interval(interval)
  info <- .dots_or_list(dots, expressions, model_list, allow_samples = TRUE)
  named_list <- length(dots) == 1L && is.list(dots[[1L]]) &&
    !.is_reporting_fit(dots[[1L]]) && !inherits(dots[[1L]], "tam_samples")
  add_label <- !info$using_dots || named_list || length(info$fits) > 1L
  populations <- .population_tables(info$fits, interval, quantity)
  selected <- lapply(populations, function(x) x[intersect(names(x), quantity)])
  tab <- stack_nested(selected, label = if (add_label) "model" else NULL)[[quantity]]
  if (!is.data.frame(tab)) {
    cli::cli_abort("The requested quantity {.val {quantity}} is unavailable in the supplied models.")
  }
  .unit_label(tab, "")
  tab
}

# Years occupy the last dimension in both simulation matrices and Stan arrays.
.draw_summary <- function(values, interval) {
  tail <- (1 - interval) / 2
  year_dim <- length(dim(values))
  q <- apply(values, year_dim, stats::quantile, probs = c(tail, 0.5, 1 - tail),
    names = FALSE, na.rm = TRUE)
  data.frame(est = q[2L, ], lwr = q[1L, ], upr = q[3L, ],
    se = apply(values, year_dim, stats::sd), row.names = NULL)
}

# Population-only collection shared by tidy_tam() and the quantity getters.
# Keep comparison conversions here so lightweight consumers use the same units
# and reported-versus-log SE conventions as dashboards.
.population_tables <- function(model_list, interval, quantity = NULL) {
  sampled <- vapply(model_list, inherits, logical(1), "tam_samples")
  pop_list <- lapply(model_list, function(fit) {
    if (inherits(fit, "tam_samples")) {
      metrics <- if (is.null(quantity)) names(fit$population) else quantity
      if (!all(metrics %in% names(fit$population))) {
        cli::cli_abort("Conditional samples support annual quantities only.")
      }
      series <- stats::setNames(lapply(metrics, function(metric) {
        tab <- cbind(fit$metadata[[metric]], .draw_summary(fit$population[[metric]], interval))
        tab$se_scale <- "reported"
        tab
      }), metrics)
      if (is.null(quantity)) {
        for (metric in setdiff(names(fit$predictions), c("catch", "index"))) {
          tab <- cbind(fit$prediction_metadata[[metric]], .draw_summary(fit$predictions[[metric]], interval))
          tab$se_scale <- "reported"
          tab$interval_type <- "conditional credible"
          series[[metric]] <- tab
        }
      }
      return(series)
    }
    if (inherits(fit, "tam_ref")) return(fit$pop)
    stored <- attr(fit$pop, "interval", exact = TRUE)
    if (!is.null(fit$pop) && !is.null(stored) &&
        isTRUE(all.equal(stored, interval))) {
      fit$pop
    } else {
      tidy_pop(fit, interval = interval)
    }
  })
  if (any(sampled)) {
    for (i in seq_along(pop_list)) {
      type <- if (sampled[i]) "conditional credible" else if (inherits(model_list[[i]], "tam_ref")) {
        "as supplied"
      } else "confidence"
      for (metric in intersect(names(pop_list[[i]]), .annual_reports)) {
        tab <- pop_list[[i]][[metric]]
        if (is.data.frame(tab)) pop_list[[i]][[metric]]$interval_type <- rep(type, nrow(tab))
      }
    }
  }
  references <- Filter(function(fit) inherits(fit, "tam_ref"), model_list)
  comparison_scales <- lapply(references, `[[`, "comparison_scales")
  comparison_scales <- Filter(function(x) length(x) > 0L, comparison_scales)
  if (length(comparison_scales)) {
    comparison_scales <- lapply(comparison_scales, function(x) {
      if (is.list(x)) x <- unlist(x, use.names = TRUE)
      if (!is.numeric(x) || is.null(names(x)) || any(!nzchar(names(x))) ||
          anyDuplicated(names(x)) || any(!is.finite(x)) || any(x <= 0)) {
        cli::cli_abort("A {.cls tam_ref} {.field comparison_scales} value must be a named vector of positive finite numbers.")
      }
      x
    })
    if (length(comparison_scales) > 1L &&
        !all(vapply(comparison_scales[-1L], identical, logical(1), comparison_scales[[1L]]))) {
      cli::cli_abort("Assessment references use different {.field comparison_scales}; the fitted outputs cannot be shown on one scale.")
    }
    comparison_scales <- comparison_scales[[1L]]
    reference_pop <- references[[1L]]$pop
    for (i in seq_along(model_list)) {
      if (inherits(model_list[[i]], "tam_ref")) next
      for (metric in intersect(names(comparison_scales), names(pop_list[[i]]))) {
        tab <- pop_list[[i]][[metric]]
        scale <- comparison_scales[[metric]]
        reference <- reference_pop[[metric]]
        from <- unique(tab$unit[!is.na(tab$unit)])
        to <- unique(reference$unit[!is.na(reference$unit)])
        if (length(from) == 1L && length(to) == 1L) .check_unit_conversion(from, to, scale)
        for (field in intersect(c("est", "lwr", "upr"), names(tab))) {
          tab[[field]] <- tab[[field]] * scale
        }
        if ("se" %in% names(tab)) {
          natural <- if ("se_scale" %in% names(tab)) tab$se_scale == "reported" else rep(TRUE, nrow(tab))
          tab$se[which(natural)] <- tab$se[which(natural)] * scale
        }
        if (is.data.frame(reference) && "unit" %in% names(reference)) {
          units <- unique(as.character(reference$unit[!is.na(reference$unit) &
            nzchar(as.character(reference$unit))]))
          if (length(units) == 1L) tab$unit <- units[[1L]]
        }
        pop_list[[i]][[metric]] <- tab
      }
    }
  }
  pop_list
}
