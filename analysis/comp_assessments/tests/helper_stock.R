pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
if (!exists(".assessment_script", mode = "function")) {
  source("analysis/comp_assessments/R/translation_registry.R")
}

.test_stock <- function(source_record, ..., script = NULL) {
  e <- new.env(parent = globalenv())
  e$source <- source_record
  e$do_fit <- FALSE
  e$silent <- TRUE
  e$translation_tier <- .assessment_translation(source_record$assessment$assessment_id[[1]])$tier[[1]]
  list2env(list(...), e)
  path <- .assessment_script(source_record$assessment$assessment_id[[1]])
  if (!is.null(script)) path <- script
  sys.source(path, e)
  calls <- list()
  walk <- function(x) {
    if (missing(x) || !is.call(x)) {
      return(invisible(NULL))
    }
    if (identical(x[[1]], quote(tinyAM::fit_tam)) ||
        identical(x[[1]], quote(tinyAM::fit_translation))) calls[[length(calls) + 1L]] <<- x
    for (z in as.list(x)[-1]) walk(z)
  }
  for (x in parse(path)) walk(x)
  call <- calls[[length(calls)]]
  if (identical(call[[1]], quote(tinyAM::fit_translation))) {
    stopifnot(inherits(e$spec, "tam_translation"), identical(call[[2]], quote(spec)))
    out <- as.list(e)
    out$fit_call <- call
    out$dat <- do.call(tinyAM::prepare_tam, unclass(e$spec))
    out$settings <- e$spec[endsWith(names(e$spec), "_settings")]
    return(out)
  }
  call[[1]] <- quote(tinyAM::prepare_tam)
  call <- as.call(Filter(function(x) !identical(x, quote(...)), as.list(call)))
  call$silent <- call$start_par <- NULL
  e$dat <- eval(call, e)
  out <- as.list(e)
  out$fit_call <- calls[[length(calls)]]
  out$warm_call <- if (length(calls) > 1L) calls[[1L]] else NULL
  settings <- as.list(call)[intersect(
    names(call),
    c("N_settings", "R_settings", "F_settings", "M_settings", "catch_settings", "index_settings", "covariate_settings")
  )]
  out$settings <- lapply(settings, eval, envir = e)
  out
}
