pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
if (!exists(".assessment_stock", mode = "function")) {
  source("analysis/comp_assessments/R/run_assessment.R")
}

# Check the modeled age distribution against the female component of joint-sex samples.
.test_female_shares <- function(inputs, data) {
  for (stream in c("catch", "index")) {
    obs <- data[[stream]]
    obs <- obs[is.finite(obs$obs), ]
    p <- subset(inputs, type == stream & measure == "proportion_at_age" & sex == "female")
    expected <- p$value[match(paste(obs$year, obs$age), paste(p$year, p$age))]
    shares <- function(x) x / ave(x, obs$year, FUN = sum)
    stopifnot(nrow(obs) > 0, !anyNA(expected), isTRUE(all.equal(shares(obs$obs), shares(expected))))
  }
}

.test_stock <- function(source_record, ..., script = NULL) {
  entry <- .assessment_translation(source_record$assessment$assessment_id[[1]])
  if (is.null(script) && is.na(entry$script)) {
    stock <- .assessment_stock(source_record, do_fit = FALSE, silent = TRUE, ...)
    if (inherits(stock$error, "error")) stop(stock$error)
    out <- as.list(stock$env)
    args <- out$spec[intersect(names(out$spec), names(formals(tinyAM::prepare_tam)))]
    out$dat <- do.call(tinyAM::prepare_tam, args)
    out$settings <- out$spec[endsWith(names(out$spec), "_settings")]
    return(out)
  }
  e <- new.env(parent = globalenv())
  e$source <- source_record
  e$do_fit <- FALSE
  e$silent <- TRUE
  e$translation_tier <- entry$tier
  list2env(list(...), e)
  path <- entry$script
  if (!is.null(script)) path <- script
  sys.source(path, e)
  calls <- list()
  walk <- function(x) {
    if (missing(x) || !is.call(x)) {
      return(invisible(NULL))
    }
    if (identical(x[[1]], quote(tinyAM::fit_tam))) calls[[length(calls) + 1L]] <<- x
    for (z in as.list(x)[-1]) walk(z)
  }
  for (x in parse(path)) walk(x)
  call <- calls[[length(calls)]]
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
