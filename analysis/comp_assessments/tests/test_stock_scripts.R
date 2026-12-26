source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")
database <- read_database()
# The study includes all twelve reviewed cases, even those blocked before fitting.
blocked <- c("dfo_herring_sog_2025", "afsc_cod_ai_2024", "afsc_arrowtooth_flounder_bsai_2022",
             "dfo_pop_bc_2023", "dfo_petrale_bc_2024")
reviewed <- c(blocked, "afsc_alaska_plaice_bsai_2024", "afsc_northern_rock_sole_ebs_2024",
  "afsc_pollock_ai_2024", "afsc_pop_bsai_2024", "afsc_yellowfin_sole_ebs_2024",
  "ices_saithe_north_sea_2026", "nefsc_summer_flounder_2018")
curated <- assessment_translations("curated")$assessment_id
packaged <- subset(tinyAM::list_translations("curated"), status == "available")$assessment_id
stopifnot(all(packaged %in% curated))
stopifnot(all(reviewed %in% curated),
  !any(reviewed %in% assessment_translations("preliminary")$assessment_id))
for (id in curated) {
  record <- read_assessment(id, database)
  original <- record
  if (id %in% blocked) {
    spec <- .assessment_stock(record, do_fit = FALSE, silent = TRUE)
    result <- run_assessment(id, database, fit = FALSE)
    expected <- if (id == "dfo_petrale_bc_2024") "on hold" else "blocked"
    stopifnot(inherits(spec$error, "error"), grepl(expected, conditionMessage(spec$error)),
      result$diagnostics$translation_tier == "curated",
      identical(record, original), is.null(spec$env$obs), is.null(spec$env$fit),
      is.null(spec$env$fit_model), result$diagnostics$status == "translation_failed",
      is.null(result$fit), is.null(result$obs))
    next
  }
  stock <- .test_stock(record)
  stopifnot(
    identical(record, original), is.null(stock$fit), inherits(stock$obs, "tam_data"),
    isTRUE(tinyAM::check_tam_data(stock$obs)),
    is.null(stock$settings$settings)
  )
  if (id %in% packaged) {
    direct <- tinyAM::translate_assessment(id, database = database)
    stopifnot(inherits(stock$spec, "tam_translation"),
      identical(stock$years, direct$years), identical(stock$ages, direct$ages),
      isTRUE(all.equal(stock$obs, direct$data, check.environment = FALSE, tolerance = 0)))
  } else {
    stopifnot(is.call(stock$fit_call), identical(stock$fit_call[[1]], quote(tinyAM::fit_tam)))
  }
  # Script variables must stay local when the runner loads another stock.
  result <- run_assessment(id, database, fit = FALSE)
  stopifnot(
    result$diagnostics$status == "not_fitted",
    result$diagnostics$translation_tier == "curated",
    is.null(result$settings), is.null(result$fit),
    isTRUE(all.equal(result$obs, stock$obs))
  )
}
stopifnot(!exists("warm_fit", inherits = FALSE))

# Run the interactive setup with fitting disabled, in a separate workspace.
interactive_env <- new.env(parent = globalenv())
for (statement in parse("analysis/comp_assessments/scripts/run_stock.R")) {
  if (is.call(statement) && identical(statement[[1]], quote(`<-`)) &&
    identical(statement[[2]], quote(do_fit))) {
    statement[[3]] <- FALSE
  }
  eval(statement, interactive_env)
}
stopifnot(
  is.null(interactive_env$fit), is.list(interactive_env$obs),
  length(interactive_env$background) > 0L,
  identical(interactive_env$source$assessment$assessment_id, interactive_env$assessment_id)
)
cat("Top-level stock scripts and fitting-disabled isolation passed.\n")

# Loading another stock must clear absent comparison options, including in the workspace.
interactive_env$comparison_age_groups <- list(N = list(stale = 999))
interactive_env$spec <- "previous translation"
for (statement in parse("analysis/comp_assessments/scripts/run_stock.R")) {
  if (is.call(statement) && identical(statement[[1]], quote(`<-`))) {
    if (identical(statement[[2]], quote(do_fit))) statement[[3]] <- FALSE
    if (identical(statement[[2]], quote(assessment_id))) statement[[3]] <- "afsc_cod_goa_2026"
  }
  eval(statement, interactive_env)
}
stopifnot(
  interactive_env$assessment$assessment_id == "afsc_cod_goa_2026",
  is.null(interactive_env$assessment$comparison$comparison_age_groups),
  is.null(interactive_env$comparison_age_groups),
  is.null(interactive_env$spec),
  interactive_env$assessment$comparison$age_plus_group == 10,
  is.null(interactive_env$fit)
)
