source("analysis/comp_assessments/R/run_assessment.R")
database <- read_database()
root <- file.path("analysis", "comp_assessments")
source_data <- database$inputs
outputs <- database$outputs
assessments <- database$assessments
assumptions <- database$assumptions
id <- "dfo_cod_3ps_2024"
script_path <- .assessment_script(id)
fit_guard <- tail(parse(file = script_path), 1L)[[1L]]
stopifnot(
  identical(fit_guard[[1L]], as.name("if")),
  identical(fit_guard[[2L]], quote(do_fit))
)
fit_assignment <- tail(as.list(fit_guard[[3L]]), 1L)[[1L]]
fit_call <- fit_assignment[[3L]]
stopifnot(
  identical(fit_assignment[[1L]], as.name("<-")),
  identical(fit_assignment[[2L]], quote(fit)),
  identical(fit_call[[1L]], quote(tinyAM::fit_tam)),
  !"start_par" %in% names(fit_call)
)

source_record <- list(
  assessment = assessments[assessments$assessment_id == id, , drop = FALSE],
  inputs = source_data[source_data$assessment_id == id, , drop = FALSE],
  outputs = outputs[outputs$assessment_id == id, , drop = FALSE],
  assumptions = assumptions[assumptions$assessment_id == id, , drop = FALSE]
)
env <- new.env(parent = globalenv())
env$source <- source_record
env$do_fit <- FALSE
env$silent <- TRUE
env$print_sources <- function(...) character()
env$database_to_tam_obs <- function(assessment_id, inputs, years, ages,
                                    sampling_times, surveys, assumptions) {
  env$converter_call <- list(
    assessment_id = assessment_id, years = years, ages = ages,
    sampling_times = sampling_times, surveys = surveys
  )
  list(pop_covariates = expand.grid(year = years, age = ages))
}
sys.source(script_path, envir = env)
expected_times <- c(
  "DFO RV Spring" = 0.25, "ERHAPS" = 0.17, "GEAC" = 0.875,
  "Sentinel Gillnet" = 0.5, "Sentinel Line-trawl" = 0.5
)
stopifnot(
  identical(env$converter_call$years, 1959:2024),
  identical(env$converter_call$ages, 2:14),
  identical(env$converter_call$surveys, names(expected_times)),
  identical(env$converter_call$sampling_times, expected_times),
  nrow(env$obs$pop_covariates) == 66L * 13L,
  all(is.finite(env$obs$pop_covariates$M_condition)),
  identical(eval(fit_call$N_settings, env)$process, "iid"),
  identical(eval(fit_call$F_settings, env)$process, "cor_rw"),
  all(env$obs$pop_covariates$M_condition_age_2_5[
    env$obs$pop_covariates$age >= 6
  ] == 0),
  all(env$obs$pop_covariates$M_condition_age_6_plus[
    env$obs$pop_covariates$age <= 5
  ] == 0),
  all(env$obs$pop_covariates$M_condition_age_2_5[
    env$obs$pop_covariates$age <= 5
  ] == env$obs$pop_covariates$M_condition[
    env$obs$pop_covariates$age <= 5
  ]),
  all(env$obs$pop_covariates$M_condition_age_6_plus[
    env$obs$pop_covariates$age >= 6
  ] == env$obs$pop_covariates$M_condition[
    env$obs$pop_covariates$age >= 6
  ]),
  setequal(unique(env$comparison_outputs$year), 2020:2024),
  !any(env$comparison_outputs$year == 2025),
  identical(env$comparison_aggregates, "ssb"),
  is.null(env$fit)
)
condition_design <- stats::model.matrix(
  eval(fit_call$M_settings, env)$mu_form,
  data = env$obs$pop_covariates
)
stopifnot(identical(
  grep("^M_condition_age_", colnames(condition_design), value = TRUE),
  c("M_condition_age_2_5", "M_condition_age_6_plus")
))

cat("3Ps translation recipe years, ages, IID N process, grouped condition effects, comparison window, and fit guard passed.\n")
