source("analysis/comp_assessments/tests/helper_stock.R")
root <- file.path("analysis", "comp_assessments")
source(file.path(root, "R", "run_assessment.R"))
source(file.path(root, "R", "database_to_tam_obs.R"))

assessment_id <- "jrn_afwg_haddock_northeast_arctic_2026"
source_data <- read_assessment(assessment_id, read_database())
env <- .test_stock(source_data)
prepared <- env$dat
index_counts <- table(env$obs$index$survey)
q_counts <- tapply(env$obs$index$q_key, env$obs$index$survey,
  function(x) length(unique(x)))
expected_counts <- c(
  "RU-BTr-Q4" = 130L, "BS-NoRU-Q1(Aco)" = 198L,
  "BS-NoRu-Q1(BTr)" = 230L, "FLT007:Eco-NoRu-Q3(Btr)" = 120L
)
expected_times <- c(
  "RU-BTr-Q4" = 0.95, "BS-NoRU-Q1(Aco)" = 0.133,
  "BS-NoRu-Q1(BTr)" = 0.133, "FLT007:Eco-NoRu-Q3(Btr)" = 0.7
)

stopifnot(
  is.null(env$fit),
  identical(env$years, 1950:2026),
  identical(env$ages, 3:13),
  nrow(env$obs$catch) == 847L,
  nrow(env$obs$index) == 678L,
  all(index_counts[names(expected_counts)] == expected_counts),
  identical(sort(names(index_counts)), sort(names(expected_times))),
  all(vapply(names(expected_times), function(survey) {
    all(env$obs$index$samp_time[env$obs$index$survey == survey] == expected_times[[survey]])
  }, logical(1))),
  identical(as.integer(q_counts[names(expected_times)]), c(2L, 3L, 3L, 2L)),
  all(is.finite(env$obs$pop_covariates$M_assumption)),
  all(env$obs$pop_covariates$M_assumption[env$obs$pop_covariates$age >= 7] == 0.2),
  identical(levels(env$obs$catch$catch_sd_group), c("age3", "age4plus")),
  identical(levels(env$obs$catch$F_sd_group), c("age3", "age4plus")),
  ncol(prepared$process_sd$F$matrix) == 2L,
  identical(prepared$F_settings$mean_ages, 4:7),
  env$age_plus_group == 13L,
  identical(env$comparison_aggregates, "ssb"),
  identical(prepared$N_settings$init, "latent"),
  identical(prepared$R_settings$init, "latent"),
  identical(prepared$F_settings$state_index, c(1:5, rep(6L, 6))),
  length(prepared$obs_correlation$groups) == 4L
)

cat("JRN-AFWG Northeast Arctic haddock translation preparation passed.\n")
