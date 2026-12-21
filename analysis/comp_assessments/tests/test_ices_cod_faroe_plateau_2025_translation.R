root <- file.path("analysis", "comp_assessments")
source("analysis/comp_assessments/tests/helper_stock.R")
source(file.path(root, "R", "run_assessment.R"))
source(file.path(root, "R", "database_to_tam_obs.R"))

id <- "ices_cod_faroe_plateau_2025"
source_data <- read_assessment(id, read_database())
env <- .test_stock(source_data)

stopifnot(
  identical(env$years, 1959:2025),
  identical(env$ages, 1:10),
  is.null(env$fit),
  sum(is.finite(env$obs$catch$obs)) == 590L,
  sum(is.finite(env$obs$index$obs)) == 550L,
  setequal(unique(env$obs$index$survey), c("FO-GFS-Q3", "FO-GFS-Q1")),
  all(env$obs$index$samp_time[env$obs$index$survey == "FO-GFS-Q3"] == 0.65),
  all(env$obs$index$samp_time[env$obs$index$survey == "FO-GFS-Q1"] == 0.225),
  length(unique(env$obs$index$q_key[env$obs$index$survey == "FO-GFS-Q3"])) == 8L,
  length(unique(env$obs$index$q_key[env$obs$index$survey == "FO-GFS-Q1"])) == 8L,
  length(unique(env$obs$index$sd_block[env$obs$index$survey == "FO-GFS-Q3"])) == 2L,
  length(unique(env$obs$index$sd_block[env$obs$index$survey == "FO-GFS-Q1"])) == 2L,
  setequal(unique(env$obs$catch$sd_block), c("ages2_9", "age10_plus")),
  all(env$obs$pop_covariates$M_assumption == 0.2),
  env$age_plus_group == 10L,
  identical(env$comparison_aggregates, c("abundance", "biomass", "ssb")),
  env$comparison_definitions$F$status == "approximate"
)

prepared <- env$dat

stopifnot(
  ncol(prepared$process_sd$N$matrix) == 1L,
  ncol(prepared$process_sd$F$matrix) == 2L,
  prepared$F_settings$process == "cor_rw",
  identical(prepared$F_settings$state_index, c(0L, 1:6, 6L, 6L, 7L)),
  setequal(prepared$obs_correlation$groups, "index:FO-GFS-Q3"),
  all(is.finite(prepared$obs$catch$obs[is.finite(prepared$obs$catch$obs)])),
  all(is.finite(prepared$obs$index$obs[is.finite(prepared$obs$index$obs)]))
)

cat("Faroe Plateau cod tinyAM observation translation and preparation checks passed.\n")
