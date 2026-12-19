source("analysis/comp_assessments/tests/helper_stock.R")
source("analysis/comp_assessments/R/run_assessment.R")

database <- read_database()
assessment <- read_assessment("ices_haddock_faroe_2025", database)
env <- .test_stock(assessment)
model_data <- env$dat

stopifnot(
  is.null(env$fit),
  identical(env$years, 1957:2025),
  identical(env$ages, 1:10),
  nrow(env$obs$catch) == 690L,
  sum(env$obs$catch$obs == 0) == 41L,
  all(env$obs$catch$unit == "thousand fish"),
  all(env$obs$catch$relative_sd[env$obs$catch$year < 2025] == 1),
  isTRUE(all.equal(
    env$obs$catch$relative_sd[env$obs$catch$year == 2025],
    rep(sqrt(2), sum(env$obs$catch$year == 2025))
  )),
  model_data$F_settings$process == "cor_rw",
  identical(as.character(model_data$F_settings$age_blocks),
    c(as.character(1:8), "9-10", "9-10")),
  setequal(model_data$obs_correlation$groups, c("index:FO-GFS-Q1", "index:FO-GFS-Q3")),
  ncol(model_data$sd_catch_modmat) == 1L,
  ncol(model_data$q_modmat) == 13L,
  ncol(model_data$sd_index_modmat) == 4L,
  length(unique(env$obs$index$q_key)) == 13L,
  length(unique(env$obs$index$sd_group)) == 4L,
  all(env$obs$index$samp_time[env$obs$index$survey == "FO-GFS-Q3"] == 0.65),
  all(env$obs$index$samp_time[env$obs$index$survey == "FO-GFS-Q1"] == 0.225),
  length(unique(env$comparison_aggregates)) == 4L
)

cat("Faroe haddock 2025 tinyAM translation preparation checks passed.\n")
