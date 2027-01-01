source("analysis/comp_assessments/tests/helper_stock.R")
source("analysis/comp_assessments/R/run_assessment.R")

database <- read_database()
source_data <- read_assessment("ices_cod_western_baltic_2026", database)
translation <- .test_stock(source_data)

obs <- translation$obs
years <- translation$years
ages <- translation$ages

stopifnot(identical(translation$comparison_age_groups$F, list(`5-7+` = 5:7)),
          translation$comparison_definitions$F$status == "matched",
          translation$comparison_definitions$ssb$status == "matched")

native_index <- subset(source_data$inputs, type == "index" & measure == "numbers_at_age")
matched <- merge(obs$index, native_index, by = c("survey", "year", "age"))
outputs <- source_data$outputs

stopifnot(
  identical(years, 1985:2023),
  identical(ages, 1:7),
  nrow(obs$catch) == 273L,
  sum(is.finite(obs$catch$obs)) == 272L,
  is.na(subset(obs$catch, year == 2023 & age == 6)$obs),
  isTRUE(all.equal(subset(obs$catch, year == 2022 & age == 2)$obs, 197)),
  isTRUE(all.equal(subset(obs$weight, year == 2023 & age == 7)$obs, 5.352)),
  subset(source_data$inputs, type == "maturity" & age == 0)$value == 0,
  sum(outputs$measure == "fishing_mortality_at_age") == 210L,
  sum(outputs$measure == "Fbar") == 42L,
  !any(grepl("total_mortality", outputs$measure)),
  nrow(obs$index) == 138L,
  nrow(matched) == 138L,
  all(obs$index$unit == "native survey-index units"),
  isTRUE(all.equal(matched$obs, matched$value)),
  isTRUE(all.equal(matched$samp_time, matched$sampling_time)),
  setequal(unique(obs$index$survey), c("BITS Q1", "BITS Q4")),
  identical(as.integer(sort(unique(obs$index$year))), 2001:2023),
  identical(as.integer(sort(unique(obs$index$age))), 1:3),
  all(obs$index$samp_time[obs$index$survey == "BITS Q1"] == 0.1653494),
  all(obs$index$samp_time[obs$index$survey == "BITS Q4"] == 0.8477816),
  length(unique(obs$index$q_key)) == 6L,
  all(obs$maturity$spawn_time == 0),
  nrow(obs$pop_covariates) == length(years) * length(ages)
)

prepared <- translation$dat

stopifnot(
  identical(prepared$years, years),
  identical(prepared$ages, ages),
  prepared$N_settings$init == "exp",
  prepared$F_settings$process == "rw",
  identical(prepared$F_settings$state_index, c(1:5, 5L, 5L)),
  setequal(prepared$obs_correlation$groups, "index:BITS Q1"),
  prepared$M_settings$process == "off"
)

cat("Western Baltic cod 2026 restricted observations and model preparation passed.\n")
