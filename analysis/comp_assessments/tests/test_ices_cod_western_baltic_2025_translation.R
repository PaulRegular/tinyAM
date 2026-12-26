source("analysis/comp_assessments/tests/helper_stock.R")

database <- read_database()
source_data <- read_assessment("ices_cod_western_baltic_2025", database)
translation <- .test_stock(source_data)

obs <- translation$obs
years <- translation$years
ages <- translation$ages

stopifnot(identical(translation$comparison_age_groups$F, list(`5-7` = 5:7)))
f <- subset(translation$comparison_outputs, measure == "fishing_mortality_at_age")
stopifnot(!any(f$age == 0, na.rm = TRUE), sum(f$age_group == "5-7", na.rm = TRUE) == 41L)
catch <- obs$catch
index <- obs$index
counts <- subset(source_data$inputs, type == "catch" & measure == "numbers_at_age")
matched <- merge(catch, counts, by = c("year", "age"))

stopifnot(
  identical(years, 1985:2025),
  identical(ages, 0:7),
  sum(is.finite(catch$obs)) == 277L,
  nrow(matched) == 277L,
  all(catch$unit == "thousand fish"), all(counts$unit == "thousand fish"),
  isTRUE(all.equal(matched$obs, matched$value)),
  sum(translation$comparison_outputs$measure == "Fbar") == 41L,
  !any(grepl("total_mortality", translation$comparison_outputs$measure)),
  nrow(index) == 263L,
  all(index$unit == "native survey-index units"),
  setequal(unique(index$survey), c("BITS Q4", "BITS Q1", "FEJUCS")),
  all(index$samp_time[index$survey == "BITS Q4"] == 0.8477816),
  all(index$samp_time[index$survey == "BITS Q1"] == 0.1653494),
  all(index$samp_time[index$survey == "FEJUCS"] == 0.85),
  sum(catch$year == 2023L & catch$age == 7L & is.finite(catch$obs)) == 1L,
  all(catch$sd_block[catch$age == 1L] == "age1"),
  all(catch$sd_block[catch$age >= 2L] == "age2plus"),
  length(unique(index$q_key)) == 10L,
  all(!is.na(index$sd_block)),
  nrow(obs$pop_covariates) == length(years) * length(ages),
  setequal(levels(obs$catch$f_age_group), c("age0", "age1", "age2", "age3_4", "age5plus")),
  all(obs$maturity$spawn_time == 0)
)

prepared <- translation$dat
stopifnot(
  inherits(translation$spec, "tam_translation"), is.null(translation$fit),
  identical(prepared$years, years),
  identical(prepared$ages, ages),
  prepared$N_settings$process == "iid", prepared$N_settings$init == "exp",
  prepared$R_settings$process == "iid",
  prepared$F_settings$process == "iid",
  identical(prepared$F_settings$mean_ages, 3:5),
  ncol(prepared$F_modmat) == 5L, ncol(prepared$q_modmat) == 10L,
  prepared$M_settings$process == "off"
)

cat("Western Baltic cod tinyAM observations and model preparation passed.\n")
