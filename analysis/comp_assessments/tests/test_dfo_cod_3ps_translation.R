source("analysis/comp_assessments/tests/helper_stock.R")

record <- read_assessment("dfo_cod_3ps_2024", read_database())
stock <- .test_stock(record)
index <- stock$obs$index
p <- stock$obs$pop_covariates
condition <- subset(record$inputs,
  type == "covariate" & measure == "condition_index_for_mortality")
expected_times <- c(
  "DFO RV Spring" = 0.25, "ERHAPS" = 0.17, "GEAC" = 0.875,
  "Sentinel Gillnet" = 0.5, "Sentinel Line-trawl" = 0.5
)

stopifnot(
  is.null(stock$fit),
  !"start_par" %in% names(stock$spec),
  identical(stock$years, 1959:2024),
  identical(stock$ages, 2:14),
  setequal(index$survey, names(expected_times)),
  all(index$samp_time == expected_times[as.character(index$survey)]),
  nrow(p) == 66L * 13L,
  all(is.finite(p$M_condition)),
  all(p$M_condition == condition$value[match(p$year, condition$year)]),
  all(p$M_condition_age_2_5 == ifelse(p$age <= 5, p$M_condition, 0)),
  all(p$M_condition_age_6_plus == ifelse(p$age >= 6, p$M_condition, 0)),
  identical(stock$settings$N_settings$process, "iid"),
  identical(stock$settings$F_settings$process, "cor_rw"),
  setequal(stock$comparison_outputs$year, 2020:2024),
  identical(stock$comparison_aggregates, "ssb")
)
condition_design <- stats::model.matrix(stock$settings$M_settings$mu_form, data = p)
stopifnot(identical(
  grep("^M_condition_age_", colnames(condition_design), value = TRUE),
  c("M_condition_age_2_5", "M_condition_age_6_plus")
))

cat("3Ps survey timing, grouped condition effects and comparison window passed.\n")
