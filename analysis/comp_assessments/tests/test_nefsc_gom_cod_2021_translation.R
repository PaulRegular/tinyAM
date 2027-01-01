source("analysis/comp_assessments/tests/helper_stock.R")
source("analysis/comp_assessments/R/run_assessment.R")

id <- "nefsc_gom_cod_2021_m02"
result <- run_assessment(id, fit = FALSE, silent = TRUE)
source_before <- result$source
stock <- .test_stock(source_before)
stopifnot(
  is.null(stock$fit),
  identical(as.integer(stock$years), 1982:2019),
  identical(as.integer(stock$ages), 1:9),
  tinyAM::check_tam_data(result$obs),
  nrow(result$obs$catch) == 38L * 9L,
  nrow(result$obs$weight) == 38L * 9L,
  nrow(result$obs$maturity) == 38L * 9L,
  setequal(unique(result$obs$index$survey), c("NEFSC spring", "NEFSC fall")),
  setequal(unique(result$obs$index$samp_time), c(0.25, 0.75)),
  all(abs(result$obs$catch$relative_sd - sqrt(log1p(0.05^2))) < 1e-12),
  all(result$obs$pop_covariates$M_assumption == 0.2),
  setequal(stock$comparison_outputs$measure,
           c("SSB", "recruitment", "numbers_at_age", "total_numbers", "total_biomass")),
  all(table(stock$comparison_outputs$year) == 8L),
  identical(stock$comparison_age_groups$N[["4+"]], 4:9),
  all(c("ssb", "abundance", "biomass") %in% stock$comparison_aggregates),
  identical(source_before$outputs, result$source$outputs),
  is.null(result$fit),
  result$diagnostics$status == "not_fitted"
)
settings <- stock$settings
dat <- stock$dat
stopifnot(
  nrow(dat$obs$catch) == nrow(result$obs$catch),
  identical(settings$M_settings$process, "off"),
  identical(settings$N_settings$init, "free"),
  identical(settings$F_settings$process, "off"),
  identical(as.integer(stock$obs$catch$F_period), findInterval(stock$obs$catch$year, c(1982, 1989, 2005))),
  identical(deparse(settings$F_settings$mu_form), deparse(~ rw(year) + logistic(age, by = F_period))),
  ncol(dat$sd_catch_modmat) == 1L,
  is.null(stock$warm_call),
  !"start_par" %in% names(stock$fit_call)
)
cat("NEFSC 2021 Gulf of Maine cod tinyAM observations, model preparation, and fit-disabled guard passed.\n")
