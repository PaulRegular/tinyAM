source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")
record <- read_assessment("afsc_pollock_ai_2024")
before <- record
stock <- .test_stock(record)
stopifnot(identical(record, before), is.null(stock$fit),
  identical(stock$years, 1978:2018), identical(stock$ages, 1:15),
  all(stock$obs$maturity$spawn_time == 2 / 12),
  all(stock$obs$index$samp_time == .5),
  all(stock$obs$catch$sel_age == pmin(stock$obs$catch$age, 8)),
  identical(stock$settings$F_settings$age_breaks, c(1:8, 16)),
  all(abs(stock$dat$log_mu_supplied_m - log(0.2 / sqrt(1 + 0.2^2))) < 1e-12),
  length(stock$dat$M_terms) == 1L, stock$dat$M_terms[[1L]]$sd == sqrt(log1p(0.2^2)),
  stock$settings$R_settings$sd == 0.6, stock$settings$R_settings$process == "iid",
  ncol(stock$dat$q_modmat) == 4L,
  all(stock$dat$q_modmat[stock$dat$obs$index$age >= 5, ] == 0),
  !"start_par" %in% names(stock$fit_call),
  stock$obs$maturity$obs[stock$obs$maturity$year == 1978 & stock$obs$maturity$age == 4] == .269 * .5,
  stock$obs$weight$obs[stock$obs$weight$year == 1978 & stock$obs$weight$age == 1] == .080)
cat("AI pollock preparation, source preservation, biology and initialization passed.\n")
