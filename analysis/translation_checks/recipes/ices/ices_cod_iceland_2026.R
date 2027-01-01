source_data <- read_assessment("ices_cod_iceland_2026", database)
stock <- .prepare_stock(source_data)
prepared <- stock$dat

stopifnot(
  identical(stock$spec$years, 1955:2026),
  identical(stock$spec$ages, 3:14),
  is.null(stock$fit),
  sum(is.finite(stock$obs$catch$obs)) == 852L,
  all(is.na(stock$obs$catch$obs[stock$obs$catch$year == 2026])),
  nrow(stock$obs$index) == 823L,
  !any(stock$obs$index$survey == "IS-SMH" & stock$obs$index$age == 14),
  !any(stock$obs$index$survey == "IS-SMH" & stock$obs$index$year == 2011),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "IS-SMB"] == 0.2),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "IS-SMH"] == 0.8),
  length(unique(stock$obs$index$q_key)) == 23L,
  setequal(unique(stock$obs$index$sd_block), c("IS-SMB", "IS-SMH")),
  all(stock$obs$pop_covariates$M_assumption == 0.2),
  all(stock$obs$weight$obs > 0),
  is.null(stock$comparison$age_plus_group),
  stock$comparison$comparison_definitions$ssb$status == "approximate"
)

stopifnot(
  identical(prepared$F_settings$process, "cor_rw"),
  length(prepared$obs_correlation$groups) == 2L,
  identical(prepared$years, stock$spec$years),
  identical(prepared$ages, stock$spec$ages),
  all(is.finite(prepared$obs$catch$obs) | is.na(prepared$obs$catch$obs)),
  all(is.finite(prepared$obs$index$obs) | is.na(prepared$obs$index$obs)),
  all(prepared$obs$index$obs >= 0)
)

cat("Icelandic cod tinyAM observation conversion and model preparation checks passed.\n")
