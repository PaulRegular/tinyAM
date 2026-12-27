id <- "ices_cod_faroe_plateau_2025"
source_data <- read_assessment(id, database)
stock <- .prepare_stock(source_data)

stopifnot(
  identical(stock$spec$years, 1959:2025),
  identical(stock$spec$ages, 1:10),
  is.null(stock$fit),
  sum(is.finite(stock$obs$catch$obs)) == 590L,
  sum(is.finite(stock$obs$index$obs)) == 550L,
  setequal(unique(stock$obs$index$survey), c("FO-GFS-Q3", "FO-GFS-Q1")),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "FO-GFS-Q3"] == 0.65),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "FO-GFS-Q1"] == 0.225),
  length(unique(stock$obs$index$q_key[stock$obs$index$survey == "FO-GFS-Q3"])) == 8L,
  length(unique(stock$obs$index$q_key[stock$obs$index$survey == "FO-GFS-Q1"])) == 8L,
  length(unique(stock$obs$index$sd_block[stock$obs$index$survey == "FO-GFS-Q3"])) == 2L,
  length(unique(stock$obs$index$sd_block[stock$obs$index$survey == "FO-GFS-Q1"])) == 2L,
  setequal(unique(stock$obs$catch$sd_block), c("ages2_9", "age10_plus")),
  all(stock$obs$pop_covariates$M_assumption == 0.2),
  stock$comparison$age_plus_group == 10L,
  identical(stock$comparison$comparison_aggregates, c("abundance", "biomass", "ssb")),
  stock$comparison$comparison_definitions$F$status == "approximate"
)

prepared <- stock$dat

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
