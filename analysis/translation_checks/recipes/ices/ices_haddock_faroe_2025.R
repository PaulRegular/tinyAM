assessment <- read_assessment("ices_haddock_faroe_2025", database)
stock <- .prepare_stock(assessment)
model_data <- stock$dat

stopifnot(
  is.null(stock$fit),
  identical(stock$spec$years, 1957:2025),
  identical(stock$spec$ages, 1:10),
  nrow(stock$obs$catch) == 690L,
  sum(stock$obs$catch$obs == 0) == 41L,
  all(stock$obs$catch$unit == "thousand fish"),
  all(stock$obs$catch$relative_sd[stock$obs$catch$year < 2025] == 1),
  isTRUE(all.equal(
    stock$obs$catch$relative_sd[stock$obs$catch$year == 2025],
    rep(sqrt(2), sum(stock$obs$catch$year == 2025))
  )),
  model_data$F_settings$process == "cor_rw",
  identical(as.character(model_data$F_settings$age_blocks),
    c(as.character(1:8), "9-10", "9-10")),
  setequal(model_data$obs_correlation$groups, c("index:FO-GFS-Q1", "index:FO-GFS-Q3")),
  ncol(model_data$sd_catch_modmat) == 1L,
  ncol(model_data$q_modmat) == 13L,
  ncol(model_data$sd_index_modmat) == 4L,
  length(unique(stock$obs$index$q_key)) == 13L,
  length(unique(stock$obs$index$sd_group)) == 4L,
  all(stock$obs$index$samp_time[stock$obs$index$survey == "FO-GFS-Q3"] == 0.65),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "FO-GFS-Q1"] == 0.225),
  length(unique(stock$comparison$comparison_aggregates)) == 4L
)

cat("Faroe haddock 2025 tinyAM translation preparation checks passed.\n")
