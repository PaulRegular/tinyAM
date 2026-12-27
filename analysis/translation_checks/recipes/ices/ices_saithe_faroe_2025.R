source_data <- read_assessment("ices_saithe_faroe_2025", database)
stock <- .prepare_stock(source_data)
prepared <- stock$dat
terminal <- subset(stock$obs$weight, year == 2025)
biology <- subset(source_data$outputs, type == "biology" & year == 2025)
stock_weight <- subset(biology, measure == "weight_at_age")
catch_weight <- subset(biology, measure == "catch_weight_at_age")
catch_input <- subset(source_data$inputs, type == "catch_weight" & measure == "weight_at_age")

stopifnot(
  identical(stock$spec$years, 1961:2025),
  identical(stock$spec$ages, 3:15),
  is.null(stock$fit),
  nrow(stock$obs$catch) == 845L,
  nrow(stock$obs$index) == 496L,
  stock$obs$catch$obs[stock$obs$catch$year == 1962 & stock$obs$catch$age == 3] == 562,
  stock$obs$catch$obs[stock$obs$catch$year == 1961 & stock$obs$catch$age == 4] == 379,
  all(stock$obs$catch$unit == "thousand fish"),
  sum(stock$obs$catch$obs == 0) == 28L,
  all(stock$obs$catch$relative_sd[stock$obs$catch$year < 2025] == 1),
  isTRUE(all.equal(
    stock$obs$catch$relative_sd[stock$obs$catch$year == 2025],
    rep(sqrt(2), sum(stock$obs$catch$year == 2025))
  )),
  identical(prepared$N_settings$init, "latent"),
  identical(prepared$R_settings$init, "latent"),
  identical(prepared$F_settings$state_index, c(1:9, rep(9L, 4))),
  setequal(prepared$obs_correlation$groups, c("index:SummerSurvey", "index:SpringSurvey")),
  ncol(prepared$sd_catch_modmat) == 1L,
  ncol(prepared$q_modmat) == 14L,
  ncol(prepared$sd_index_modmat) == 16L,
  length(unique(stock$obs$index$q_key)) == 14L,
  length(unique(stock$obs$index$sd_block)) == 16L,
  abs(stock$obs$index$obs[stock$obs$index$survey == "SummerSurvey" &
    stock$obs$index$year == 1996 & stock$obs$index$age == 3] - 0.001425) < 1e-12,
  abs(stock$obs$index$obs[stock$obs$index$survey == "SpringSurvey" &
    stock$obs$index$year == 1994 & stock$obs$index$age == 3] - 0.00118) < 1e-12,
  abs(stock$obs$index$obs[stock$obs$index$survey == "SummerSurvey" &
    stock$obs$index$year == 1997 & stock$obs$index$age == 3] - 0.006105) < 1e-12,
  abs(stock$obs$index$obs[stock$obs$index$survey == "SpringSurvey" &
    stock$obs$index$year == 1994 & stock$obs$index$age == 4] - 0.0082) < 1e-12,
  all(stock$obs$index$samp_time[stock$obs$index$survey == "SummerSurvey"] == 0.65),
  all(stock$obs$index$samp_time[stock$obs$index$survey == "SpringSurvey"] == 0.225),
  all(stock$obs$pop_covariates$M_assumption == 0.2),
  all(is.finite(stock$obs$weight$obs)),
  setequal(terminal$age, stock$spec$ages),
  isTRUE(all.equal(terminal$obs, stock_weight$value[match(terminal$age, stock_weight$age)])),
  setequal(catch_input$year, 1961:2024),
  all(is.finite(catch_input$value)),
  all(is.finite(catch_weight$value[match(stock$spec$ages, catch_weight$age)])),
  stock$comparison$age_plus_group == 15L,
  identical(stock$comparison$comparison_aggregates,
    c("abundance", "biomass", "ssb", "recruitment", "F_bar")),
  stock$comparison$comparison_definitions$F$status == "approximate",
  stock$comparison$comparison_definitions$F_bar$status == "approximate",
  grepl("shared translated", stock$comparison$comparison_definitions$ssb$definition, fixed = TRUE),
  grepl("Population-weighted", stock$comparison$comparison_definitions$F_bar$definition, fixed = TRUE)
)

native_index <- source_data$outputs[
  source_data$outputs$type == "index" &
    source_data$outputs$measure == "predicted_index",
  , drop = FALSE
]
dashboard_index <- stock$comparison$comparison_outputs[
  stock$comparison$comparison_outputs$type == "index" &
    stock$comparison$comparison_outputs$measure == "predicted_index",
  , drop = FALSE
]
stopifnot(
  nrow(dashboard_index) == nrow(native_index),
  all(dashboard_index$unit == "thousand fish per effort-hour"),
  isTRUE(all.equal(dashboard_index$value, native_index$value * 0.001)),
  isTRUE(all.equal(dashboard_index$se, native_index$se * 0.001)),
  isTRUE(all.equal(dashboard_index$lwr, native_index$lwr * 0.001)),
  isTRUE(all.equal(dashboard_index$upr, native_index$upr * 0.001)),
  isTRUE(all.equal(source_data$outputs$value[
    source_data$outputs$type == "index" &
      source_data$outputs$measure == "predicted_index"
  ], native_index$value))
)

native_q <- source_data$outputs[
  source_data$outputs$type == "catchability" &
    source_data$outputs$measure == "q",
  , drop = FALSE
]
dashboard_q <- stock$comparison$comparison_outputs[
  stock$comparison$comparison_outputs$type == "catchability" &
    stock$comparison$comparison_outputs$measure == "q",
  , drop = FALSE
]
stopifnot(
  nrow(dashboard_q) == nrow(native_q),
  all(dashboard_q$unit == "per effort-hour"),
  isTRUE(all.equal(dashboard_q$value, native_q$value * 0.001)),
  isTRUE(all.equal(dashboard_q$se, native_q$se * 0.001)),
  isTRUE(all.equal(dashboard_q$lwr, native_q$lwr * 0.001)),
  isTRUE(all.equal(dashboard_q$upr, native_q$upr * 0.001)),
  isTRUE(all.equal(source_data$outputs$value[
    source_data$outputs$type == "catchability" &
      source_data$outputs$measure == "q"
  ], native_q$value))
)

cat("Faroe saithe 2025 tinyAM translation preparation checks passed.\n")
