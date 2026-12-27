source_data <- read_assessment("nefsc_winter_flounder_gb_2022_vpa", database)
original_inputs <- source_data$inputs
translated <- .prepare_stock(source_data)
obs <- translated$obs
index <- obs$index
source_index <- subset(original_inputs,
  type == "index" & measure == "numbers_at_age" & survey %in% index$survey &
    year %in% translated$spec$years & age %in% translated$spec$ages)
index_key <- function(x) paste(x$survey, x$year, x$age)

tinyAM::check_tam_data(obs)

stopifnot(
  identical(translated$spec$years, 1982:2021),
  identical(translated$spec$ages, 1:7),
  translated$comparison$age_plus_group == 7L,
  sum(source_index$value == 0, na.rm = TRUE) == 99L,
  setequal(index_key(index), index_key(subset(source_index, value > 0))),
  nrow(index) == 741L,
  all(index$obs > 0),
  identical(as.integer(sort(unique(index$year))), 1982:2021),
  identical(as.integer(sort(unique(index$age))), 1:7),
  setequal(as.character(unique(index$survey)), c("DFO spring", "NEFSC fall", "NEFSC spring")),
  all(index$samp_time == 0),
  all(as.character(index$q_key) == as.character(interaction(index$survey, index$age, drop = TRUE))),
  identical(translated$spec$N_settings$process, "off"),
  identical(translated$spec$N_settings$init, "free"),
  identical(translated$spec$F_settings$process, "cor_rw"),
  identical(translated$spec$F_settings$age_breaks, c(1:4, 8)),
  identical(translated$spec$F_settings$mean_ages, 4:6),
  identical(translated$spec$catch_settings$sd_form[[2L]], quote(I(age >= 4))),
  ncol(translated$dat$sd_catch_modmat) == 2L,
  identical(translated$spec$M_settings$process, "off"),
  identical(translated$comparison$comparison_definitions$ssb$status, "approximate"),
  identical(translated$comparison$comparison_aggregates, "ssb"),
  identical(source_data$inputs, original_inputs)
)

cat("Georges Bank winter flounder translation checks passed.\n")
