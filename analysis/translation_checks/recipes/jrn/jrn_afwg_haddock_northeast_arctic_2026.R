assessment_id <- "jrn_afwg_haddock_northeast_arctic_2026"
source_data <- read_assessment(assessment_id, database)
stock <- .prepare_stock(source_data)
prepared <- stock$dat
index_counts <- table(stock$obs$index$survey)
q_counts <- tapply(stock$obs$index$q_key, stock$obs$index$survey,
  function(x) length(unique(x)))
expected_counts <- c(
  "RU-BTr-Q4" = 130L, "BS-NoRU-Q1(Aco)" = 198L,
  "BS-NoRu-Q1(BTr)" = 230L, "FLT007:Eco-NoRu-Q3(Btr)" = 120L
)
expected_times <- c(
  "RU-BTr-Q4" = 0.95, "BS-NoRU-Q1(Aco)" = 0.133,
  "BS-NoRu-Q1(BTr)" = 0.133, "FLT007:Eco-NoRu-Q3(Btr)" = 0.7
)

stopifnot(
  is.null(stock$fit),
  identical(stock$spec$years, 1950:2026),
  identical(stock$spec$ages, 3:13),
  nrow(stock$obs$catch) == 847L,
  nrow(stock$obs$index) == 678L,
  all(index_counts[names(expected_counts)] == expected_counts),
  identical(sort(names(index_counts)), sort(names(expected_times))),
  all(vapply(names(expected_times), function(survey) {
    all(stock$obs$index$samp_time[stock$obs$index$survey == survey] == expected_times[[survey]])
  }, logical(1))),
  identical(as.integer(q_counts[names(expected_times)]), c(2L, 3L, 3L, 2L)),
  all(is.finite(stock$obs$pop_covariates$M_assumption)),
  all(stock$obs$pop_covariates$M_assumption[stock$obs$pop_covariates$age >= 7] == 0.2),
  identical(levels(stock$obs$catch$catch_sd_group), c("age3", "age4plus")),
  identical(levels(stock$obs$catch$F_sd_group), c("age3", "age4plus")),
  ncol(prepared$process_sd$F$matrix) == 2L,
  identical(prepared$F_settings$mean_ages, 4:7),
  stock$comparison$age_plus_group == 13L,
  identical(stock$comparison$comparison_aggregates, "ssb"),
  identical(prepared$N_settings$init, "latent"),
  identical(prepared$R_settings$init, "latent"),
  identical(prepared$F_settings$state_index, c(1:5, rep(6L, 6))),
  length(prepared$obs_correlation$groups) == 4L
)

cat("JRN-AFWG Northeast Arctic haddock translation preparation passed.\n")
