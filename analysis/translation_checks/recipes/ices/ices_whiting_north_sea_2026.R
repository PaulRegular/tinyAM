assessment_id <- "ices_whiting_north_sea_2026"
source_data <- read_assessment(assessment_id, database)
with_estimates <- .prepare_stock(source_data)
reference <- with_estimates$comparison$comparison_outputs
predictions <- subset(source_data$outputs, measure == "predicted_catch" & age >= 6)
predicted_plus <- subset(reference, measure == "predicted_catch" & age >= 6)
predicted_totals <- tapply(predictions$value, predictions$year, sum)
official <- tinyAM::make_tam_ref(assessment_id, database = source_data)
recruits <- subset(reference, measure == "numbers_at_age" & year == 2026 & age == 0)
stopifnot(
  nrow(predicted_plus) == 48L,
  all(predicted_plus$age_group == "6+"),
  isTRUE(all.equal(predicted_plus$value, as.numeric(predicted_totals[as.character(predicted_plus$year)]))),
  identical(official$obs_pred$catch$obs, with_estimates$dat$obs$catch$obs),
  nrow(recruits) == 1L,
  isTRUE(all.equal(subset(official$pop$recruitment, year == 2026 & !is_proj)$est, recruits$value))
)

# The model must also be specified without the official estimates.
source_data$outputs <- source_data$outputs[0, ]
translated <- .prepare_stock(source_data)
stopifnot(isTRUE(all.equal(translated$spec, with_estimates$spec, check.environment = FALSE, tolerance = 0)))
dat <- translated$dat
par <- tinyAM::make_par(dat)

catch_1978 <- source_data$inputs[
  source_data$inputs$type == "catch" &
    source_data$inputs$measure == "numbers_at_age" &
    source_data$inputs$year == 1978,
]
older <- subset(source_data$inputs, type == "catch" & measure == "numbers_at_age" & age >= 6)
expected <- tapply(older$value, older$year, sum)
pooled <- subset(dat$obs$catch, age == 6 & year < 2026)
m_surface <- translated$obs$pop_covariates
m_2022 <- m_surface[m_surface$year == 2022, c("age", "M_assumption")]
survey_sd <- with(dat$obs$index, data.frame(
  survey, age_group = ifelse(age == 0, "0", ifelse(age <= 4, "1-4", "5-6+")),
  parameter = max.col(dat$sd_index_modmat)
))

stopifnot(
  tinyAM::check_tam_data(translated$obs),
  identical(translated$spec$years, 1978:2026),
  identical(translated$spec$ages, 0:6),
  translated$comparison$age_plus_group == 6,
  identical(dat$ages, 0:6),
  nrow(pooled) == 48L,
  isTRUE(all.equal(pooled$obs, as.numeric(expected[as.character(pooled$year)]))),
  all(is.na(dat$obs$catch$obs[dat$obs$catch$year == 2026])),
  nrow(dat$obs$index) == 509L,
  sum(dat$obs$index$age == 6) == 79L,
  nrow(translated$obs$catch) == 49L * 9L,
  nrow(translated$obs$index) == 509L,
  all(translated$obs$index$samp_time[
    translated$obs$index$survey == "IBTS-Q1"
  ] == .125),
  all(translated$obs$index$samp_time[
    translated$obs$index$survey == "IBTS-Q3"
  ] == .625),
  length(unique(translated$obs$index$q_key)) == 13L,
  translated$obs$catch$obs[
    translated$obs$catch$year == 1978 & translated$obs$catch$age == 0
  ] == catch_1978$value[catch_1978$age == 0],
  all(is.na(translated$obs$catch$obs[translated$obs$catch$year == 2026])),
  all(vapply(2023:2026, function(year) {
    m_year <- m_surface[m_surface$year == year, c("age", "M_assumption")]
    identical(
      m_year$M_assumption[match(m_2022$age, m_year$age)],
      m_2022$M_assumption
    )
  }, logical(1))),
  identical(dat$N_settings$process, "iid"),
  identical(dat$N_settings$init, "latent"),
  identical(dat$F_settings$process, "cor_rw"),
  identical(dat$F_settings$mean_ages, 2:5),
  identical(dat$M_settings$process, "off"),
  setequal(dat$obs_correlation$groups, c("index:IBTS-Q1", "index:IBTS-Q3")),
  length(par$log_sd_catch) == 3L,
  all(max.col(dat$sd_catch_modmat) == c(1, 2, 2, 2, 2, 2, 3)[dat$obs$catch$age + 1L]),
  length(par$log_sd_index) == 5L,
  nrow(unique(survey_sd)) == 5L,
  length(unique(survey_sd$parameter)) == 5L,
  isTRUE(all.equal(exp(dat$log_sd_index_supplied), dat$obs$index$relative_sd)),
  is.null(translated$spec$start_par),
  identical(dim(par$log_f), c(49L, 7L)),
  all(is.finite(unlist(par))),
  grepl("extended through 2026", paste(translated$background, collapse = " "))
)

cat("North Sea whiting translation structure passed.\n")
