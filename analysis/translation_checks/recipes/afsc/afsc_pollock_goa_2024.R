source_data <- read_assessment("afsc_pollock_goa_2024", database)
translated <- .prepare_stock(source_data)
obs <- translated$obs

tinyAM::check_tam_data(obs)
stopifnot(
  any(is.finite(obs$catch$obs[obs$catch$age == 1])),
  any(is.finite(obs$catch$obs[obs$catch$age == 2])),
  all(is.na(obs$catch$obs[obs$catch$year < 1975]))
)
shelikof <- obs$index$survey == "Shelikof winter acoustic"
stopifnot(
  !any(shelikof & obs$index$age == 3),
  any(is.finite(obs$index$obs[shelikof & obs$index$age >= 4]))
)

dat <- translated$dat
stopifnot(
  identical(dat$years, translated$spec$years),
  identical(dat$ages, translated$spec$ages)
)

cw <- subset(source_data$inputs, type == "catch_weight" & measure == "weight_at_age")
grid <- expand.grid(year = dat$years, age = dat$ages)
key <- function(x) paste(x$year, x$age)
stopifnot(
  identical(deparse(translated$spec$catch_settings$sd_form), "~1"),
  qr(dat$q_modmat)$rank == ncol(dat$q_modmat),
  !any(grepl("^adfg_q_", names(obs$index))),
  nrow(cw) == 55 * 10, all(cw$unit == "kg"),
  identical(as.vector(dat$W_catch), cw$value[match(key(grid), key(cw))]),
  !identical(dat$W, dat$W_catch)
)

# Use shared age-pattern curves, deterministic survival and bounded q.
stopifnot(
  identical(translated$spec$N_settings$process, "off"),
  identical(translated$spec$N_settings$init, "exp"),
  identical(translated$spec$F_settings$process, "cor_ar1"),
  identical(translated$spec$index_settings$q_link, "logit"),
  all(c("survey", "sel_age", "survey_type", "environmental_effect", "year", "adfg_indicator") %in%
    all.vars(translated$spec$index_settings$q_form)),
  ncol(dat$q_mono_modmat) == 0L
)
q_form_text <- gsub(" ", "", paste(
  deparse(translated$spec$index_settings$q_form), collapse = ""
))
stopifnot(
  grepl("logistic(sel_age,by=survey_type)", q_form_text, fixed = TRUE),
  grepl("rw(year,by=adfg_indicator)", q_form_text, fixed = TRUE)
)
shelikof_rows <- dat$obs$index$survey == "Shelikof winter acoustic"
shelikof_term <- dat$covariate_terms$q[[1L]]
environment <- dat$covariates$environmental_effect
adfg_rw <- Filter(function(term) term$type == "rw", dat$q_terms)[[1L]]
stopifnot(
  identical(shelikof_term$name, "environmental_effect"),
  identical(shelikof_term$rows, which(shelikof_rows)),
  identical(environment$process, "ar1"), environment$mean == 0,
  sum(is.finite(environment$obs)) == 40L,
  all(environment$obs_sd[is.finite(environment$obs)] == .02),
  identical(adfg_rw$groups[[1L]]$levels, 1990:2024)
)
par <- tinyAM::make_par(dat)
stopifnot("logit_q" %in% names(par), !"log_n" %in% names(par))
reported <- RTMB::MakeADFun(function(p) tinyAM::nll_fun(p, dat), par,
  silent = TRUE
)$report()
stopifnot(
  all(is.finite(reported$N)),
  all(is.finite(exp(reported$log_q_obs))),
  all(exp(reported$log_q_obs) > 0 & exp(reported$log_q_obs) < 1),
  length(unique(round(exp(reported$log_q_obs), 8))) > 1L
)
acoustic <- obs$index$survey %in% c(
  "Shelikof winter acoustic", "Summer acoustic"
)
adfg <- obs$index$survey == "ADF&G crab/groundfish trawl"
stopifnot(
  all(obs$index$sel_age[acoustic] == 11 - obs$index$age[acoustic]),
  all(obs$index$sel_age[!acoustic] == obs$index$age[!acoustic]),
  all(obs$index$survey_type[acoustic] == "acoustic"),
  all(obs$index$survey_type[!acoustic] == "trawl"),
  all(obs$index$adfg_indicator[adfg] == 1),
  all(obs$index$adfg_indicator[!adfg] == 0)
)

# Audit the full reconstruction before the pooled Shelikof bin is omitted.
translation_inputs <- source_data$inputs[
  !(source_data$inputs$type == "catch" &
    source_data$inputs$measure == "proportion_at_age"),
]
full <- tinyAM:::.database_to_tam_obs(
  "afsc_pollock_goa_2024", translation_inputs,
  years = translated$spec$years, ages = translated$spec$ages,
  weight_survey = "", index_weight_source = "source",
  maturity_multiplier = 0.5, assumptions = source_data$assumptions
)
weights <- source_data$inputs[source_data$inputs$type == "weight" &
  source_data$inputs$measure == "weight_at_age" &
  !is.na(source_data$inputs$survey), ]
for (survey in unique(full$index$survey)) {
  z <- full$index[full$index$survey == survey, ]
  w <- weights[weights$survey == survey, ]
  index <- match(paste(z$year, z$age), paste(w$year, w$age))
  stopifnot(
    !anyNA(index), all(w$unit == "kg"),
    all(w$basis == "kg_per_fish")
  )
  reconstructed <- tapply(z$obs * w$value[index], z$year, sum)
  totals <- source_data$inputs[source_data$inputs$type == "index" &
    source_data$inputs$measure == "total_biomass" &
    !is.na(source_data$inputs$survey) &
    source_data$inputs$survey == survey, ]
  stopifnot(all(totals$unit == "million t"))
  expected <- totals$value[match(as.integer(names(reconstructed)), totals$year)] * 1e6
  stopifnot(all(abs(reconstructed / expected - 1) < 1e-12))
  retained <- z[!(survey == "Shelikof winter acoustic" & z$age == 3), ]
  actual <- obs$index[obs$index$survey == survey, ]
  stopifnot(isTRUE(all.equal(actual$obs, retained$obs,
    check.attributes = FALSE
  )))
}
# Independent rounded SAFE Table 1.11 check (millions of fish, not billions).
rows <- full$index$survey == "Shelikof winter acoustic" &
  full$index$year == 1992 & full$index$age %in% 4:9
stopifnot(all(abs(full$index$obs[rows] / 1e3 -
  c(188.1, 368.0, 84.1, 85.0, 171.2, 32.7)) < 0.05))

catch_numbers <- source_data$inputs[source_data$inputs$type == "catch" &
  source_data$inputs$measure == "numbers_at_age", ]
stopifnot(
  nrow(catch_numbers) == 49 * 15,
  setequal(catch_numbers$year, 1975:2023),
  setequal(catch_numbers$age, 1:15),
  all(catch_numbers$source_type == "official_table"),
  catch_numbers$value[catch_numbers$year == 2023 & catch_numbers$age == 1] == 0.43,
  catch_numbers$value[catch_numbers$year == 2023 & catch_numbers$age == 2] == 8.57,
  obs$catch$obs[obs$catch$year == 2023 & obs$catch$age == 1] == 430,
  obs$catch$obs[obs$catch$year == 2023 & obs$catch$age == 2] == 8570,
  obs$catch$obs[obs$catch$year == 2023 & obs$catch$age == 10] == 8890
)

totals <- source_data$inputs[source_data$inputs$type == "catch" &
  source_data$inputs$measure == "total_biomass", ]
stopifnot(nrow(totals) == 55, all(totals$unit == "t"),
  identical(translated$comparison$catch_reporting$annual_tonnes, totals[c("year", "value")]))
cat("GOA pollock translation tests passed.\n")

assessment <- .run_assessment("afsc_pollock_goa_2024", fit = FALSE)
comparison_outputs <- assessment$source$outputs
f <- comparison_outputs[comparison_outputs$measure == "fishing_mortality_at_age" &
  comparison_outputs$source_type == "derived_source_output", ]

stopifnot(
  assessment$diagnostics$status == "not_fitted",
  nrow(assessment$obs$catch) > 0,
  nrow(assessment$obs$index) > 0,
  nrow(f) == 371L,
  all(f$year %in% 1970:2023),
  all(f$age %in% 1:8),
  is.null(assessment$comparison$comparison_definitions$F),
  any(grepl("official F-at-age is unavailable", assessment$background, fixed = TRUE))
)

cat("GOA pollock translation preserves source-derived F records and the documented native-F limitation without fitting.\n")
