source_data <- read_assessment("afsc_cod_goa_2026", database)
inputs_before <- source_data$inputs
translated <- .prepare_stock(source_data)
obs <- translated$obs
settings <- translated$spec[endsWith(names(translated$spec), "_settings")]
recipe <- tinyAM:::.load_translation(.assessment_translation(source_data$assessment$assessment_id))
inputs <- source_data$inputs
inputs$fleet[is.na(inputs$fleet)] <- ""
inputs$survey[is.na(inputs$survey)] <- ""
pooled_key <- recipe$.goa_age_length_key(inputs, translated$spec$years)
pooled_index <- recipe$.goa_age_shares(
  inputs, pooled_key, "index", "", "NMFS bottom-trawl survey",
  translated$spec$years, translated$spec$ages
)
key <- function(x) paste(x$year, x$age)
index_share <- obs$index$obs / ave(obs$index$obs, obs$index$year, FUN = sum)

# Model 24.0 maps the marginal bin starting at 64.5 cm to 67 cm.
# This is three fifths of the way between conditional centres 64 and 69.
example_lengths <- data.frame(type = "catch", measure = "proportion_at_length",
  fleet = "Trawl fishery", survey = "", year = 2007, length_bin = 64.5, value = 1)
example_key <- data.frame(type = "catch", fleet = "Trawl fishery", survey = "",
  length_bin_lower = rep(c(64.5, 69.5), each = 2), age = 1:2,
  age_given_length = c(1, 0, 0, 1))
example_shares <- recipe$.goa_age_shares(
  example_lengths, example_key, "catch", "Trawl fishery", "", 2007, 1:2
)
stopifnot(isTRUE(all.equal(example_shares$proportion, c(0.4, 0.6))))

tinyAM::check_tam_data(obs)
stopifnot(
  identical(source_data$inputs, inputs_before),
  identical(translated$spec$years, 2007:2025),
  identical(translated$spec$ages, 1:10),
  translated$comparison$age_plus_group == 10,
  !"year" %in% names(pooled_key),
  nrow(pooled_key) > 0L,
  all(abs(aggregate(age_given_length ~ type + fleet + survey +
    length_bin_lower + length_bin_upper, pooled_key, sum)$age_given_length - 1) < 1e-12),
  isTRUE(all.equal(index_share, pooled_index$proportion[match(key(obs$index), key(pooled_index))])),
  nrow(obs$catch) == 19L * 10L,
  nrow(obs$index) == 10L * 10L,
  all(is.finite(obs$catch$obs)),
  all(is.finite(obs$index$obs)),
  identical(settings$N_settings$process, "off"),
  identical(settings$N_settings$init, "exp"),
  identical(settings$F_settings$process, "cor_rw"),
  is.null(settings$F_settings$mu_form),
  identical(settings$M_settings$process, "off"),
  identical(settings$M_settings$mu_form, NULL),
  grepl(
    "M_assumption",
    paste(deparse(settings$M_settings$mu_supplied), collapse = "")
  ),
  identical(settings$index_settings$q_form[[2]], quote(logistic(age))),
  all(is.finite(obs$pop_covariates$M_assumption)),
  all(obs$pop_covariates$M_assumption[obs$pop_covariates$year %in% 2014:2016] == 0.84),
  all(obs$pop_covariates$M_assumption[!obs$pop_covariates$year %in% 2014:2016] == 0.50),
  setequal(
    unique(translated$comparison$comparison_outputs$measure),
    c("SSB", "total_biomass", "recruitment", "numbers_at_age",
      "fishing_mortality_at_age", "natural_mortality_at_age")
  ),
  all(translated$comparison$comparison_outputs$unit[
    translated$comparison$comparison_outputs$measure %in% c("SSB", "total_biomass")
  ] == "t"),
  all(translated$comparison$comparison_outputs$unit[
    translated$comparison$comparison_outputs$measure == "recruitment"
  ] == "billion fish"),
  is.null(translated$comparison$comparison_scales),
  identical(sort(unique(translated$comparison$comparison_outputs$year)), 2007:2025),
  identical(translated$comparison$comparison_definitions$ssb$status, "matched")
)

# Allocate each fishery's tonnes to thousands of fish using its own kg weights.
catch_totals <- subset(inputs, type == "catch" & measure == "total_biomass" &
  year %in% translated$spec$years)
weights <- subset(source_data$outputs, measure == "catch_weight_at_age")
fishery_catch <- lapply(unique(catch_totals$fleet), function(fleet) {
  p <- recipe$.goa_age_shares(inputs, pooled_key, "catch", fleet, "",
    translated$spec$years, translated$spec$ages)
  w <- weights[weights$fleet == fleet, ]
  kg <- w$value[match(key(p), key(w))]
  totals <- catch_totals[catch_totals$fleet == fleet, ]
  tonnes <- totals$value[match(p$year, totals$year)]
  p$n <- tonnes * p$proportion / ave(kg * p$proportion, p$year, FUN = sum)
  p
})
expected <- aggregate(n ~ year + age, do.call(rbind, fishery_catch), sum)
stopifnot(isTRUE(all.equal(obs$catch$obs, expected$n[match(key(obs$catch), key(expected))])))

# Check that the three fisheries reproduce total catch biomass after pooling.
catch_weight <- subset(obs$weight, type == "catch")
stock_weight <- subset(obs$weight, type == "stock")
yield <- aggregate(obs ~ year, transform(obs$catch, obs = obs * catch_weight$obs), sum)
reported <- aggregate(value ~ year, catch_totals, sum)
stopifnot(
  identical(obs$catch$year, catch_weight$year), identical(obs$catch$age, catch_weight$age),
  all(obs$catch$unit == "thousand fish"), all(catch_weight$unit == "kg"),
  isTRUE(all.equal(yield$obs, reported$value[match(yield$year, reported$year)])),
  all(stock_weight$obs[stock_weight$age == 1] == 0.016401),
  all(stock_weight$obs[stock_weight$age == 10] == 8.34043)
)
incomplete <- source_data
incomplete$outputs <- subset(incomplete$outputs, !(measure == "catch_weight_at_age" &
  year == 2025 & age == 10 & fleet == "Pot fishery"))
error <- .assessment_stock(incomplete, do_fit = FALSE, silent = TRUE)$error
stopifnot(inherits(error, "error"), grepl("Pot fishery in 2025", conditionMessage(error)))

index_totals <- source_data$inputs[
  source_data$inputs$type == "index" &
    source_data$inputs$survey == "NMFS bottom-trawl survey" &
    source_data$inputs$measure == "total_numbers" &
    source_data$inputs$year %in% translated$spec$years, ,
  drop = FALSE
]
index_sum <- aggregate(obs ~ year, obs$index, sum)
expected_index <- index_totals$value
stopifnot(isTRUE(all.equal(
  index_sum$obs[match(index_totals$year, index_sum$year)],
  expected_index,
  tolerance = 1e-8
)))

dat <- translated$dat
stopifnot(
  identical(dat$years, translated$spec$years),
  identical(dat$ages, translated$spec$ages)
)

reference <- tinyAM:::.database_to_tam_ref(
  "afsc_cod_goa_2026", translated$comparison$comparison_outputs,
  obs = obs,
  years = translated$spec$years, ages = translated$spec$ages,
  age_plus_group = translated$comparison$age_plus_group,
  comparison_scales = translated$comparison$comparison_scales
)
m_reference <- reference$pop$M[reference$pop$M$year %in% translated$spec$years & reference$pop$M$age %in% translated$spec$ages, , drop = FALSE]
m_expected <- expand.grid(year = translated$spec$years, age = translated$spec$ages)
stopifnot(
  nrow(m_reference) == 19L * 10L,
  all(is.finite(m_reference$est)),
  setequal(
    paste(m_reference$year, m_reference$age),
    paste(m_expected$year, m_expected$age)
  ),
  all(m_reference$est ==
    obs$pop_covariates$M_assumption[
      match(
        paste(m_reference$year, m_reference$age),
        paste(obs$pop_covariates$year, obs$pop_covariates$age)
      )
    ])
)

template <- list(
  dat = dat,
  pop = list(
    M = data.frame(year = obs$pop_covariates$year, age = obs$pop_covariates$age,
                   est = obs$pop_covariates$M_assumption, unit = "per year"),
    N = transform(m_expected, est = 1, unit = "thousand fish"),
    F = transform(m_expected, est = 0.1, unit = "per year"),
    recruitment = data.frame(year = dat$years, age = 1L, est = 1, unit = "thousand fish"),
    abundance = data.frame(year = dat$years, est = 10, unit = "thousand fish"),
    F_bar = data.frame(year = dat$years, est = 0.1, unit = "per year"),
    ssb = data.frame(year = dat$years, est = 1, unit = "tonnes")
  ),
  rep = list(), obs_pred = list(), random_par = list(), fixed_par = data.frame()
)
ref <- tinyAM:::.database_to_tam_ref(
  "afsc_cod_goa_2026", translated$comparison$comparison_outputs,
  obs = obs,
  years = translated$spec$years, ages = translated$spec$ages,
  age_plus_group = translated$comparison$age_plus_group,
  comparison_definitions = translated$comparison$comparison_definitions,
  comparison_scales = translated$comparison$comparison_scales, template = template
)
native <- attr(ref, "native_pop")
ages <- subset(source_data$outputs, year %in% dat$years & age %in% dat$ages)
n <- xtabs(value ~ year + age, subset(ages, measure == "numbers_at_age"))
fleet_f <- xtabs(value ~ year + age, subset(ages, measure == "fishing_mortality_at_age" &
  fleet %in% c("FshTrawl", "FshLL", "FshPot")))
stopifnot(
  nrow(native$F) == 19L * 11L, is.null(native$F_fleet),
  all(native$recruitment$age == 0L), all(native$recruitment$unit == "billion fish"),
  all(ref$pop$recruitment$age == 1L), all(is.na(ref$pop$recruitment$se)),
  all(ref$pop$recruitment$est == n[, 1]),
  isTRUE(all.equal(ref$pop$abundance$est, unname(rowSums(n)))),
  isTRUE(all.equal(ref$pop$F_bar$est, unname(rowSums(fleet_f * n) / rowSums(n)))),
  isTRUE(all.equal(ref$pop$ssb$est, unname(rowSums(n * dat$W * dat$P)))),
  all(abs(ref$pop$ssb$est - native$ssb$est[match(dat$years, native$ssb$year)]) < 1),
  all(is.na(ref$pop$ssb$se)), all(is.finite(native$ssb$se))
)
m_comparison <- tinyAM:::.reference_pairs(template, ref)
m_comparison <- m_comparison[m_comparison$metric == "M", ]
stopifnot(
  nrow(m_comparison) == 19L * 10L,
  all(m_comparison$comparison_status == "matched"),
  all(m_comparison$source == m_comparison$tinyAM)
)
cat("GOA Pacific cod translation tests passed.\n")
