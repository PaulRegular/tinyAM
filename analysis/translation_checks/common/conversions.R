assumptions_db <- database$assumptions
inputs_db <- database$inputs
audit <- audit_assumptions("dfo_cod_4t4vn_2019", assumptions_db)
testthat::expect_equal(
  audit$tinyam_support[audit$component == "M" &
    audit$setting == "process"],
  "partially_supported"
)
testthat::expect_equal(
  audit$tinyam_support[audit$component == "M" &
    audit$setting == "initial_priors"],
  "unsupported"
)
testthat::expect_equal(
  audit$tinyam_support[audit$component == "index" &
    audit$setting == "sampling_time" &
    grepl("unknown", audit$value, ignore.case = TRUE)],
  "unsupported"
)

m_estimated <- tinyAM:::.database_to_tam_M("dfo_cod_4t4vn_2019", inputs_db,
  assumptions_db,
  years = 1971:2018, ages = 2:11
)
testthat::expect_equal(m_estimated$status, "estimated_in_source")
testthat::expect_equal(is.null(m_estimated$surface), TRUE)

# Raw landings require the documented stock-recipe catch proxy.
sg_error <- tryCatch(tinyAM:::.database_to_tam_obs(
  "dfo_cod_4t4vn_2019", inputs_db,
  years = 1986:2018, ages = 2:11,
  weight_survey = "DFO September RV survey",
  sampling_times = c("DFO September RV survey" = 0.75),
  surveys = "DFO September RV survey"
), error = identity)
testthat::expect_equal(inherits(sg_error, "error"), TRUE)
testthat::expect_equal(grepl("No source catch-at-age", conditionMessage(sg_error)), TRUE)

nea_id <- "ices_cod_northeast_arctic_2026"
nea_obs <- tinyAM:::.database_to_tam_obs(nea_id, inputs_db,
  years = 1946:2026, ages = 3:15
)
nea_m <- tinyAM:::.database_to_tam_M(nea_id, inputs_db, assumptions_db,
  years = 1946:2026, ages = 3:15
)
testthat::expect_equal(nrow(nea_obs$catch), 1053L)
testthat::expect_equal(sum(!is.na(nea_obs$catch$obs)), 1028L)
testthat::expect_equal(nrow(nea_obs$index), 1349L)
testthat::expect_equal(
  sort(as.integer(table(nea_obs$index$survey))),
  sort(c(290L, 130L, 403L, 336L, 190L))
)
testthat::expect_equal(range(nea_obs$index$age), c(3, 12))
testthat::expect_equal(sum(nea_obs$index$age %in% 13:15), 0L)
testthat::expect_equal(range(nea_obs$catch$age), c(3, 15))
nea_catch <- inputs_db[inputs_db$assessment_id == nea_id &
  inputs_db$type == "catch" &
  inputs_db$measure == "numbers_at_age", , drop = FALSE]
nea_catch_match <- match(
  paste(nea_catch$year, nea_catch$age),
  paste(nea_obs$catch$year, nea_obs$catch$age)
)
testthat::expect_equal(
  nea_obs$catch$obs[nea_catch_match],
  as.numeric(nea_catch$value)
)
nea_direct <- inputs_db[inputs_db$assessment_id == nea_id &
  inputs_db$type == "index" &
  inputs_db$measure == "numbers_at_age", , drop = FALSE]
nea_index_match <- match(
  paste(nea_direct$year, nea_direct$age, nea_direct$survey),
  paste(nea_obs$index$year, nea_obs$index$age, nea_obs$index$survey)
)
testthat::expect_equal(nea_obs$index$obs[nea_index_match], as.numeric(nea_direct$value))
nea_provenance <- attr(nea_obs, "translation")$source_provenance
testthat::expect_equal(all(grepl(
  "retained on their source scale",
  nea_provenance$method[nea_provenance$component == "index"]
)), TRUE)
testthat::expect_equal(nea_m$status, "fixed_numerical_input")
testthat::expect_equal(nea_m$M_settings$process, "off")
testthat::expect_equal(nrow(nea_m$surface), 1053L)
nea_m_source <- inputs_db[inputs_db$assessment_id == nea_id &
  inputs_db$type == "M" &
  inputs_db$measure == "natural_mortality_at_age", , drop = FALSE]
nea_m_match <- match(
  paste(nea_m_source$year, nea_m_source$age),
  paste(nea_m$surface$year, nea_m$surface$age)
)
testthat::expect_equal(
  nea_m$surface$M_assumption[nea_m_match],
  as.numeric(nea_m_source$value)
)
for (survey in unique(nea_obs$index$survey)) {
  source_time <- unique(inputs_db$sampling_time[
    inputs_db$assessment_id == nea_id & inputs_db$type == "index" &
      inputs_db$survey == survey & !is.na(inputs_db$sampling_time)
  ])
  testthat::expect_equal(
    unique(nea_obs$index$samp_time[nea_obs$index$survey == survey]),
    as.numeric(source_time)
  )
}

herring_inputs <- inputs_db[inputs_db$assessment_id == "ices_herring_north_sea_2026", , drop = FALSE]
herring_error <- tryCatch(tinyAM:::.translation_index(
  herring_inputs, data.frame(), data.frame(),
  years = 1947:2026, ages = 0:8,
  sampling_times = NULL
), error = identity)
testthat::expect_equal(grepl("Unsupported index measure", conditionMessage(herring_error)), TRUE)

herring_surveys <- c("HERAS", "IBTS0", "IBTS-Q1", "IBTS-Q3")
herring_missing_time <- herring_inputs
herring_missing_time$sampling_time[
  herring_missing_time$assessment_id == "ices_herring_north_sea_2026" &
    herring_missing_time$survey %in% herring_surveys
] <- NA_real_
herring_timing_error <- tryCatch(tinyAM:::.database_to_tam_obs(
  "ices_herring_north_sea_2026", herring_missing_time,
  years = 1947:2025, ages = 0:8, surveys = herring_surveys
), error = identity)
testthat::expect_equal(grepl("Survey timing is unknown", conditionMessage(herring_timing_error)), TRUE)

herring_before <- herring_inputs
herring_obs <- tinyAM:::.database_to_tam_obs(
  "ices_herring_north_sea_2026", inputs_db,
  years = 1947:2025, ages = 0:8,
  surveys = herring_surveys
)
testthat::expect_equal(setequal(unique(herring_obs$index$survey), herring_surveys), TRUE)
testthat::expect_equal(sort(unique(herring_obs$index$samp_time)), c(0.125, 0.5, 0.625))
testthat::expect_equal(setequal(
  attr(herring_obs, "translation")$excluded_surveys,
  c("LAI-SNS", "LAI-CNS", "LAI-BUN", "LAI-ORSH")
), TRUE)
herring_direct <- herring_inputs[herring_inputs$type == "index" &
  herring_inputs$survey %in% herring_surveys &
  herring_inputs$year <= 2025, , drop = FALSE]
herring_match <- match(
  paste(herring_direct$year, herring_direct$age, herring_direct$survey),
  paste(
    herring_obs$index$year, herring_obs$index$age,
    herring_obs$index$survey
  )
)
testthat::expect_equal(herring_obs$index$obs[herring_match], as.numeric(herring_direct$value))
testthat::expect_equal(herring_inputs, herring_before)
testthat::expect_equal(sum(is.na(herring_obs$catch$obs)), 18L)

db <- database
release <- .saio_release_source()
testthat::expect_equal(db$database_source, "saio")
testthat::expect_equal(db$database_selection, "local_release")
testthat::expect_equal(db$commit, release$commit)
testthat::expect_equal(db$database_release, release$release)
testthat::expect_equal(db$database_ref, release$release)
testthat::expect_equal(db$database_key, release$key)

ebs <- read_assessment("afsc_pollock_ebs_2024", database = db)
testthat::expect_equal(nrow(ebs$assessment), 1L)
testthat::expect_equal(all(ebs$inputs$assessment_id == "afsc_pollock_ebs_2024"), TRUE)
testthat::expect_equal(grepl("^[[:xdigit:]]{40}$", ebs$commit), TRUE)
testthat::expect_equal(read_assessment("afsc_pollock_ebs_2024", db)$inputs, ebs$inputs)
ebs_surveys <- c(
  "NMFS bottom-trawl VAST", "NMFS acoustic-trawl",
  "NMFS acoustic-trawl age-1 index"
)
ebs_obs <- tinyAM:::.database_to_tam_obs(
  "afsc_pollock_ebs_2024", ebs$inputs,
  years = 1964:2024, ages = 1:15,
  surveys = ebs_surveys, maturity_reference_year = 1964,
  maturity_multiplier = 0.5,
  index_weight_source = "stock",
  assumptions = ebs$assumptions
)
testthat::expect_equal(dim(ebs_obs$catch), c(915L, 4L))
testthat::expect_true(all(ebs_obs$catch$unit == "thousand fish"))
testthat::expect_true(all(ebs_obs$weight$unit == "kg"))
testthat::expect_equal(sum(is.na(ebs_obs$catch$obs)), 15L)
testthat::expect_equal(dim(ebs_obs$maturity), c(915L, 3L))
testthat::expect_equal(
  ebs_obs$pop_covariates$M_assumption[ebs_obs$pop_covariates$age == 1],
  rep(0.9, 61)
)
testthat::expect_equal(
  ebs_obs$pop_covariates$M_assumption[ebs_obs$pop_covariates$age == 2],
  rep(0.45, 61)
)
testthat::expect_equal(
  ebs_obs$pop_covariates$M_assumption[ebs_obs$pop_covariates$age >= 3],
  rep(0.3, 61 * 13)
)
testthat::expect_equal(
  attr(ebs_obs, "translation")$M$status,
  "fixed_numerical_input"
)
ebs_maturity <- ebs$inputs[ebs$inputs$type == "maturity", , drop = FALSE]
testthat::expect_equal(
  ebs_obs$maturity$obs[ebs_obs$maturity$year == 1964],
  ebs_maturity$value[match(1:15, ebs_maturity$age)] * 0.5
)
testthat::expect_equal(setequal(unique(ebs_obs$index$survey), ebs_surveys), TRUE)
testthat::expect_equal(sum(ebs_obs$index$survey == "NMFS bottom-trawl VAST"), 630L)
testthat::expect_equal(sum(ebs_obs$index$survey == "NMFS acoustic-trawl"), 266L)
testthat::expect_equal(sum(ebs_obs$index$survey == "NMFS acoustic-trawl age-1 index"), 18L)
testthat::expect_equal(any(ebs_obs$index$survey == "NMFS acoustic-trawl age-1 index" &
  ebs_obs$index$year == 2024), FALSE)
ebs_index_method <- attr(ebs_obs, "translation")$index
testthat::expect_equal(all(grepl(
  "stock weights as an approximation",
  ebs_index_method$method[ebs_index_method$survey %in%
    c(
      "NMFS bottom-trawl VAST",
      "NMFS acoustic-trawl"
    )]
)), TRUE)
ebs_catch_weight <- ebs$inputs[ebs$inputs$type == "catch_weight" &
  ebs$inputs$year < 2024, , drop = FALSE]
ebs_catch_weight$key <- paste(ebs_catch_weight$year, ebs_catch_weight$age)
ebs_catch <- ebs_obs$catch
ebs_catch$key <- paste(ebs_obs$catch$year, ebs_obs$catch$age)
weighted_catch <- ebs_obs$catch$obs[match(ebs_catch_weight$key, ebs_catch$key)] *
  ebs_catch_weight$value
catch_biomass <- tapply(weighted_catch, ebs_catch_weight$year, sum)
total_biomass <- ebs$inputs[ebs$inputs$type == "catch" &
  ebs$inputs$measure == "total_biomass" &
  ebs$inputs$year < 2024, , drop = FALSE]
testthat::expect_equal(
  as.numeric(catch_biomass),
  as.numeric(total_biomass$value[
    match(names(catch_biomass), total_biomass$year)
  ] * 1000)
)

ebs_reference <- tinyAM:::.database_to_tam_ref(
  "afsc_pollock_ebs_2024", ebs$outputs,
  obs = ebs_obs,
  years = 1964:2024, ages = 1:15, terminal_year = 2024
)
testthat::expect_equal(inherits(ebs_reference, "tam_ref"), TRUE)
testthat::expect_equal("source_fit" %in% names(ebs_reference), FALSE)
testthat::expect_equal(nrow(ebs_reference$pop$ssb), 61L)
testthat::expect_equal(nrow(ebs_reference$pop$M), 915L)
testthat::expect_equal(all(is.na(ebs_reference$pop$M$se)), TRUE)
testthat::expect_equal(all(is.na(ebs_reference$obs_pred$catch$pred)), TRUE)
testthat::expect_equal(all(is.na(ebs_reference$pop$ssb$se_scale)), TRUE)

ns_haddock_id <- "ices_haddock_north_sea_2026"
ns_haddock <- read_assessment(ns_haddock_id, database = db)
ns_haddock_obs <- tinyAM:::.database_to_tam_obs(
  ns_haddock_id, ns_haddock$inputs,
  years = 1972:2026, ages = 0:8, assumptions = ns_haddock$assumptions
)
testthat::expect_equal(tinyAM::check_tam_data(ns_haddock_obs), TRUE)
testthat::expect_equal(nrow(ns_haddock_obs$index), 667L)
testthat::expect_equal(all(is.finite(ns_haddock_obs$index$relative_sd)), TRUE)
testthat::expect_equal(all(abs(ns_haddock_obs$index$relative_sd^2 *
  ns_haddock_obs$index$relative_precision_weight - 1) < 1e-10), TRUE)

nea_reference <- tinyAM:::.database_to_tam_ref(
  "ices_cod_northeast_arctic_2026", db$outputs,
  obs = nea_obs, years = 1946:2026, ages = 3:12,
  terminal_year = 2026, age_plus_group = 12
)
source_n_plus <- db$outputs[db$outputs$assessment_id == "ices_cod_northeast_arctic_2026" &
  db$outputs$type == "population" &
  db$outputs$measure == "numbers_at_age" &
  db$outputs$year == 2026 & db$outputs$age >= 12, , drop = FALSE]
testthat::expect_equal(nea_reference$pop$N$est[
  nea_reference$pop$N$year == 2026 & nea_reference$pop$N$age == 12
], sum(as.numeric(source_n_plus$value)))
