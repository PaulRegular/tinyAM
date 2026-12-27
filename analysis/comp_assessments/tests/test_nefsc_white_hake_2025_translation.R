source("analysis/comp_assessments/tests/helper_stock.R")

database <- read_database()
source_before <- read_assessment("nefsc_white_hake_2025", database)
result <- run_assessment("nefsc_white_hake_2025", database, fit = FALSE, silent = TRUE)
obs <- result$obs
prepared <- .test_stock(source_before)
settings <- prepared$settings
dat <- prepared$dat
stopifnot(
  identical(all.vars(settings$R_settings$mu_form), character()),
  identical(settings$R_settings$process, "iid"),
  !any(grepl("sr_alpha|sr_beta", names(tinyAM::make_par(dat)))),
  is.null(settings$index_settings$sd_supplied),
  is.null(prepared$fit),
  is.null(attr(prepared$spec, "warm_start")),
  !"start_par" %in% names(prepared$spec)
)

reported_ssb <- subset(source_before$outputs, measure == "SSB")
reported_ssb <- as.numeric(reported_ssb$value[match(1963:2024, reported_ssb$year)])
template <- list(dat = dat,
  pop = list(ssb = data.frame(year = 1963:2024, est = reported_ssb * 1.1,
    unit = "tonnes")),
  rep = list(ssb = setNames(reported_ssb * 1.1, 1963:2024)),
  obs_pred = list(), fixed_par = data.frame(), random_par = list())
ref <- database_to_tam_ref("nefsc_white_hake_2025", source_before$outputs,
  template = template, age_plus_group = 9,
  comparison_aggregates = prepared$comparison_aggregates,
  comparison_definitions = prepared$comparison_definitions)
differences <- tinyAM:::.estimate_differences(tinyAM:::.reference_pairs(template, ref))
ssb_comparison <- subset(differences, metric == "ssb")
stopifnot(
  nrow(ssb_comparison) == 62L,
  isTRUE(all.equal(ssb_comparison$source, reported_ssb)),
  all(abs(ssb_comparison$percent_difference - 10) < 1e-8),
  all(ssb_comparison$comparison_status == "matched"),
  all(ref$pop$ssb$unit == "tonnes"),
  all(is.finite(attr(ref, "native_pop")$ssb$se[
    attr(ref, "native_pop")$ssb$year <= 2024
  ])),
  all(is.na(attr(ref, "native_pop")$ssb$se[
    attr(ref, "native_pop")$ssb$year > 2024
  ])),
  identical(sort(attr(ref, "native_pop")$ssb$year[
    attr(ref, "native_pop")$ssb$is_proj
  ]), 2025:2028)
)

stopifnot(
  result$diagnostics$status == "not_fitted",
  inherits(obs, "list"),
  tinyAM::check_tam_data(obs),
  isTRUE(all.equal(as.numeric(sort(unique(obs$weight$year))), 1963:2024)),
  isTRUE(all.equal(as.numeric(sort(unique(obs$weight$age))), 1:9)),
  nrow(obs$weight) == 62L * 9L,
  nrow(obs$maturity) == 62L * 9L,
  nrow(obs$catch) == 62L * 9L,
  setequal(unique(obs$catch$year[is.finite(obs$catch$obs)]), 1989:2024),
  nrow(obs$index) == 170L * 9L - 10L,
  all(tapply(obs$index$obs, obs$index$q_key, function(x) any(is.finite(x) & x > 0))),
  setequal(unique(obs$index$survey), c(
    "NEFSC spring bottom trawl survey",
    "NEFSC fall bottom trawl survey",
    "ASMFC shrimp trawl survey",
    "NEFSC spring bottom longline survey",
    "NEFSC fall bottom longline survey"
  )),
  setequal(unique(obs$index$samp_time), c(0.25, 0.5, 0.75)),
  all(obs$pop_covariates$M_assumption == 0.2),
  identical(source_before$inputs, result$source$inputs),
  is.null(result$fit),
  is.null(result$dashboard_file),
  grepl("aggregate-index and composition likelihoods", paste(result$background, collapse = " "))
)

cat("White Hake tinyAM observations, source preservation, and fit-disabled preparation passed.\n")
