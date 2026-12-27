assessment_id <- "dfo_northern_mackerel_2025"
source_data <- read_assessment(assessment_id, database)
original <- source_data
translated <- .prepare_stock(source_data)
obs <- translated$obs
dat <- translated$dat

stopifnot(
  identical(translated$spec$years, 1969:2025),
  identical(translated$spec$ages, 1:10),
  translated$comparison$age_plus_group == 10,
  tinyAM::check_tam_data(obs),
  nrow(obs$catch) == 570L,
  nrow(obs$index) == 0L,
  nrow(obs$weight) == 570L,
  nrow(obs$maturity) == 570L,
  identical(attr(obs, "translation")$selected_surveys, character()),
  "Total egg production (TEP)" %in% attr(obs, "translation")$excluded_surveys,
  all(obs$pop_covariates$M_assumption == 0.28),
  dat$F_settings$process == "cor_rw",
  identical(dat$F_settings$mean_ages, 5:10),
  translated$spec$R_settings$process == "iid",
  grepl("bh(ssb)", paste(deparse(translated$spec$R_settings$mu_form), collapse = ""), fixed = TRUE),
  dat$M_settings$process == "off",
  ncol(dat$q_modmat) == 0L,
  ncol(dat$sd_index_modmat) == 0L,
  identical(translated$spec$N_settings$init, "exp"),
  identical(paste(deparse(translated$spec$index_settings$q_form), collapse = ""), "~0"),
  identical(paste(deparse(translated$spec$index_settings$sd_form), collapse = ""), "~0"),
  setequal(unique(translated$comparison$comparison_outputs$year), 1969:2025),
  all(c("numbers_at_age", "fishing_mortality_at_age", "SSB", "recruitment") %in%
    translated$comparison$comparison_outputs$measure),
  identical(translated$comparison$comparison_aggregates, "ssb"),
  identical(translated$comparison$comparison_definitions$M$status, "matched"),
  identical(translated$comparison$comparison_definitions$ssb$status, "approximate"),
  any(grepl("catch-only", translated$background, fixed = TRUE)),
  is.null(translated$fit),
  is.null(translated$spec$start_par),
  identical(source_data, original)
)

cat("Northern mackerel translation preparation and comparison settings passed.\n")
