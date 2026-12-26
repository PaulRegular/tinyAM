source("analysis/comp_assessments/tests/helper_stock.R")

assessment_id <- "ices_herring_iceland_summer_2026"
source_data <- read_assessment(assessment_id, read_database())
stock <- .test_stock(source_data)
obs <- stock$obs
dat <- stock$dat

derived <- subset(stock$comparison_outputs, source_type == "derived_official_output")
stopifnot(
  identical(stock$years, 1980:2023), identical(stock$ages, 2:15),
  nrow(obs$catch) == 616L,
  nrow(obs$index) == 534L,
  sum(is.na(obs$catch$obs)) == 4L,
  all(obs$catch$obs[!is.na(obs$catch$obs)] > 0),
  all(obs$index$obs > 0),
  identical(levels(obs$catch$F_age_block),
    c(paste0("age", 2:6), "age7plus")),
  identical(levels(obs$index$q_age),
    c("age2to3", "age4", "age5", "age6", "age7plus")),
  identical(sort(unique(derived$measure)),
    c("biomass_at_age", "mature_biomass_at_age")),
  sum(derived$measure == "biomass_at_age") == 616L,
  sum(derived$measure == "mature_biomass_at_age") == 616L,
  all(is.na(derived$se)),
  inherits(stock$spec, "tam_translation"), is.null(stock$fit),
  !"start_par" %in% names(stock$spec),
  dat$N_settings$init == "latent", dat$R_settings$init == "latent",
  dat$F_settings$process == "cor_ar1", identical(dat$F_settings$mean_ages, 5:10),
  ncol(dat$F_modmat) == 6L, ncol(dat$q_modmat) == 5L
)

cat("Icelandic summer herring translation preparation passed.\n")
