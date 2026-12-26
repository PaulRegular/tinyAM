source("analysis/comp_assessments/tests/helper_stock.R")
source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/R/read_database.R")

source_data <- read_assessment("ices_cod_celtic_sea_2026")
translated <- .test_stock(source_data)
obs <- translated$obs
dat <- translated$dat

stopifnot(
  tinyAM::check_tam_data(obs),
  identical(translated$years, 1980:2025),
  identical(translated$ages, 1:7),
  translated$age_plus_group == 7L,
  nrow(obs$catch) == 46L * 7L,
  sum(is.na(obs$catch$obs)) == 48L,
  nrow(obs$weight) == 46L * 7L,
  nrow(obs$maturity) == 46L * 7L,
  nrow(obs$index) == 68L,
  setequal(unique(obs$index$survey), "VAST_IGFS_EVHOE"),
  all(obs$index$samp_time == 0.855),
  all(obs$index$age %in% 1:3),
  all(is.finite(obs$index$obs) & obs$index$obs > 0),
  all(obs$index$q_key[obs$index$age == 1] == "age1"),
  all(obs$index$q_key[obs$index$age == 2] == "age2"),
  all(obs$index$q_key[obs$index$age == 3] == "age3"),
  all(obs$index$obs_sd_group == "VAST"),
  all(obs$catch$obs_sd_group[obs$catch$age == 1] == "age1"),
  all(obs$catch$obs_sd_group[obs$catch$age == 2] == "age2"),
  all(obs$catch$obs_sd_group[obs$catch$age >= 3] == "age3plus"),
  all(obs$pop_covariates$M_assumption[obs$pop_covariates$age == 1] == 0.501),
  all(obs$pop_covariates$M_assumption[obs$pop_covariates$age == 2] == 0.330),
  all(obs$pop_covariates$M_assumption[obs$pop_covariates$age == 3] == 0.264),
  all(obs$pop_covariates$M_assumption[obs$pop_covariates$age >= 5] == 0.211),
  identical(sort(unique(obs$maturity$spawn_time)), 0),
  dat$N_settings$init == "latent",
  dat$R_settings$init == "latent",
  dat$N_settings$process == "iid",
  dat$R_settings$process == "rw",
  dat$F_settings$process == "cor_rw",
  identical(dat$F_settings$mean_ages, 2:5),
  identical(dat$F_settings$state_index, c(1:6, 6L)),
  setequal(dat$obs_correlation$groups, "index:VAST_IGFS_EVHOE"),
  dat$M_settings$process == "off",
  setequal(unique(obs$index$q_key), c("age1", "age2", "age3")),
  is.null(translated$fit),
  inherits(translated$spec, "tam_translation"),
  is.null(attr(translated$spec, "warm_start")),
  !"start_par" %in% names(translated$spec),
  grepl("aggregate commercial LPUE likelihood", paste(translated$background, collapse = " ")),
  grepl("stock-annex PDF was attempted but returned HTTP 401", paste(translated$background, collapse = " "))
)

cat("Celtic Sea cod tinyAM observation translation and settings passed.\n")
