source("analysis/comp_assessments/tests/helper_stock.R")
pkgload::load_all(".", quiet = TRUE)
root <- file.path("analysis", "comp_assessments")
source(file.path(root, "R", "run_assessment.R"))
source(file.path(root, "R", "read_database.R"))
source(file.path(root, "R", "database_to_tam_obs.R"))

assessment_id <- "ices_bluewhiting_northeast_atlantic_2026"
database <- read_database()
source_data <- read_assessment(assessment_id, database)
before <- source_data
translated <- .test_stock(source_data)
dat <- translated$dat
par <- tinyAM::make_par(dat)

stopifnot(
  tinyAM::check_tam_data(translated$obs),
  identical(translated$years, 1981:2026),
  identical(translated$ages, 1:10),
  nrow(translated$obs$catch) == 460L,
  nrow(translated$obs$index) == 168L,
  all(translated$obs$index$samp_time == 0.245),
  identical(dat$N_settings$process, "iid"),
  identical(dat$N_settings$init, "latent"),
  identical(dat$R_settings$process, "rw"),
  identical(dat$R_settings$init, "latent"),
  identical(dat$F_settings$process, "cor_rw"),
  identical(dat$F_settings$state_index, c(1:9, 9L)),
  setequal(dat$obs_correlation$groups, c("catch:Fishery", "index:IBWSS")),
  is.null(translated$fit_call$start_par),
  identical(dim(par$log_f), c(46L, 9L)),
  identical(dim(par$log_n), c(45L, 9L)),
  length(par$log_n0) == 9L,
  identical(names(par$log_q), paste0("q_keyIBWSS.", c(1:4, "5-8"))),
  length(par$log_sd_catch) == 4L,
  length(par$log_sd_index) == 5L,
  length(unique(translated$obs$index$q_key)) == 5L,
  setequal(levels(translated$obs$index$sd_group), c("1", "2", "3", "4-6", "7-8")),
  identical(source_data, before),
  all(is.finite(unlist(par)))
)

cat("Blue whiting translation structure passed.\n")
