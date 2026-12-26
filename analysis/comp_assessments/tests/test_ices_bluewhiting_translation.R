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

# Only the comparison copy changes. The official survey uses millions of
# fish and the model uses thousands for both the survey and abundance.
raw <- source_data$outputs
ibwss <- raw$measure %in% "q" & raw$survey %in% "IBWSS"
converted <- translated$comparison_outputs
preliminary <- run_assessment(assessment_id, database = database, fit = FALSE, tier = "preliminary")
stopifnot(
  sum(ibwss) == 8L, all(raw$unit[ibwss] == "index per abundance unit"),
  all(converted$unit[ibwss] == "unitless"),
  identical(converted$value[ibwss], raw$value[ibwss] * 1000),
  identical(converted[!ibwss, ], raw[!ibwss, ]),
  preliminary$diagnostics$status == "blocked_no_stock_spec",
  is.null(preliminary$obs)
)
units_changed <- source_data
units_changed$inputs$unit[units_changed$inputs$survey %in% "IBWSS"] <- "thousand fish"
testthat::expect_error(.test_stock(units_changed), "IBWSS")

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
  is.null(translated$spec$start_par),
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
