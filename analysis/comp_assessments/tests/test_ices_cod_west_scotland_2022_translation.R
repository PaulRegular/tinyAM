source("analysis/comp_assessments/tests/helper_stock.R")
source("analysis/comp_assessments/R/run_assessment.R")
record <- read_assessment("ices_cod_west_scotland_2022", read_database())
before <- record
env <- .test_stock(record)
stopifnot(is.null(env$fit), identical(record, before))
obs <- env$obs
dat <- env$dat
par <- tinyAM::make_par(dat)
stopifnot(
  identical(env$years, 1981:2021), identical(env$ages, 1:7),
  identical(dim(par$log_f), c(41L, 4L)),
  identical(as.character(dat$F_settings$age_blocks), c(as.character(1:3), rep("4-7", 4))),
  dat$F_settings$process == "cor_rw", ncol(dat$process_sd$F$matrix) == 2L,
  identical(dim(par$log_n), c(40L, 6L)), length(par$log_n0) == 6,
  dat$N_settings$init == "latent", dat$R_settings$init == "latent",
  ncol(dat$q_modmat) == 21, ncol(dat$sd_catch_modmat) == 3,
  ncol(dat$sd_index_modmat) == 5,
  all(obs$catch$relative_sd[obs$catch$year < 2006] == 1),
  all(obs$catch$relative_sd[obs$catch$year >= 2006] == 2),
  all(obs$maturity$spawn_time == 0),
  all(is.na(obs$catch$obs[obs$catch$year == 2021 & obs$catch$age %in% 1:2])),
  abs(obs$index$obs[obs$index$survey == "SCO.Q4" & obs$index$year == 2021 & obs$index$age == 2] - 0.008912) < 1e-12,
  env$comparison_definitions$F$status == "approximate",
  env$comparison_definitions$ssb$status == "matched"
)
for (survey in unique(obs$index$survey)) {
  x <- obs$index[obs$index$survey == survey, ]
  source_q <- record$outputs[record$outputs$measure == "q" & record$outputs$survey == survey, ]
  q <- source_q$value[match(x$age, source_q$age)]
  stopifnot(all(is.finite(q)), all(vapply(split(q, x$q_key, drop = TRUE),
    function(values) diff(range(values)) < 1e-12, logical(1))))
}
native_index <- record$inputs[record$inputs$type == "index" & record$inputs$measure == "numbers_at_age", ]
key <- function(x) paste(x$year, x$age, x$survey, sep = "/")
at <- match(key(obs$index), key(native_index))
stopifnot(!anyNA(at), isTRUE(all.equal(obs$index$obs, native_index$value[at] * 0.001)))
native_catch <- record$inputs[record$inputs$type == "catch" & record$inputs$measure == "numbers_at_age", ]
at <- match(paste(obs$catch$year, obs$catch$age), paste(native_catch$year, native_catch$age))
stopifnot(isTRUE(all.equal(obs$catch$obs, native_catch$value[at])))
q <- record$outputs[record$outputs$measure == "q", ]
scaled_q <- env$comparison_outputs[env$comparison_outputs$measure == "q", ]
for (field in c("value", "se", "lwr", "upr")) {
  stopifnot(isTRUE(all.equal(scaled_q[[field]], q[[field]] * 0.001)))
}
cat("West of Scotland cod translation preparation, q sharing and precision passed.\n")
