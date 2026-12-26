# Run from the tinyAM root with the local SAIO comparison release.
# Keep the original curated script as the independent reference for this test.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")

## Use the same SAIO record for both fits ----
id <- "dfo_cod_2j3kl_2025"
db <- read_database(assessment_id = id, release = "saio-2026-12-23-digitization")
cat("Northern cod comparison using", db$database_release, "\n")
curated <- run_assessment(id, database = db, tier = "curated")
reference <- curated$fit
stopifnot(isTRUE(reference$is_converged), isTRUE(reference$sdrep$pdHess))

## Compare the translated observations before optimization ----
spec <- tinyAM::translate_assessment(id, database = db)
stopifnot(identical(spec$years, 1968:2024), identical(spec$ages, 2:14),
  identical(spec$data, curated$obs))

## Check fitted settings, catchability design and numerical results ----
fit <- tinyAM::fit_translation(spec, silent = TRUE)
stopifnot(isTRUE(fit$is_converged), isTRUE(fit$sdrep$pdHess))
for (name in c("R_settings", "N_settings", "F_settings", "M_settings",
               "catch_settings", "index_settings")) {
  stopifnot(isTRUE(all.equal(reference$refit_args[[name]], fit$refit_args[[name]],
    check.environment = FALSE)))
}
for (name in c("q_modmat", "sd_index_modmat", "sd_catch_modmat")) {
  stopifnot(length(reference$dat[[name]]) > 0L,
    isTRUE(all.equal(reference$dat[[name]], fit$dat[[name]])))
}

# Test each value with an absolute tolerance near zero and a relative one above 1.
compare <- function(label, x, y, tolerance = 1e-7) {
  stopifnot(length(x) > 0L, length(x) == length(y), identical(dim(x), dim(y)),
    all(is.finite(x)), all(is.finite(y)))
  difference <- abs(x - y)
  cat(label, "maximum absolute difference", max(difference), "\n")
  stopifnot(all(difference <= tolerance * pmax(1, abs(x))))
}
compare("Objective", reference$opt$objective, fit$opt$objective, 1e-10)
compare("Fixed and random parameters", reference$parameter_values, fit$parameter_values)
compare("Fixed parameter covariance", reference$sdrep$cov.fixed, fit$sdrep$cov.fixed)
compare("Random effect variances", reference$sdrep$diag.cov.random, fit$sdrep$diag.cov.random)
compare("Abundance at age", reference$rep$N, fit$rep$N)
compare("Fitted catches", reference$obs_pred$catch$pred, fit$obs_pred$catch$pred)
compare("Fitted surveys", reference$obs_pred$index$pred, fit$obs_pred$index$pred)
for (name in c("biomass", "ssb", "recruitment", "F_bar", "M_bar", "total_yield_pred", "production")) {
  x <- reference$pop[[name]]
  y <- fit$pop[[name]]
  stopifnot(identical(x$year, y$year), identical(x$unit, y$unit))
  compare(name, x$est, y$est)
  # tinyAM reports fitted yield without a separate annual SE.
  if (name != "total_yield_pred") compare(paste(name, "SE"), x$se, y$se)
}
