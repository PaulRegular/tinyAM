# Run from the tinyAM root with the independent fits described in the README.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")

# Test each value with an absolute tolerance near zero and a relative one above 1.
compare <- function(label, x, y, tolerance = 1e-7) {
  stopifnot(length(x) > 0L, length(x) == length(y), identical(dim(x), dim(y)),
    all(is.finite(x)), all(is.finite(y)))
  difference <- abs(x - y)
  cat(label, "maximum absolute difference", max(difference), "\n")
  stopifnot(all(difference <= tolerance * pmax(1, abs(x))))
}

check_translation <- function(reference, fit) {
  stopifnot(
    isTRUE(reference$is_converged), isTRUE(reference$sdrep$pdHess),
    isTRUE(fit$is_converged), isTRUE(fit$sdrep$pdHess),
    identical(reference$assessment_provenance$database_key, fit$assessment_provenance$database_key),
    identical(reference$dat$years, fit$dat$years), identical(reference$dat$ages, fit$dat$ages),
    isTRUE(all.equal(reference$refit_args$data, fit$refit_args$data,
      check.environment = FALSE, tolerance = 0))
  )
  for (name in c("R_settings", "N_settings", "F_settings", "M_settings",
                 "catch_settings", "index_settings", "covariate_settings")) {
    stopifnot(isTRUE(all.equal(reference$refit_args[[name]], fit$refit_args[[name]],
      check.environment = FALSE, tolerance = 0)))
  }
  for (name in c("q_modmat", "sd_index_modmat", "sd_catch_modmat")) {
    stopifnot(length(reference$dat[[name]]) > 0L,
      isTRUE(all.equal(reference$dat[[name]], fit$dat[[name]])))
  }
  compare("Objective", reference$opt$objective, fit$opt$objective, 1e-10)
  compare("Fixed and random parameters", reference$parameter_values, fit$parameter_values)
  compare("Fixed parameter covariance", reference$sdrep$cov.fixed, fit$sdrep$cov.fixed)
  compare("Random effect variances", reference$sdrep$diag.cov.random, fit$sdrep$diag.cov.random)
  compare("Abundance at age", reference$rep$N, fit$rep$N)
  compare("Fitted catches", reference$obs_pred$catch$pred, fit$obs_pred$catch$pred)
  compare("Fitted surveys", reference$obs_pred$index$pred, fit$obs_pred$index$pred)
  for (name in c("biomass", "ssb", "recruitment", "F_bar", "M_bar",
                 "total_yield_pred", "production", "production_rate")) {
    x <- reference$pop[[name]]
    y <- fit$pop[[name]]
    stopifnot(identical(x$year, y$year), identical(x$unit, y$unit))
    compare(name, x$est, y$est)
    # tinyAM reports fitted yield without a separate annual SE.
    if (name != "total_yield_pred") compare(paste(name, "SE"), x$se, y$se)
  }
}

## Refit the packaged assessments against pre-migration reference fits ----
folder <- "analysis/comp_assessments/results/translation-reference"
entries <- subset(tinyAM::list_translations(), status == "available")
ids <- entries$assessment_id
release <- "saio-2026-12-23-digitization"
paths <- setNames(file.path(folder, paste0(ids, ".rds")), ids)
if (!all(file.exists(paths))) {
  cli::cli_abort("Missing reference fits in {.path {folder}}. See the comparison README for setup.")
}
db <- read_database(release = release)
for (i in seq_len(nrow(entries))) {
  id <- ids[i]
  tier <- entries$tier[i]
  cat("\n", id, "using", release, "\n")
  reference <- readRDS(paths[[id]])
  stopifnot(startsWith(reference$assessment_provenance$tinyAM_revision, "34a23514"),
    identical(reference$assessment_provenance$translation_tier, tier))
  spec <- tinyAM::translate_assessment(id, database = db, tier = tier)
  stopifnot(isTRUE(all.equal(spec$data, reference$refit_args$data,
    check.environment = FALSE, tolerance = 0)))
  result <- run_assessment(id, database = db, tier = tier)
  stopifnot(result$diagnostics$status == "converged", nrow(result$summary) > 0L,
    identical(result$fit$assessment_provenance$translation_tier, tier),
    identical(result$fit$assessment_provenance$assessment_id, id))
  check_translation(reference, result$fit)
}
