# Run from the tinyAM root with the independent fits described in the README.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")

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
    identical(reference$is_converged, fit$is_converged),
    identical(reference$opt$convergence, fit$opt$convergence),
    identical(reference$sdrep$pdHess, fit$sdrep$pdHess),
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
    # A nonlinear catchability curve can have no linear design columns.
    stopifnot(name %in% names(reference$dat), name %in% names(fit$dat),
      isTRUE(all.equal(reference$dat[[name]], fit$dat[[name]], tolerance = 0)))
  }
  compare("Objective", reference$opt$objective, fit$opt$objective, 1e-10)
  compare("Fixed and random parameters", reference$parameter_values, fit$parameter_values)
  if (!isTRUE(reference$is_converged)) {
    cat("Matched a nonconverged fit. No inferential comparison.\n")
    return(invisible(NULL))
  }
  stopifnot(isTRUE(fit$sdrep$pdHess))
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

# Reproduce the historical RV timing and stock-only weight series at 34a23514.
# Then check the current recipe against the two published weight tables.
check_cod_translation <- function(reference, spec, inputs) {
  original <- spec
  rv <- spec$data$index$survey == "DFO fall RV survey"
  stopifnot(all(spec$data$index$samp_time[rv] == 0.8))
  original$data$index$samp_time[rv] <- 0.75
  # The old translation stored these timings even with juveniles excluded.
  attr(original$data, "translation")$sampling_times_override <- c(
    "Fleming juvenile survey" = 9.5 / 12, "Newman Sound juvenile survey" = 9 / 12
  )
  original$data$weight <- subset(spec$data$weight, type == "stock", select = -type)
  stopifnot(isTRUE(all.equal(original$data, reference$refit_args$data,
    check.environment = FALSE, tolerance = 0)))
  check_translation(reference, tinyAM::fit_translation(original, silent = TRUE))

  fit <- tinyAM::fit_translation(spec, silent = TRUE)
  stopifnot(isTRUE(fit$is_converged), isTRUE(fit$sdrep$pdHess),
    identical(fit$assessment_provenance$assessment_id, "dfo_cod_2j3kl_2025"),
    identical(fit$assessment_provenance$translation_tier, "curated"))
  compare("Stock weights", reference$dat$W, fit$dat$W, 0)

  # Match the source rows directly to the fitted ages and years. Thousands
  # of fish times kg per fish give tonnes.
  weights <- subset(inputs, type == "catch_weight" & measure == "weight_at_age" &
    year %in% spec$years & age %in% spec$ages)
  key <- function(x) paste(x$year, x$age)
  grid <- expand.grid(year = spec$years, age = spec$ages)
  stopifnot(all(weights$unit == "kg/fish"), all(weights$value > 0),
    !anyDuplicated(key(weights)), setequal(key(weights), key(grid)))
  compare("Catch weights", weights$value[match(key(grid), key(weights))],
    as.vector(fit$dat$W_catch), 0)
  catch <- fit$obs_pred$catch
  yield <- tapply(catch$pred * weights$value[match(key(catch), key(weights))], catch$year, sum)
  biomass <- fit$pop$biomass$est
  production <- diff(biomass) + head(as.numeric(yield), -1L)
  compare("Predicted yield", as.numeric(yield), fit$pop$total_yield_pred$est)
  compare("Production", production, fit$pop$production$est)
  compare("Production rate", production / head(biomass, -1L), fit$pop$production_rate$est)
}

## Refit the 37 recipes with independent references from 34a23514 ----
folder <- "analysis/comp_assessments/results/translation-reference"
entries <- subset(tinyAM::list_translations(),
  status == "available" & (tier == "curated" | assessment_id == "ices_haddock_iceland_2026"))
ids <- entries$assessment_id
release <- "saio-2026-12-23-digitization"
paths <- setNames(file.path(folder, paste0(ids, ".rds")), ids)
# The manuscript's 20-minute deadline left no Pacific ocean perch estimates.
perch <- "afsc_pop_bsai_2024"
inputs_only <- ids == perch & !file.exists(paths)
paths[inputs_only] <- file.path(folder, paste0(perch, "-prepared.rds"))
if (!all(file.exists(paths))) {
  cli::cli_abort("Missing reference fits in {.path {folder}}. See the comparison README for setup.")
}
db <- read_database(release = release)
for (i in seq_len(nrow(entries))) {
  id <- ids[i]
  tier <- entries$tier[i]
  cat("\n", id, "using", release, "\n")
  reference <- readRDS(paths[[id]])
  if (inputs_only[i]) {
    prepared <- .test_stock(read_assessment(id, db))$dat
    stopifnot(isTRUE(all.equal(reference, prepared, check.environment = FALSE, tolerance = 0)))
    cat("Matched prepared inputs only. Original fit timed out.\n")
    next
  }
  stopifnot(startsWith(reference$assessment_provenance$tinyAM_revision, "34a23514"),
    identical(reference$assessment_provenance$translation_tier, tier))
  if (id == "dfo_cod_2j3kl_2025") {
    spec <- tinyAM::translate_assessment(id, database = db, juveniles = FALSE)
    check_cod_translation(reference, spec, read_assessment(id, db)$inputs)
    next
  }
  spec <- tinyAM::translate_assessment(id, database = db, tier = tier)
  stopifnot(isTRUE(all.equal(spec$data, reference$refit_args$data,
    check.environment = FALSE, tolerance = 0)))
  result <- run_assessment(id, database = db, tier = tier)
  expected <- if (id == "afsc_alaska_plaice_bsai_2024") "not_converged" else "converged"
  stopifnot(result$diagnostics$status == expected,
    expected == "not_converged" || nrow(result$summary) > 0L,
    identical(result$fit$assessment_provenance$translation_tier, tier),
    identical(result$fit$assessment_provenance$assessment_id, id))
  check_translation(reference, result$fit)
}
