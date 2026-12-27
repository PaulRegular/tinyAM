# Run from the tinyAM root with the independent fits described in the README.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")

# Test each value with an absolute tolerance near zero and a relative one above 1.
compare <- function(label, x, y, tolerance = 1e-7) {
  stopifnot(length(x) > 0L, length(x) == length(y), identical(dim(x), dim(y)),
    all(is.finite(x)), all(is.finite(y)))
  difference <- abs(x - y)
  cat(label, "maximum absolute difference", max(difference), "\n")
  stopifnot(all(difference <= tolerance * pmax(1, abs(x))))
}

new_catch_weights <- c("dfo_cod_2j3kl_2025", "afsc_pollock_goa_2024")
check_translation <- function(reference, fit) {
  id <- fit$assessment_provenance$assessment_id
  original <- reference$refit_args$data
  current <- fit$refit_args$data
  if (id == "dfo_cod_2j3kl_2025") {
    # The archived comparison stored unused survey timings.
    attr(original, "translation")["sampling_times_override"] <- list(NULL)
  }
  if (id %in% new_catch_weights) {
    current$weight <- subset(current$weight, type == "stock", select = -type)
  }
  stopifnot(
    identical(reference$is_converged, fit$is_converged),
    identical(reference$opt$convergence, fit$opt$convergence),
    identical(reference$sdrep$pdHess, fit$sdrep$pdHess),
    identical(reference$assessment_provenance$database_key, fit$assessment_provenance$database_key),
    identical(reference$dat$years, fit$dat$years), identical(reference$dat$ages, fit$dat$ages),
    isTRUE(all.equal(original, current,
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
  quantities <- c("biomass", "ssb", "recruitment", "F_bar", "M_bar")
  if (!id %in% new_catch_weights) quantities <- c(quantities, "total_yield_pred", "production", "production_rate")
  compare("Production identity", diff(fit$pop$biomass$est) + head(fit$pop$total_yield_pred$est, -1L),
    fit$pop$production$est)
  for (name in quantities) {
    x <- reference$pop[[name]]
    y <- fit$pop[[name]]
    stopifnot(identical(x$year, y$year), identical(x$unit, y$unit))
    compare(name, x$est, y$est)
    # tinyAM reports fitted yield without a separate annual SE.
    if (name != "total_yield_pred") compare(paste(name, "SE"), x$se, y$se)
  }
}

# Independently reconstruct yield and production from the supplied catch weights.
check_catch_weights <- function(reference, fit, inputs) {
  spec <- fit$refit_args
  compare("Stock weights", reference$dat$W, fit$dat$W, 0)

  # Match the source rows directly to the fitted ages and years. Thousands
  # of fish times kg per fish give tonnes.
  weights <- subset(inputs, type == "catch_weight" & measure == "weight_at_age" &
    year %in% spec$years & age %in% spec$ages)
  key <- function(x) paste(x$year, x$age)
  grid <- expand.grid(year = spec$years, age = spec$ages)
  stopifnot(all(weights$unit %in% c("kg/fish", "kg")), all(weights$value > 0),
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

## Check the 36 attempted assessments and the preliminary pilot from 34a23514 ----
folder <- "analysis/comp_assessments/results/translation-reference"
cases <- read.csv("analysis/comp_assessments/results/tables/table_s1.csv", fileEncoding = "UTF-8")
ids <- c(cases$assessment_id[cases$outcome != "Not fit"], "ices_haddock_iceland_2026")
registry <- tinyAM::list_translations()
entries <- registry[match(ids, registry$assessment_id), ]
stopifnot(length(ids) == 37L, identical(ids, entries$assessment_id), !any(entries$blocked))
release <- .saio_comparison_release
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
    spec <- tinyAM::translate_assessment(id, database = db, tier = tier)
    args <- spec[intersect(names(spec), names(formals(tinyAM::prepare_tam)))]
    prepared <- do.call(tinyAM::prepare_tam, args)
    stopifnot(isTRUE(all.equal(reference, prepared, check.environment = FALSE, tolerance = 0)))
    cat("Matched prepared inputs only. Original fit timed out.\n")
    next
  }
  stopifnot(startsWith(reference$assessment_provenance$tinyAM_revision, "34a23514"),
    identical(reference$assessment_provenance$translation_tier, tier))
  result <- .run_assessment(id, database = db, tier = tier)
  expected <- if (id == "afsc_alaska_plaice_bsai_2024") "not_converged" else "converged"
  stopifnot(result$diagnostics$status == expected,
    expected == "not_converged" || nrow(result$summary) > 0L,
    identical(result$fit$assessment_provenance$translation_tier, tier),
    identical(result$fit$assessment_provenance$assessment_id, id))
  check_translation(reference, result$fit)
  if (id %in% new_catch_weights) {
    check_catch_weights(reference, result$fit, read_assessment(id, db)$inputs)
  }
}
