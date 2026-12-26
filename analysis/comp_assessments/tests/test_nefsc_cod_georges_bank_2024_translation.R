pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")
database <- read_database()
record <- read_assessment("nefsc_cod_georges_bank_2024", database)
original <- record
for (fit in c(FALSE, TRUE)) {
  stock <- .assessment_stock(record, do_fit = fit, silent = TRUE)
  stopifnot(inherits(stock$error, "error"),
    grepl("original catch/survey age inputs",
      gsub("[[:space:]]+", " ", conditionMessage(stock$error)), fixed = TRUE),
    stock$env$fit_stage == "source_readiness", is.null(stock$env$obs),
    is.null(stock$env$fit), is.null(stock$env$fit_model),
    is.null(stock$env$retry_start), is.null(stock$env$start_par),
    identical(record, original))
  result <- run_assessment("nefsc_cod_georges_bank_2024", database,
    fit = fit, cache = FALSE)
  stopifnot(result$diagnostics$status == "source_readiness_failed",
    result$diagnostics$translation_tier == "preliminary",
    any(grepl("Georges Bank cod", result$background, fixed = TRUE)),
    any(grepl("source_reviews/nefsc_cod_georges_bank.md", result$background, fixed = TRUE)),
    is.null(result$fit), is.null(result$obs), is.null(result$ref),
    is.null(result$summary), is.null(result$differences),
    is.null(result$dashboard_file), is.na(result$diagnostics$objective),
    is.na(result$diagnostics$optimizer_code),
    is.na(result$diagnostics$sdreport_success), identical(record, original))
}
cat("GB cod is source-blocked before preparation/fitting; no comparison is fabricated.\n")
