# Source from the tinyAM root to run all five models and build the review tables.
# For one model, open check_samjr.R. To inspect saved results, open plot_samjr.R.

## 1. Choose the comparisons ----
selection <- "all"  # all, baseline, covariance or testmore
args <- if (interactive()) character() else commandArgs(TRUE)
source("analysis/sam_equivalence/samjr_helpers.R")
source("analysis/sam_equivalence/samjr_testmore.R")
revision <- if (length(args)) samjr_setup(args[1L]) else samjr_setup()
if (length(args) > 1L) selection <- args[2L]
selection <- match.arg(selection, c("all", "baseline", "covariance", "testmore"))
printed_cases <- c("nscodXtraSd", "codIN3Ben", "nscodcovar")
cases <- switch(selection, all = c("nscodbiopro", printed_cases),
  baseline = "nscodbiopro", covariance = "nscodcovar", testmore = printed_cases)
root <- "analysis/sam_equivalence/results"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
writeLines(c(paste("SAM revision:", revision),
  "SAMjr fixtures: 0384774a3f2f8ec3dc3330375998bd73ef6bbe7c",
  capture.output(sessionInfo())), file.path(root, "sessionInfo.txt"))

## 2. Fit SAM once per model and check the printed SAMjr output ----
failed <- FALSE
native_fits <- list()
for (case in cases) {
  folder <- file.path(root, "fixtures", case)
  samjr_fixture(case, folder)
  output <- file.path(root, "testmore", case)
  out <- if (selection == "testmore") output else file.path(root, "samjr", case)
  sam_trace <- capture.output(
    native <- samjr_attempt(samjr_source_models(case, folder, stockassessment::sam.fit),
      out, "source-failure.txt")
  )
  if (inherits(native, "error")) {
    failed <- TRUE
    next
  }
  if (selection != "testmore") native_fits[[case]] <- native

  if (!case %in% printed_cases) next
  testmore_trace <- capture.output(
    printed <- samjr_attempt(samjr_testmore(case, folder, output, native),
      output, append = selection == "testmore")
  )
  if (!inherits(printed, "error")) print(printed)
  failed <- failed || inherits(printed, "error") || any(!printed$output_match | !printed$numerical_success)
}

## 3. Run the single-model checks and save each comparison ----
runs <- list()
for (case in names(native_fits)) {
  native <- native_fits[[case]]
  if (case == "nscodXtraSd") names(native) <- c("standard", "extra_sd")
  out <- file.path(root, "samjr", case)
  saveRDS(native, file.path(out, "native.rds"))
  for (name in names(native)) {
    label <- paste(case, name, sep = "-")
    result <- samjr_attempt(samjr_compare(native[[name]], label),
      out, paste0(name, "-failure.txt"), append = TRUE)
    saveRDS(result, file.path(out, paste0(name, ".rds")))
    if (inherits(result, "error")) {
      failed <- TRUE
      next
    }
    write.csv(result$checks, file.path(out, paste0(name, "-checks.csv")), row.names = FALSE)
    if (any(!result$checks$passed)) {
      print(subset(result$checks, !passed))
      failed <- TRUE
    }
    runs[[label]] <- result
  }
}
if (failed) stop("At least one comparison failed. See results/ for details.")

## 4. Refit all five models from tinyAM defaults ----
# These fits are independent of the SAM starts used in check_samjr.R.
if (selection == "all") {
  stopifnot(length(runs) == 5L)
  defaults <- list()
  for (model in names(runs)) {
    x <- runs[[model]]
    s <- x$input
    stopifnot(is.null(s$settings$start_par))
    default_fit <- do.call(fit_tam, c(
      list(data = s$obs, years = s$years, ages = s$ages, silent = TRUE), s$settings
    ))
    defaults[[model]] <- data.frame(
      case = model, SAM = x$native$opt$objective, tinyAM = default_fit$opt$objective,
      difference = abs(default_fit$opt$objective - x$native$opt$objective),
      converged = default_fit$is_converged, pdHess = default_fit$sdrep$pdHess,
      max_gradient = max(abs(default_fit$gradient))
    )
    testthat::test_that(paste(model, "converges from tinyAM defaults"), {
      testthat::expect_null(default_fit$refit_args$start_par)
      testthat::expect_true(default_fit$is_converged)
      testthat::expect_true(default_fit$sdrep$pdHess)
      testthat::expect_lt(defaults[[model]]$difference, 1e-4)
    })
  }
  defaults <- do.call(rbind, defaults)
  print(defaults, digits = 10, row.names = FALSE)
}

## 5. Save the complete review separately from the manuscript ----
if (selection == "all") {
  checks <- do.call(rbind, lapply(runs, `[[`, "checks"))
  joint <- do.call(rbind, lapply(runs, `[[`, "joint"))
  abundance <- do.call(rbind, lapply(runs, `[[`, "abundance"))
  testthat::test_that("all five models contribute their checks and refits", {
    testthat::expect_identical(unique(checks$case), names(runs))
    testthat::expect_equal(nrow(checks), 167L)
    testthat::expect_true(all(checks$passed))
    testthat::expect_equal(as.integer(table(joint$case)), rep(2L, 5))
    testthat::expect_equal(nrow(unique(abundance[c("case", "test")])), 15L)
  })
  out <- file.path(root, "review")
  dir.create(out, showWarnings = FALSE)
  write.csv(checks, file.path(out, "checks.csv"), row.names = FALSE)
  # Keep enough digits to recover small differences between paired estimates.
  tables <- list(joint = joint, default_starts = defaults, abundance = abundance)
  for (name in names(tables)) {
    values <- tables[[name]]
    values$SAM <- sprintf("%.17g", values$SAM)
    values$tinyAM <- sprintf("%.17g", values$tinyAM)
    write.csv(values, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  }
  cat("Review tables saved in", out, "\n")
}
cat("SAMjr comparisons passed for", selection, "\n")
