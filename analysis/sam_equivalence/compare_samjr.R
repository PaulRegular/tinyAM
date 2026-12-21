# Run from the tinyAM project root. Each model also produces a saved comparison
# for render_samjr.R. Only a complete run replaces the four tables for the paper.

## 1. Choose all models or one name from the list below ----
model <- "all"
check_printed <- FALSE  # Also reproduce the printed SAMjr examples, where available.
models <- c("nscodbiopro-baseline", "nscodXtraSd-standard", "nscodXtraSd-extra_sd",
            "codIN3Ben-baseline", "nscodcovar-ESTMATED")
if (!model %in% c("all", models)) stop("Choose 'all' or a model listed in section 1.")
if (model != "all") models <- model

source("analysis/sam_equivalence/helpers/samjr_helpers.R")
source("analysis/sam_equivalence/helpers/samjr_testmore.R")
revision <- samjr_setup()
root <- "analysis/sam_equivalence/results"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
writeLines(c(paste("SAM revision:", revision),
  "SAMjr fixtures: 0384774a3f2f8ec3dc3330375998bd73ef6bbe7c",
  capture.output(sessionInfo())), file.path(root, "sessionInfo.txt"))

## 2. Fit SAM to the original example inputs ----
native_fits <- list()
for (case in unique(sub("-.*", "", models))) {
  folder <- file.path(root, "fixtures", case)
  samjr_fixture(case, folder, check_printed)
  specs <- samjr_specs(case, folder)
  native <- list()
  for (variant in names(specs)) {
    label <- paste(case, variant, sep = "-")
    # The optional printed comparison of catch SDs requires both variants.
    if (!check_printed && !label %in% models) next
    s <- specs[[variant]]
    out <- file.path(root, "samjr", label)
    message("Fitting SAM for ", label)
    sam_trace <- capture.output(
      native[[variant]] <- samjr_attempt(stockassessment::sam.fit(s$data, s$conf, s$pl), out)
    )
    native_fits[[label]] <- native[[variant]]
  }
  if (check_printed && case != "nscodbiopro") {
    output <- file.path(root, "testmore", case)
    testmore_trace <- capture.output(
      printed <- samjr_attempt(samjr_testmore(case, folder, output, specs, native), output)
    )
    print(printed)
    stopifnot(all(printed$output_match), all(printed$numerical_success))
  }
}

## 3. Check the likelihoods, estimates and refits from matched starts ----
runs <- list()
for (label in models) {
  out <- file.path(root, "samjr", label)
  result <- samjr_attempt(samjr_compare(native_fits[[label]], label, length(models) == 1L),
    out, append = TRUE)
  write.csv(result$checks, file.path(out, "checks.csv"), row.names = FALSE)
  if (any(!result$checks$passed)) {
    print(subset(result$checks, !passed))
    stop("Numerical checks failed for ", label)
  }
  runs[[label]] <- result
}

## 4. Fit independently from tinyAM defaults and save the dashboard inputs ----
defaults <- list()
for (label in models) {
  x <- runs[[label]]
  s <- x$input
  out <- file.path(root, "samjr", label)
  stopifnot(is.null(s$settings$start_par))
  default_fit <- samjr_attempt(do.call(fit_tam, c(
    list(data = s$obs, years = s$years, ages = s$ages, silent = TRUE), s$settings
  )), out, append = TRUE)
  defaults[[label]] <- data.frame(
    case = label, SAM = x$native$opt$objective, tinyAM = default_fit$opt$objective,
    difference = abs(default_fit$opt$objective - x$native$opt$objective),
    converged = default_fit$is_converged, pdHess = default_fit$sdrep$pdHess,
    max_gradient = max(abs(default_fit$gradient))
  )
  testthat::test_that(paste(label, "converges from tinyAM defaults"), {
    testthat::expect_null(default_fit$refit_args$start_par)
    testthat::expect_true(default_fit$is_converged)
    testthat::expect_true(default_fit$sdrep$pdHess)
    testthat::expect_lt(defaults[[label]]$difference, 1e-4)
  })
  runs[[label]]$default_fit <- default_fit
  saveRDS(list(fit = default_fit, native = x$native, checks = x$checks,
    default_starts = defaults[[label]], SAM_revision = revision), file.path(out, "comparison.rds"))
}
defaults <- do.call(rbind, defaults)
print(defaults, digits = 10, row.names = FALSE)

## 5. Combine the results and save the complete tables for plot_samjr.R ----
checks <- do.call(rbind, lapply(runs, `[[`, "checks"))
joint <- do.call(rbind, lapply(runs, `[[`, "joint"))
abundance <- do.call(rbind, lapply(runs, `[[`, "abundance"))
if (model == "all") {
  testthat::test_that("all five models contribute their checks and refits", {
    testthat::expect_identical(unique(checks$case), models)
    testthat::expect_equal(nrow(checks), 167L)
    testthat::expect_true(all(checks$passed))
    testthat::expect_equal(as.integer(table(joint$case)), rep(2L, 5))
    testthat::expect_equal(nrow(unique(abundance[c("case", "test")])), 15L)
  })
  write.csv(checks, file.path(root, "checks.csv"), row.names = FALSE)
  # Keep enough digits to recover small differences between paired estimates.
  tables <- list(joint = joint, default_starts = defaults, abundance = abundance)
  for (name in names(tables)) {
    values <- tables[[name]]
    values$SAM <- sprintf("%.17g", values$SAM)
    values$tinyAM <- sprintf("%.17g", values$tinyAM)
    write.csv(values, file.path(root, paste0(name, ".csv")), row.names = FALSE)
  }
  cat("Tables saved in", root, "\n")
}
cat("SAMjr comparisons passed for", model, "\n")
