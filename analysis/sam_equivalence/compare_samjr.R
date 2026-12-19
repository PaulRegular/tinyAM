# Run from the repository root with R 4.4 and the pinned SAM library:
# Rscript analysis/sam_equivalence/compare_samjr.R SAM-library [testmore|baseline|covariance|all]

## 1. Setup ----
# In RStudio set SAM_LIBRARY if necessary, then select the group below.
selection <- "all"  # all, baseline, covariance or testmore
args <- if (interactive()) character() else commandArgs(TRUE)
source("analysis/sam_equivalence/samjr_helpers.R")
source("analysis/sam_equivalence/samjr_testmore.R")
revision <- samjr_setup(if (length(args)) args[1L] else Sys.getenv("SAM_LIBRARY"))
if (length(args) > 1L) selection <- args[2L]
selection <- match.arg(selection, c("testmore", "baseline", "covariance", "all"))
dir.create("analysis/sam_equivalence/results", recursive = TRUE, showWarnings = FALSE)
root <- normalizePath("analysis/sam_equivalence/results", mustWork = TRUE)
writeLines(c(paste("SAM revision:", revision),
  "SAMjr fixtures: 0384774a3f2f8ec3dc3330375998bd73ef6bbe7c",
  capture.output(sessionInfo())), file.path(root, "sessionInfo.txt"))

## 2. Compare printed SAMjr output ----
failed <- FALSE
if (selection %in% c("testmore", "covariance", "all")) {
  cases <- if (selection == "covariance") "nscodcovar" else c("codIN3Ben", "nscodXtraSd", "nscodcovar")
  for (case in cases) {
    folder <- file.path(root, "fixtures", case)
    samjr_fixture(case, folder)
    output <- file.path(root, "testmore", case)
    testmore_trace <- capture.output(
      result <- tryCatch(samjr_testmore(case, folder, output), error = function(e) e)
    )
    if (inherits(result, "error")) {
      writeLines(conditionMessage(result), file.path(output, "failure.txt"))
      cat(case, "FAILED:", conditionMessage(result), "\n")
      failed <- TRUE
    } else {
      unlink(file.path(output, "failure.txt"))
      print(result)
      failed <- failed || any(!result$output_match | !result$numerical_success)
    }
  }
}

## 3. Compare the likelihoods and refits ----
cases <- switch(selection, testmore = character(), baseline = "nscodbiopro", covariance = "nscodcovar",
  all = c("nscodbiopro", "nscodXtraSd", "codIN3Ben", "nscodcovar"))
for (case in cases) {
  folder <- file.path(root, "fixtures", case)
  samjr_fixture(case, folder)
  warnings <- character()
  sam_trace <- capture.output(
    native <- tryCatch(withCallingHandlers(
      samjr_source_models(case, folder, stockassessment::sam.fit),
      warning = function(w) warnings <<- c(warnings, conditionMessage(w))), error = function(e) e)
  )
  out <- file.path(root, "samjr", case)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (inherits(native, "error")) {
    writeLines(c(warnings, conditionMessage(native)), file.path(out, "source-failure.txt"))
    failed <- TRUE
    next
  }
  if (case == "nscodXtraSd") names(native) <- c("standard", "extra_sd")
  saveRDS(native, file.path(out, "native.rds"))
  unlink(file.path(out, "source-failure.txt"))
  for (name in names(native)) {
    label <- paste(case, name, sep = "-")
    result <- tryCatch(withCallingHandlers(samjr_compare(native[[name]], label),
      warning = function(w) warnings <<- c(warnings, conditionMessage(w))), error = function(e) e)
    saveRDS(result, file.path(out, paste0(name, ".rds")))
    if (inherits(result, "error")) {
      writeLines(conditionMessage(result), file.path(out, paste0(name, "-failure.txt")))
      cat(label, "FAILED:", conditionMessage(result), "\n")
      failed <- TRUE
    } else {
      unlink(file.path(out, paste0(name, "-failure.txt")))
      write.csv(result$checks, file.path(out, paste0(name, "-checks.csv")), row.names = FALSE)
      if (any(!result$checks$passed)) print(subset(result$checks, !passed))
      failed <- failed || any(!result$checks$passed)
    }
  }
  writeLines(unique(warnings), file.path(out, "warnings.txt"))
}
if (failed) stop("At least one comparison failed. See results/ for details.")
cat("SAMjr comparisons passed for", selection, "\n")
