# Deterministic tests of the SAMjr-style runner, without fitting or downloads.
# Run from the repository root with source("analysis/sam_equivalence/helpers/test_testmore.R").
source("analysis/sam_equivalence/helpers/samjr_testmore.R")
source("analysis/sam_equivalence/helpers/samjr_helpers.R")
source("analysis/sam_equivalence/helpers/sam_reference.R")
folder <- tempfile("samjr-testmore-"); dir.create(folder)
expected <- file.path(folder, "expected")
actual <- file.path(folder, "actual")
writeBin(charToRaw("value 1.000\n"), expected)
for (text in c("value 1.000\n", "value 1.000\r\n")) {
  writeBin(charToRaw(text), actual)
  stopifnot(samjr_output_match(actual, expected))
}
for (text in c("value 1.001\n", "value 1.000 \n", "value 1.000", " value 1.000\n")) {
  writeBin(charToRaw(text), actual)
  stopifnot(!samjr_output_match(actual, expected))
}
fits <- list(Standard = list(opt = list(objective = 10, par = numeric(2))),
  XtraSd = list(opt = list(objective = 9, par = numeric(3))))
table <- samjr_modeltable(fits)
stopifnot(identical(rownames(table), c("XtraSd", "Standard")),
  identical(unname(table[, "#par"]), c(3, 2)),
  identical(unname(table[, "AIC"]), c(24, 24)),
  is.na(table["XtraSd", 4L]), table["Standard", 4L] == 1 - pchisq(2, 1))
old <- options(digits = 3L, width = 120L)
samjr_write_output("codIN3Ben", list(list(opt = list(objective = 751.6052))), actual)
stopifnot(identical(getOption("digits"), 3L), identical(getOption("width"), 120L),
  identical(rawToChar(samjr_output_bytes(actual)), "751.6052 \n"))
options(old)
writeLines(c("log(L) #par AIC", "ESTMATED -276.9702 18 589.9404",
  "ASSIGNEDcor -276.9702 17 587.9404"), expected)
samjr_write_output("nscodcovar", list(ESTMATED = list(opt = list(objective = 276.9702,
  par = numeric(18)))), actual)
stopifnot(samjr_estimated_covariance_match(actual, expected), !samjr_output_match(actual, expected))
for (logit in c(-2, 0, 1.5)) {
  h <- 1e-4
  y <- samjr_rho_distance(logit + c(-h, 0, h))
  derivative <- samjr_rho_distance_derivatives(logit)
  stopifnot(abs(derivative[["first"]] - (y[3L] - y[1L]) / (2 * h)) < 1e-7,
    abs(derivative[["second"]] - (y[1L] - 2 * y[2L] + y[3L]) / h^2) < 1e-5)
}
# The source workflow must use supplied starts, not call a real fitter or run
# downstream forecasts/outputs. It must restore the working directory on error.
writeLines(c("library(samjr)", "par <- list(logN = 123)",
  "fit <- sam.fit(list(obs = 456), list(age = 1), par)",
  "stop('Downstream expression must not run')"), file.path(folder, "script.R"))
cwd <- getwd()
models <- samjr_specs("codIN3Ben", folder)
stopifnot(identical(models$baseline$pl$logN, 123), identical(getwd(), cwd))
testthat::test_that("both catch-SD variants retain their own source starts", {
  writeLines(c("fit <- sam.fit(1, 2, 3)", "fit2 <- sam.fit(1, 4, 5)",
    "stop('Downstream expression must not run')"), file.path(folder, "script.R"))
  specs <- samjr_specs("nscodXtraSd", folder)
  testthat::expect_named(specs, c("standard", "extra_sd"))
  testthat::expect_equal(specs$standard$pl, 3)
  testthat::expect_equal(specs$extra_sd$pl, 5)
})
writeLines("stop('source failure')", file.path(folder, "script.R"))
error <- try(samjr_specs("codIN3Ben", folder), silent = TRUE)
stopifnot(inherits(error, "try-error"), identical(getwd(), cwd))
testthat::test_that("a failed fit is recorded and a successful retry clears its error", {
  failure <- file.path(folder, "failure.txt")
  testthat::expect_error(
    suppressWarnings(samjr_attempt({ warning("first"); stop("failed") }, folder)),
    "failed"
  )
  testthat::expect_equal(readLines(failure), "failed")
  suppressWarnings(samjr_attempt(warning("second"), folder, append = TRUE))
  testthat::expect_false(file.exists(failure))
  testthat::expect_equal(readLines(file.path(folder, "warnings.txt")), c("first", "second"))
})
testthat::test_that("abundance pairs preserve calendar years and ages", {
  N <- matrix(1:6, 3, dimnames = list(2001:2003, 2:3))
  native <- list(data = list(years = 2001:2003), conf = list(minAge = 2L, maxAge = 3L),
    pl = list(logN = log(t(N))))
  fit <- list(rep = list(N = N))
  pair <- samjr_abundance(native, fit, "example", "perturbed_N", 2003)
  testthat::expect_equal(pair$SAM, pair$tinyAM)
  testthat::expect_equal(pair$tinyAM[pair$year == 2002 & pair$age == 3], 5)
  testthat::expect_error(samjr_abundance(native, fit, "example", "perturbed_N", 2002))
  fit$rep$N <- N[, 2:1]
  testthat::expect_error(samjr_abundance(native, fit, "example", "perturbed_N", 2003))
  fit$rep$N <- N[3:1, ]
  testthat::expect_error(samjr_abundance(native, fit, "example", "perturbed_N", 2003))
})
testthat::test_that("dashboards direct users to the right comparison and reject matched starts", {
  path <- file.path(folder, "comparison.rds")
  testthat::expect_error(read_sam_comparison(folder, "compare_samjr.R"), "compare_samjr.R")
  saveRDS(list(), path)
  testthat::expect_error(read_sam_comparison(folder, "compare_haddock.R"), "compare_haddock.R")
  x <- list(fit = structure(list(is_converged = TRUE, refit_args = list(start_par = 1)), class = "tam_fit"),
            native = structure(list(), class = "sam"))
  saveRDS(x, path)
  testthat::expect_error(read_sam_comparison(folder, "compare_samjr.R"), "tinyAM defaults")
})
stopifnot(normalizePath(dirname(normalizePath(folder))) == normalizePath(tempdir()))
unlink(folder, recursive = TRUE)
cat("SAMjr-style runner: deterministic checks passed.\n")
