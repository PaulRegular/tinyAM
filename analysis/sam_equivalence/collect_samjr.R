# Rebuild the review tables from the five saved comparisons. This runs five
# new default-start fits. For the published draft values, open review_samjr.R.
# Run from the tinyAM root. See README.md for the original R environment.

## 1. Read the comparisons ----
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
library(testthat)

root <- "analysis/sam_equivalence"
paths <- c("nscodbiopro/baseline", "nscodXtraSd/standard", "nscodXtraSd/extra_sd",
           "codIN3Ben/baseline", "nscodcovar/ESTMATED")
files <- file.path(root, "results", "samjr", paste0(paths, ".rds"))
failures <- c(file.path(dirname(files), "source-failure.txt"),
              sub("[.]rds$", "-failure.txt", files))
stopifnot(all(file.exists(files)), !any(file.exists(failures)))
models <- sub("/", "-", paths)
runs <- setNames(lapply(files, readRDS), models)
checks <- do.call(rbind, lapply(runs, `[[`, "checks"))
joint <- do.call(rbind, lapply(runs, `[[`, "joint"))

test_that("each fit has its own successful checks", {
  for (model in models) {
    z <- runs[[model]]$checks
    expect_true(nrow(z) > 0 && all(z$case == model))
    expect_true(all(z$passed))
    expect_equal(NROW(runs[[model]]$joint), 2L, info = "Rebuild older fits with compare_samjr.R")
  }
})

## 2. Fit independently from tinyAM defaults ----
# To inspect a single fit, set model <- models[1] and run the loop body.
# The saved matched fit used SAM estimates as starts. Do not use it here.
defaults <- list()
for (model in models) {
  x <- runs[[model]]
  s <- x$input
  stopifnot(is.null(s$settings$start_par))
  default_fit <- do.call(tinyAM::fit_tam, c(
    list(data = s$obs, years = s$years, ages = s$ages, silent = TRUE), s$settings
  ))
  defaults[[model]] <- data.frame(
    case = model, SAM = x$native$opt$objective, tinyAM = default_fit$opt$objective,
    difference = abs(default_fit$opt$objective - x$native$opt$objective),
    converged = default_fit$is_converged, pdHess = default_fit$sdrep$pdHess,
    max_gradient = max(abs(default_fit$gradient))
  )
  print(defaults[[model]], digits = 10, row.names = FALSE)
  test_that(paste(model, "converges from tinyAM defaults"), {
    expect_null(default_fit$refit_args$start_par)
    expect_true(default_fit$is_converged)
    expect_true(default_fit$sdrep$pdHess)
    expect_lt(defaults[[model]]$difference, 1e-4)
  })
}
defaults <- do.call(rbind, defaults)

## 3. Pair estimates of numbers at age by calendar year ----
# The tinyAM retrospective also contains the full fit. Use the terminal
# year to select each shortened series, never the position in the list.
pairs <- list()
for (model in models) {
  x <- runs[[model]]
  last <- max(x$input$years)
  for (omit in 0:2) {
    terminal <- as.character(last - omit)
    if (omit == 0) {
      sam_fit <- x$perturbed$SAM
      tiny_fit <- x$perturbed$tinyAM
      check <- "perturbed_N"
    } else {
      sam_fit <- x$retro$SAM[[terminal]]
      tiny_fit <- x$retro$tinyAM$fits[[1]][[terminal]]
      check <- paste0("retro_", terminal, "_N")
    }
    sam_N <- exp(t(sam_fit$pl$logN))
    tiny_N <- tiny_fit$rep$N
    years <- as.integer(sam_fit$data$years)
    ages <- sam_fit$conf$minAge:sam_fit$conf$maxAge
    stopifnot(identical(max(years), as.integer(terminal)),
      identical(years, as.integer(rownames(tiny_N))),
      identical(ages, as.integer(colnames(tiny_N))), identical(dim(sam_N), dim(tiny_N)))
    pair <- expand.grid(year = years, age = ages, KEEP.OUT.ATTRS = FALSE)
    pair$case <- model
    pair$test <- check
    pair$SAM <- as.vector(sam_N)
    pair$tinyAM <- as.vector(tiny_N)
    pairs[[paste(model, check)]] <- pair
  }
}
abundance <- do.call(rbind, pairs)
test_that("five perturbed fits and ten peels reproduce the original N checks", {
  expect_length(pairs, 15)
  for (p in pairs) {
    i <- checks$case == p$case[1] & checks$test == p$test[1]
    expect_equal(max(abs(p$tinyAM / p$SAM - 1)), checks$difference[i])
  }
})

## 4. Write a separate local review, preserving the manuscript tables ----
out <- file.path(root, "results", "review")
dir.create(out, showWarnings = FALSE)
# Retain enough digits to recover the small differences from the paired values.
for (name in c("joint", "default_starts", "abundance")) {
  values <- switch(name, joint = joint, default_starts = defaults, abundance = abundance)
  values$SAM <- sprintf("%.17g", values$SAM)
  values$tinyAM <- sprintf("%.17g", values$tinyAM)
  write.csv(values, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}
write.csv(checks, file.path(out, "checks.csv"), row.names = FALSE)
cat("Review tables saved in", out, "\n")
