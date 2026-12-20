# Run source("sam-results.R") from analysis/manuscript. No model fits are needed.
sam_dir <- "../sam_equivalence/manuscript"
sam_checks <- read.csv(file.path(sam_dir, "checks.csv"))
sam_joint <- read.csv(file.path(sam_dir, "joint.csv"))
sam_defaults <- read.csv(file.path(sam_dir, "default_starts.csv"))
sam_abundance <- read.csv(file.path(sam_dir, "abundance.csv"))

# Each case is one specification. Two specifications use the same cod example.
sam_models <- sam_defaults$case
sam_n_models <- length(sam_models)
sam_n_examples <- length(unique(sub("-.*$", "", sam_models)))
sam_derivatives <- subset(sam_checks, grepl("^(gradient|hessian)_[12]$", test))
stopifnot(
  sam_n_models > 0, !anyDuplicated(sam_models),
  with(sam_defaults, all(converged & pdHess)),
  setequal(sam_models, sam_checks$case), !anyDuplicated(sam_checks[c("case", "test")]),
  with(sam_checks, all(passed & difference <= tolerance)),
  nrow(sam_derivatives) == 4 * sam_n_models,
  setequal(sam_models, sam_joint$case), setequal(sam_joint$test, c("joint_1", "joint_2")),
  with(sam_joint, all(table(case, test) == 1))
)

# The optimized_objective check used SAM starts. Use the separate default fits here.
sam_joint_max <- with(sam_joint, max(abs(tinyAM - SAM)))
sam_marginal_max <- with(sam_defaults, max(abs(tinyAM - SAM)))
stopifnot(is.finite(sam_joint_max), is.finite(sam_marginal_max))

# Each model has a perturbed start and two refits omitting the last one or two years.
sam_refits <- aggregate(year ~ case + test, sam_abundance, max)
sam_refits$omitted <- with(sam_refits, ave(year, case, FUN = max) - year)
sam_expected <- with(sam_refits, ifelse(omitted == 0, "perturbed_N", paste0("retro_", year, "_N")))
sam_n_refits <- nrow(sam_refits)
sam_n_cells <- nrow(sam_abundance)
stopifnot(
  setequal(sam_models, sam_refits$case), setequal(sam_refits$omitted, 0:2),
  with(sam_refits, all(table(case, omitted) == 1)), identical(sam_refits$test, sam_expected),
  all(complete.cases(sam_abundance)),
  !anyDuplicated(sam_abundance[c("case", "test", "year", "age")]),
  all(sam_abundance$SAM > 0 & sam_abundance$tinyAM > 0)
)
sam_abundance_pct <- with(sam_abundance, 100 * max(abs(tinyAM / SAM - 1)))
stopifnot(is.finite(sam_abundance_pct))

# Format the observed maxima to two significant figures as text with a superscript exponent.
sam_scientific <- function(x) {
  parts <- strsplit(sprintf("%.1e", x), "e", fixed = TRUE)[[1]]
  sprintf("%s × 10^%d^", parts[1], as.integer(parts[2]))
}
