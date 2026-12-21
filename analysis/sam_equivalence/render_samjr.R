# From the tinyAM project root, run compare_samjr.R once before this script.

## 1. Choose a saved model ----
# Other models: nscodbiopro-baseline, nscodXtraSd-standard, nscodXtraSd-extra_sd, codIN3Ben-baseline.
model <- "nscodcovar-ESTMATED"
root <- "analysis/sam_equivalence"
folder <- file.path(root, "results", "samjr", model)
source(file.path(root, "helpers", "sam_reference.R"))
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
x <- read_sam_comparison(folder, "compare_samjr.R")
fit <- x$fit
sam <- x$native

## 2. Compare the independently fitted models ----
ref <- sam_reference(fit, sam, surveys = c("Survey 1", "Survey 2"))
print(data.frame(model, SAM = sam$opt$objective, tinyAM = fit$opt$objective,
  difference = abs(fit$opt$objective - sam$opt$objective)), digits = 12)

## 3. Render and open the dashboard ----
background <- c(
  paste("### SAM and tinyAM for", model),
  "We fitted tinyAM from its default starting values. The SAM estimates come from the same cod example.",
  "Abundance is in thousands of fish, biomass and yield in tonnes, and mean weights in kg. SAM yield is missing for survey-only years.",
  "Both models use the same ages and abundance weighting for mean F and M. The SAM curves show 95% Wald intervals where available. SAM intervals are unavailable for these means and total abundance.",
  "The diagnostics and parameter estimates describe tinyAM. The tables also show SAM predictions and standardized residuals."
)
output <- file.path(normalizePath(folder, winslash = "/"), "comparison.html")
vis_tam(model_list = list(tinyAM = fit, SAM = ref), output_file = output,
  open_file = interactive(), render_args = list(quiet = TRUE), background = background)
cat("Dashboard saved in", output, "\n")
