# From the tinyAM project root, run compare_haddock.R once before this script.

## 1. Read the saved comparison ----
root <- "analysis/sam_equivalence"
folder <- file.path(root, "results", "haddock")
source(file.path(root, "helpers", "sam_reference.R"))
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
x <- read_sam_comparison(folder, "compare_haddock.R")
fit <- x$fit
sam <- x$native

## 2. Match the SAM states, surveys and fixed effects ----
ref <- sam_reference(fit, sam, surveys = c("IBTS Q1", "IBTS Q3+Q4"))
ref$call <- quote(SAM(NShaddock_WGNSSK2026_Run1))

# Only the labels come from tinyAM. Use SAM estimates and standard errors.
fixed <- fit$fixed_par
parameters <- c(sd_r = "logSdLogN", sd_f = "logSdLogFsta", rho_f = "itrans_rho",
  sd_beta_n = "logSdLogN", sd_catch = "logSdLogObs", sd_index = "logSdLogObs",
  q = "logFpar", q_power = "logQpow")
for (i in seq_len(nrow(fixed))) {
  p <- fixed$par[i]
  k <- if (p %in% c("sd_r", "sd_f", "rho_f")) 1L else as.integer(sub(".*K", "", fixed$coef[i])) + 1L
  name <- parameters[[p]]
  value <- sam$pl[[name]][k]
  se <- sam$plsd[[name]][k]
  inverse <- switch(p, rho_f = tanh, sd_beta_n = identity, exp)
  fixed$est[i] <- inverse(value)
  fixed$se[i] <- se
  fixed$lwr[i] <- inverse(value - qnorm(.975) * se)
  fixed$upr[i] <- inverse(value + qnorm(.975) * se)
}
ref$fixed_par <- fixed

## 3. Check the independently fitted estimates before plotting ----
metrics <- c("N", "F", "ssb", "recruitment", "F_bar")
differences <- c(
  vapply(metrics, function(m) max(abs(fit$pop[[m]]$est / ref$pop[[m]]$est - 1)), numeric(1)),
  vapply(names(ref$obs_pred), function(type) {
    pred <- ref$obs_pred[[type]]$pred
    i <- is.finite(pred)
    max(abs(fit$obs_pred[[type]]$pred[i] / pred[i] - 1))
  }, numeric(1))
)
print(differences)
stopifnot(all(is.finite(differences)), all(differences < 1e-5))

## 4. Render and open the dashboard ----
background <- c(
  "### Northern Shelf haddock in 2026",
  "We fitted tinyAM from its default starting values and compared it with the archived SAM assessment. Abundance and fishing mortality at age differ by less than 0.001% between the fits.",
  "Abundance and recruitment are in thousands of fish, biomass and yield in tonnes, and mean weights in kg. SSB is mature biomass at the start of the year. Age 8 includes all older fish.",
  "Both curves use abundance-weighted mean F over ages 2 to 4. The published assessment uses the arithmetic mean. Both curves also use abundance weighting for mean M.",
  "SAM intervals are 95% Wald intervals. State standard errors include fixed-effect uncertainty. SAM provides uncertainty for baseline catchability only. Intervals are unavailable for mean F, mean M and total abundance.",
  "Only surveys were available for 2026. We repeated the 2025 catch weights to complete the tinyAM input grid and excluded 2026 yield from the comparison.",
  "The diagnostic plots describe tinyAM. The tables also show SAM predictions and standardized residuals."
)
output <- file.path(normalizePath(folder, winslash = "/"), "comparison.html")
vis_tam(model_list = list(tinyAM = fit, SAM = ref), output_file = output,
  open_file = interactive(), render_args = list(quiet = TRUE), background = background)
cat("Dashboard saved in", output, "\n")
