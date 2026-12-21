# Northern Shelf haddock, 2026. Run from the tinyAM project root.
# Run render_haddock.R afterward to open the comparison dashboard.

## 1. Load the archived SAM assessment ----
root <- "analysis/sam_equivalence"
source(file.path(root, "helpers", "samjr_helpers.R"))
revision <- samjr_setup()
output <- file.path(root, "results", "haddock")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
input <- file.path(output, "run_model.RData")
model_url <- paste0("https://stockassessment.org/datadisk/stockassessment/userdirs/",
  "user3/NShaddock_WGNSSK2026_Run1/run/model.RData")

# Verify the download before keeping a local copy or loading any objects.
archive <- input
if (!file.exists(input)) {
  archive <- tempfile(fileext = ".RData")
  utils::download.file(model_url, archive, mode = "wb")
}
input_md5 <- unname(tools::md5sum(archive))
if (!identical(input_md5, "3ae172debf40dbc59d202335d9d08371")) {
  cli::cli_abort("The checksum of {.file {archive}} differs from the archived 2026 SAM assessment.")
}
if (archive != input) stopifnot(file.copy(archive, input))
env <- new.env()
load(input, env)
native <- env$fit
cf <- native$conf
src <- native$data
stopifnot(cf$minAge == 0, cf$maxAge == 8, cf$initState == 0,
  all(cf$logNMeanAssumption == 0), all(cf$fracMixN == 0), cf$fracMixF == 0,
  all(cf$fracMixObs == 0), all(as.character(cf$obsCorStruct) == "ID"),
  all(src$propF == 0), all(src$propM == 0), cf$corFlag == 2,
  identical(as.numeric(cf$keyLogFsta[1L, ]), 0:8 + 0),
  cf$stockWeightModel == 0, cf$catchWeightModel == 0)
years <- as.integer(src$years)
ages <- 0:8
stopifnot(identical(years, 1972:2026))

## 2. Translate the observations and biological inputs ----
grid <- expand.grid(year = years, age = ages)
aux <- as.data.frame(src$aux)
names(aux)[1:3] <- c("year", "fleet", "age")
cells <- cbind(aux$fleet, aux$age + 1L)
key <- function(x) factor(ifelse(x < 0, NA, paste0("K", x)))

catch <- grid
rows <- match(paste(grid$year, grid$age), paste(aux$year[aux$fleet == 1], aux$age[aux$fleet == 1]))
catch$obs <- exp(src$logobs[aux$fleet == 1])[rows]
catch$sd_key <- key(cf$keyVarObs[1L, catch$age + 1L])
catch$unit <- "thousand fish"

i <- which(aux$fleet > 1)
index <- data.frame(year = aux$year[i], age = aux$age[i], obs = exp(src$logobs[i]),
  survey = ifelse(aux$fleet[i] == 2L, "IBTS Q1", "IBTS Q3+Q4"),
  samp_time = src$sampleTimes[aux$fleet[i]])
index$q_key <- key(cf$keyLogFpar[cells[i, , drop = FALSE]])
index$sd_key <- key(cf$keyVarObs[cells[i, , drop = FALSE]])
index$q_power_group <- key(cf$keyQpow[cells[i, , drop = FALSE]])
index$relative_sd <- ifelse(is.finite(src$weight[i]), 1 / sqrt(src$weight[i]), 1)

catch_weights <- matrix(src$catchMeanWeight, nrow = dim(src$catchMeanWeight)[1L])
stopifnot(ncol(catch_weights) == length(ages))
if (nrow(catch_weights) == length(years) - 1L) {
  # The survey-only final year has no catch-weight input in SAM. This padding
  # satisfies tinyAM's complete grid but enters neither likelihood nor SSB.
  catch_weights <- rbind(catch_weights, catch_weights[nrow(catch_weights), ])
  cat("The comparison excludes yield in the survey-only year 2026.\n")
}
weight <- rbind(transform(grid, obs = as.vector(src$stockMeanWeight), type = "stock", unit = "kg"),
  transform(grid, obs = as.vector(catch_weights), type = "catch", unit = "kg"))
maturity <- transform(grid, obs = as.vector(src$propMat), spawn_time = 0)
# The youngest age has no older-cohort survival residual. Avoid a design
# column for its separate recruitment SD, which R_settings already estimates.
survival_keys <- cf$keyVarLogN
survival_keys[1L] <- survival_keys[2L]
pop <- transform(grid, M = as.vector(src$natMor), N_sd_key = key(survival_keys[age + 1L]))
obs <- list(catch = catch, index = index, weight = weight, maturity = maturity, pop_covariates = pop)
check_tam_data(obs)

## 3. Fit from tinyAM defaults before using SAM estimates ----
fitted <- samjr_attempt(fit_tam(
  data = obs, years = years, ages = ages,
  N_settings = list(process = "iid", init = "latent", sd_form = ~0 + N_sd_key),
  R_settings = list(process = "rw", init = "latent"),
  F_settings = list(process = "cor_rw", mu_form = NULL,
    mean_ages = seq.int(cf$fbarRange[1L], cf$fbarRange[2L])),
  M_settings = list(process = "off", mu_supplied = ~M),
  catch_settings = list(sd_form = ~0 + sd_key),
  index_settings = list(q_form = ~0 + q_key + q_power(N, by = q_power_group),
    sd_form = ~0 + sd_key, sd_supplied = ~relative_sd),
  silent = TRUE
), output)
stopifnot(is.null(fitted$refit_args$start_par))
print(check_tam(fitted))

## 4. Match parameters and states across the two models ----
dat <- fitted$dat
par <- samjr_parameters(native, dat)
# The haddock surveys also estimate powers of abundance in catchability.
n_sd <- dat$process_sd$N$parameter
key_index <- function(x) as.integer(sub(".*K", "", x)) + 1L
par$log_q_power[] <- native$pl$logQpow[key_index(names(par$log_q_power))]
tiny_joint <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
sam_parameters <- stockassessment::defpar(src, cf)
for (nm in names(sam_parameters)) {
  stopifnot(length(sam_parameters[[nm]]) == length(native$pl[[nm]]))
  sam_parameters[[nm]][] <- native$pl[[nm]]
}
sam_parameters$missing <- numeric(sum(is.na(src$logobs)))
sam_data <- c(src, list(forecast = list(), referencepoints = list()), cf,
  list(simFlag = c(1L, 1L), reportingLevel = 0L, resFlag = 0L))
maps <- list(logFScaleMSY = factor(NA), implicitFunctionDelta = factor(NA), splinePenalty = factor(NA))
sam_joint <- TMB::MakeADFun(sam_data, sam_parameters, DLL = "stockassessment", silent = TRUE, map = maps)
sam <- TMB::MakeADFun(sam_data, sam_parameters, DLL = "stockassessment", silent = TRUE,
  random = c("logN", "logF"), map = maps)

pack <- function(pl, template) {
  for (nm in unique(names(template))) template[names(template) == nm] <- as.vector(pl[[nm]])
  template
}
to_sam <- function(p) {
  out <- sam_parameters
  out$logN[1L, 1L] <- p$log_r0
  out$logN[-1L, 1L] <- p$log_n0
  out$logN[1L, -1L] <- p$log_r
  out$logN[-1L, -1L] <- t(p$log_n)
  out$logF[] <- t(p$log_f)
  out$logSdLogN[1L] <- p$log_sd_r
  out$logSdLogN[key_index(names(p[[n_sd]]))] <- p[[n_sd]]
  out$logSdLogFsta[] <- p$log_sd_f
  out$itrans_rho[] <- p$atanh_rho_f
  out$logFpar[key_index(names(p$log_q))] <- p$log_q
  out$logQpow[key_index(names(p$log_q_power))] <- p$log_q_power
  for (nm in c("log_sd_catch", "log_sd_index")) out$logSdLogObs[key_index(names(p[[nm]]))] <- p[[nm]]
  out
}
markers <- par
k <- 0L
for (nm in names(markers)) {
  markers[[nm]][] <- k + seq_along(markers[[nm]])
  k <- k + length(markers[[nm]])
}
permutation <- as.integer(pack(to_sam(markers), sam_joint$par))
stopifnot(identical(sort(permutation), seq_along(tiny_joint$par)))
ordered <- order(permutation)

## 5. Compare joint likelihoods, gradients and Hessians ----
checks <- list()
for (attempt in 1:2) {
  x <- tiny_joint$par
  if (attempt == 2L) x <- withr::with_seed(761, x + rnorm(length(x), sd = .001))
  p <- tiny_joint$env$parList(x)
  y <- pack(to_sam(p), sam_joint$par)
  gradient <- sam_joint$gr(y)[ordered]
  hessian <- sam_joint$he(y)[ordered, ordered]
  checks[[attempt]] <- data.frame(point = c("native", "perturbed")[attempt],
    joint = tiny_joint$fn(x) - sam_joint$fn(y),
    gradient = max(abs(as.numeric(tiny_joint$gr(x)) - as.numeric(gradient))),
    hessian = max(abs(tiny_joint$he(x) - hessian)))
}
checks <- do.call(rbind, checks)
print(checks)
write.csv(checks, file.path(output, "joint_checks.csv"), row.names = FALSE)
stopifnot(max(abs(checks$joint)) < 1e-6, max(checks$gradient) < 1e-6, max(checks$hessian) < 1e-5)

## 6. Check the common-state predictions and marginal likelihood ----
sam_report <- sam_joint$report(pack(to_sam(par), sam_joint$par))
tiny_report <- tiny_joint$report(tiny_joint$par)
sam_N <- exp(t(native$pl$logN))
sam_F <- exp(t(native$pl$logF))
j <- match(dat$F_settings$mean_ages, ages)
sam_F_bar <- rowSums(sam_F[, j] * sam_N[, j]) / rowSums(sam_N[, j])
sam_ssb <- rowSums(sam_N * src$stockMeanWeight * src$propMat)
stopifnot(max(abs(tiny_report$N / sam_N - 1)) < 1e-7,
  max(abs(tiny_report$F / sam_F - 1)) < 1e-7,
  max(abs(tiny_report$R / sam_N[, 1L] - 1)) < 1e-7,
  max(abs(tiny_report$S_total / sam_ssb - 1)) < 1e-7,
  max(abs(tiny_report$F_bar / sam_F_bar - 1)) < 1e-7)
fleet <- ifelse(dat$obs_map$type == "catch", 1L,
  match(dat$obs_map$survey, c("IBTS Q1", "IBTS Q3+Q4")) + 1L)
observation_order <- match(paste(aux$year, aux$fleet, aux$age),
  paste(dat$obs_map$year, fleet, dat$obs_map$age))
stopifnot(!anyNA(observation_order))
prediction_difference <- max(abs(tiny_report$log_pred[observation_order] - sam_report$predObs))
cat("Maximum log-prediction difference:", prediction_difference, "\n")

ran <- c("log_f", "log_r", "log_r0", "log_n0", "log_n")
tiny <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, random = ran, silent = TRUE)
marginal <- data.frame(tinyAM = tiny$fn(tiny$par), SAM = sam$fn(sam$par),
  n_fixed = length(tiny$par), n_random = sum(tiny$env$lrandom()), n_observed = length(dat$observed),
  max_log_prediction_difference = prediction_difference)
print(marginal)
write.csv(marginal, file.path(output, "marginal_checks.csv"), row.names = FALSE)
stopifnot(marginal$n_fixed == 37L, marginal$n_random == 990L,
  marginal$n_observed == 1153L, prediction_difference < 1e-8,
  abs(marginal$tinyAM - marginal$SAM) < 1e-5)

## 7. Compare the independent fits and save the dashboard inputs ----
fitted_par <- fitted$obj$env$parList(par = fitted$parameter_values)
fitted_outer <- pack(to_sam(fitted_par), sam$par)
fit_checks <- data.frame(
  objective_difference = fitted$opt$objective - native$opt$objective,
  max_fixed_difference = max(abs(fitted_outer - sam$par)),
  max_relative_N = max(abs(fitted$rep$N / sam_N - 1)),
  max_relative_F = max(abs(fitted$rep$F / sam_F - 1)),
  max_gradient = max(abs(fitted$gradient)), converged = fitted$is_converged)
write.csv(fit_checks, file.path(output, "fit_checks.csv"), row.names = FALSE)
print(fit_checks)
stopifnot(isTRUE(fitted$is_converged), abs(fit_checks$objective_difference) < 1e-4,
  fit_checks$max_relative_N < 1e-5, fit_checks$max_relative_F < 1e-5)
comparison <- list(fit = fitted, native = native, joint_checks = checks,
  marginal_checks = marginal, fit_checks = fit_checks, input_md5 = input_md5,
  model_url = model_url, SAM_version = as.character(packageVersion("stockassessment")),
  SAM_revision = revision)
saveRDS(comparison, file.path(output, "comparison.rds"))
cat("Saved the comparison in", output, "\n")
