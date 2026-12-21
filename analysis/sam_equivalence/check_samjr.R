# From the tinyAM root, source this file to compare one model with your installed stockassessment.
# To inspect the comparison, choose the example below and run each section in order.
# For a quick look without fitting, open plot_samjr.R instead.

## 1. Choose the example and fit native SAM ----
# The batch runner supplies native and label. In RStudio run this block.
single_model <- !exists("samjr_batch", inherits = FALSE)
if (single_model) {
  case <- "nscodcovar"  # codIN3Ben, nscodbiopro, nscodXtraSd or nscodcovar
  variant <- "standard" # for nscodXtraSd only, choose standard or extra_sd
  root <- "analysis/sam_equivalence"
  source(file.path(root, "samjr_helpers.R"))
  source(file.path(root, "samjr_testmore.R"))
  samjr_setup()
  folder <- file.path(root, "results", "fixtures", case)
  samjr_fixture(case, folder)
  sam_trace <- capture.output(models <- samjr_source_models(case, folder, stockassessment::sam.fit))
  if (case == "nscodXtraSd") names(models) <- c("standard", "extra_sd")
  if (length(models) == 1L) variant <- names(models)[1L]
  stopifnot(variant %in% names(models))
  native <- models[[variant]]
  label <- paste(case, variant, sep = "-")
  print(data.frame(case = label, SAM_nll = native$opt$objective))
  testthat::test_that("SAM converged with a positive-definite Hessian", {
    testthat::expect_equal(native$opt$convergence, 0)
    testthat::expect_true(native$sdrep$pdHess)
  })
}

## 2. Translate the data and build both joint likelihoods ----
input <- samjr_inputs(native)
dat <- do.call(prepare_tam, c(list(data = input$obs, years = input$years, ages = input$ages), input$settings))
par <- samjr_parameters(native, dat)
src <- native$data
cf <- native$conf
key <- function(x) as.integer(sub(".*K", "", x)) + 1L
tiny <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
sampar <- stockassessment::defpar(src, cf)
for (name in names(sampar)) sampar[[name]][] <- native$pl[[name]]
sampar$missing <- as.numeric(native$pl$missing)
samdata <- c(src, list(forecast = list(), referencepoints = list()), cf,
  list(simFlag = c(1L, 1L), reportingLevel = 0L, resFlag = 0L))
maps <- list(logFScaleMSY = factor(NA), implicitFunctionDelta = factor(NA), splinePenalty = factor(NA))
sam <- TMB::MakeADFun(samdata, sampar, DLL = "stockassessment", map = maps, silent = TRUE)
has_ar <- length(par$logit_rho_obs) > 0L
observation_objective <- function(d) {
  d$.likelihood_component <- "observation"
  RTMB::MakeADFun(function(p) nll_fun(p, d), par, silent = TRUE)
}
# Native SAM's joint density includes the missing log observations. For
# joint comparisons only, subtract their conditional density given the
# observed ages. Full minus observed also handles correlated missing ages.
extra_observations <- common_observations <- NULL
if (length(sampar$missing)) {
  full_dat <- dat
  aux <- input$aux[is.na(src$logobs), ]
  fleet <- ifelse(dat$obs_map$type == "catch", 1L,
    as.integer(sub("Survey ", "", dat$obs_map$survey)) + 1L)
  rows <- match(paste(aux$year, aux$fleet, aux$age),
    paste(dat$obs_map$year, fleet, dat$obs_map$age))
  stopifnot(!anyNA(rows), !anyDuplicated(rows), !any(dat$is_observed[rows]))
  value <- rep(NA_real_, nrow(dat$obs_map))
  value[dat$is_observed] <- dat$observed
  value[rows] <- sampar$missing
  full_dat$is_observed[rows] <- TRUE
  full_dat$observed <- value[full_dat$is_observed]
  if (has_ar) full_dat$obs_correlation <- tinyAM:::.prepare_obs_correlation(full_dat)
  extra_observations <- observation_objective(full_dat)
  common_observations <- observation_objective(dat)
}

print(data.frame(observations = sum(dat$is_observed), missing_in_SAM = length(sampar$missing),
  shared_parameters_and_states = length(tiny$par)))

## 3. Match parameter order and scales ----
pack <- function(p, template) {
  for (name in unique(names(template))) template[names(template) == name] <- as.vector(p[[name]])
  template
}
to_sam <- function(p, transform_rho = TRUE) {
  out <- sampar
  out$logN[1L, 1L] <- p$log_r0; out$logN[-1L, 1L] <- p$log_n0
  out$logN[1L, -1L] <- p$log_r; out$logN[-1L, -1L] <- t(p$log_n)
  out$logF[] <- t(p$log_f); out$logSdLogN[1L] <- p$log_sd_r
  for (component in c("N", "F")) {
    name <- dat$process_sd[[component]]$parameter
    source <- if (component == "N") "logSdLogN" else "logSdLogFsta"
    indices <- if (dat$process_sd[[component]]$default) {
      if (component == "N") cf$keyVarLogN[2L] + 1L else cf$keyVarF[1L, which(cf$keyLogFsta[1L, ] >= 0)[1L]] + 1L
    } else key(names(p[[name]]))
    out[[source]][indices] <- p[[name]]
  }
  if (cf$corFlag == 2) out$itrans_rho[] <- p$atanh_rho_f
  if (has_ar) {
    out$transfIRARdist[] <- if (transform_rho) samjr_rho_distance(p$logit_rho_obs) else p$logit_rho_obs
  }
  out$logFpar[key(names(p$log_q))] <- p$log_q
  for (name in c("log_sd_catch", "log_sd_index")) {
    grouped <- grepl("K", names(p[[name]]))
    out$logSdLogObs[key(names(p[[name]])[grouped])] <- p[[name]][grouped]
    intercept <- names(p[[name]]) == "(Intercept)"
    if (any(intercept)) out$logSdLogObs[cf$keyVarObs[1L, 1L] + 1L] <- p[[name]][intercept]
    extra <- names(p[[name]]) == "extra"
    if (any(extra)) out$logXtraSd[] <- p[[name]][extra]
  }
  out
}
marker <- par
n <- 0L
for (name in names(marker)) {
  marker[[name]][] <- n + seq_along(marker[[name]])
  n <- n + length(marker[[name]])
}
common <- which(names(sam$par) != "missing")
permutation <- as.integer(pack(to_sam(marker, transform_rho = FALSE), sam$par)[common])
testthat::test_that("each shared parameter or state maps to SAM exactly once", {
  testthat::expect_identical(sort(permutation), seq_along(tiny$par))
})
sam_order <- common[order(permutation)]
# Each section starts a fresh table so it can be rerun on its own.
add <- function(test, value, tolerance) {
  section_checks[[test]] <<- data.frame(case = label, test = test,
    difference = value, tolerance = tolerance, passed = is.finite(value) && value <= tolerance)
}

# In a single-model session, stop at the section that failed. The batch
# runner saves all check rows, including failures, for later inspection.
show_checks <- function(rows) {
  values <- do.call(rbind, rows)
  if (single_model) {
    print(values[c("test", "difference", "tolerance", "passed")], row.names = FALSE)
    testthat::test_that("all differences are within tolerance", {
      testthat::expect_true(all(values$passed), info = paste(values$test[!values$passed], collapse = ", "))
    })
  }
  values
}

## 4. Compare joint likelihoods, gradients and Hessians ----
# The survey with correlated errors also has a separate missing-age check.
section_checks <- list()
rho_index <- which(names(tiny$par) == "logit_rho_obs")
if (has_ar) {
  survey <- names(input$settings$index_settings$cor_str)
  obs <- dat$obs_map[dat$is_observed, ]
  suitable <- which(obs$type == "index" & obs$survey == survey)
  by_year <- split(suitable, obs$year[suitable])
  interior <- function(i) which(obs$age[i] > min(obs$age[i]) & obs$age[i] < max(obs$age[i]))
  eligible <- vapply(by_year, function(i) length(interior(i)) > 0L, logical(1))
  stopifnot(any(eligible))
  i <- by_year[[which(eligible)[1L]]]
  removed <- i[interior(i)[1L]]
  gap_dat <- dat
  gap_dat$is_observed[which(dat$is_observed)[removed]] <- FALSE
  gap_dat$observed <- dat$observed[-removed]
  gap_dat$obs_correlation <- tinyAM:::.prepare_obs_correlation(gap_dat)
  gap_objective <- observation_objective(gap_dat)
}
# SD 0.001 changes the evaluation point. We do not optimize here.
joint <- data.frame()
for (attempt in 1:2) {
  v <- tiny$par
  if (attempt == 2L) {
    v <- withr::with_seed(761, v + rnorm(length(v), sd = .001))
  }
  y <- pack(to_sam(tiny$env$parList(v)), sam$par)
  correction <- if (is.null(extra_observations)) 0 else extra_observations$fn(v) - common_observations$fn(v)
  sam_nll <- sam$fn(y) - correction
  tiny_nll <- tiny$fn(v)
  joint <- rbind(joint, data.frame(case = label, test = paste0("joint_", attempt),
    SAM = sam_nll, tinyAM = tiny_nll, difference = abs(tiny_nll - sam_nll)))
  add(paste0("joint_", attempt), abs(tiny_nll - sam_nll), 1e-7)
  g <- as.numeric(sam$gr(y))[sam_order]
  h <- sam$he(y)[sam_order, sam_order]
  if (has_ar) {
    derivatives <- samjr_rho_distance_derivatives(v[rho_index])
    h[rho_index, ] <- h[rho_index, ] * derivatives[["first"]]
    h[, rho_index] <- h[, rho_index] * derivatives[["first"]]
    h[rho_index, rho_index] <- h[rho_index, rho_index] + g[rho_index] * derivatives[["second"]]
    g[rho_index] <- g[rho_index] * derivatives[["first"]]
    expected <- samjr_dense_observation_nll(gap_dat, tiny$report(v), plogis(v[rho_index]), survey)
    add(paste0("missing_age_observation_", attempt), abs(gap_objective$fn(v) - expected), 1e-7)
  }
  if (!is.null(extra_observations)) {
    g <- g - as.numeric(extra_observations$gr(v) - common_observations$gr(v))
    h <- h - extra_observations$he(v) + common_observations$he(v)
  }
  add(paste0("gradient_", attempt), max(abs(tiny$gr(v) - g) / (1 + abs(g))), 1e-6)
  add(paste0("hessian_", attempt), max(abs(tiny$he(v) - h) / (1 + abs(h))), 1e-6)
}
if (single_model) print(joint[c("test", "SAM", "tinyAM")], digits = 16, row.names = FALSE)
joint_checks <- show_checks(section_checks)

## 5. Fit from SAM estimates and compare the marginal likelihoods ----
# compare_samjr.R also fits all five models from tinyAM defaults.
section_checks <- list()
fit <- do.call(fit_tam, c(list(data = input$obs, years = input$years, ages = input$ages,
  start_par = par, silent = TRUE), input$settings))
marginal <- TMB::MakeADFun(samdata, sampar, DLL = "stockassessment", map = maps,
  random = c("logF", "logN", if (length(sampar$missing)) "missing"), silent = TRUE)
tiny_marginal <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par,
  random = fit$obj$env$.random, map = fit$parameter_map, silent = TRUE)
add("laplace", abs(tiny_marginal$fn(tiny_marginal$par) - marginal$fn(marginal$par)), 1e-5)
add("n_fixed", abs(length(fit$opt$par) - length(marginal$par)), 0)
add("n_random_common", abs(sum(fit$obj$env$lrandom()) - (sum(marginal$env$lrandom()) - length(sampar$missing))), 0)
add("n_observed", abs(sum(dat$is_observed) - sum(is.finite(src$logobs))), 0)
add("optimized_objective", abs(fit$opt$objective - native$opt$objective), 1e-4)
add("numerical_success", as.numeric(!isTRUE(fit$is_converged) || native$opt$convergence != 0), 0)
fit_checks <- show_checks(section_checks)

## 6. Compare parameters, uncertainty and predictions ----
section_checks <- list()
outer <- pack(to_sam(fit$obj$env$parList(par = fit$parameter_values)), marginal$par)
add("fixed_parameters", max(abs(outer - marginal$par) / (1 + abs(marginal$par))), 1e-4)
add("marginal_AIC", abs((-2 * as.numeric(suppressWarnings(logLik(fit))) + 2 * length(fit$opt$par)) -
  (2 * native$opt$objective + 2 * length(marginal$par))), 1e-4)
add("relative_N", max(abs(fit$rep$N / exp(t(native$pl$logN)) - 1)), 1e-4)
active <- cf$keyLogFsta[1L, ] >= 0
nativeF <- matrix(0, length(input$years), length(input$ages))
nativeF[, active] <- exp(t(native$pl$logF[cf$keyLogFsta[1L, active] + 1L, , drop = FALSE]))
add("F_surface", max(abs(fit$rep$F - nativeF) / (1 + abs(nativeF))), 1e-4)
fleet <- ifelse(dat$obs_map$type == "catch", 1L,
  as.integer(sub("Survey ", "", dat$obs_map$survey)) + 1L)
observation_order <- match(paste(input$aux$year, input$aux$fleet, input$aux$age),
  paste(dat$obs_map$year, fleet, dat$obs_map$age))
add("log_predictions", max(abs(fit$rep$log_pred[observation_order] - native$rep$predObs), na.rm = TRUE), 1e-4)
sd <- tinyAM:::.tam_parameter_summary(fit, "Std. Error")
sd <- pack(to_sam(sd, transform_rho = FALSE), sam$par)[sam_order]
if (has_ar) {
  fitted <- fit$obj$env$parList(par = fit$parameter_values)$logit_rho_obs
  sd[rho_index] <- sd[rho_index] * abs(samjr_rho_distance_derivatives(fitted)[["first"]])
}
native_sd <- pack(native$plsd, sam$par)[sam_order]
add("parameter_SE", max(abs(sd - native_sd) / (1 + abs(native_sd))), 1e-4)
parameter_checks <- show_checks(section_checks)

## 7. Compare stock summaries and catchability ----
section_checks <- list()
reports <- summary(native$sdrep, "report")
report_names <- c(ssb = "logssb", biomass = "logtsb", recruitment = "logR", total_yield_pred = "logCatch")
for (metric in names(report_names)) {
  name <- report_names[[metric]]
  values <- reports[rownames(reports) == name, , drop = FALSE]
  table <- fit$pop[[metric]][seq_len(nrow(values)), ]
  expected <- cbind(exp(values[, 1L]), exp(values[, 1L] - qnorm(.975) * values[, 2L]),
    exp(values[, 1L] + qnorm(.975) * values[, 2L]))
  if (all(c("lwr", "upr") %in% names(table))) {
    actual <- as.matrix(table[c("est", "lwr", "upr")])
  } else { actual <- as.matrix(table["est"]); expected <- expected[, 1L, drop = FALSE] }
  add(paste0("table_", metric), max(abs(actual - expected) / (1 + abs(expected))), 1e-4)
}
selected <- match(dat$F_settings$mean_ages, input$ages)
nativeN <- exp(t(native$pl$logN))
fbar <- rowSums(nativeF[, selected, drop = FALSE] * nativeN[, selected, drop = FALSE]) /
  rowSums(nativeN[, selected, drop = FALSE])
add("aligned_Fbar", max(abs(fit$pop$F_bar$est - fbar) / (1 + abs(fbar))), 1e-4)
q_table <- fit$obs_pred$index
q_fleet <- as.integer(sub("Survey ", "", q_table$survey)) + 1L
q_key <- cf$keyLogFpar[cbind(q_fleet, match(q_table$age, input$ages))]
available <- !is.na(q_key) & q_key >= 0
q_key <- q_key[available] + 1L
q <- exp(native$pl$logFpar[q_key]); q_se <- native$plsd$logFpar[q_key]
expected <- cbind(q, q * exp(-qnorm(.975) * q_se), q * exp(qnorm(.975) * q_se))
actual <- as.matrix(q_table[available, c("q", "q_lwr", "q_upr")])
add("table_catchability", max(abs(actual - expected) / (1 + abs(expected))), 1e-4)
stopifnot(identical(sort(observation_order[is.finite(src$logobs)]), sort(which(dat$is_observed))))
stock_checks <- show_checks(section_checks)

## 8. Refit from the same perturbed starts ----
# SD 0.01 changes the starting values of both optimizers.
section_checks <- list()
perturbation <- withr::with_seed(762, tiny$par + rnorm(length(tiny$par), sd = .01))
start <- tiny$env$parList(perturbation)
source_start <- stockassessment::defpar(src, cf)
converted <- to_sam(start)
for (name in names(source_start)) source_start[[name]][] <- converted[[name]]
if (length(source_start$missing)) source_start$missing <- converted$missing
perturbed_trace <- capture.output(fitted_native <- stockassessment::sam.fit(src, cf, source_start))
fitted_tiny <- do.call(fit_tam, c(list(data = input$obs, years = input$years, ages = input$ages,
  start_par = start, silent = TRUE), input$settings))
add("perturbed_optimized_objective", abs(fitted_tiny$opt$objective - fitted_native$opt$objective), 1e-4)
perturbed_N <- samjr_abundance(fitted_native, fitted_tiny, label, "perturbed_N", max(input$years))
add("perturbed_N", max(abs(perturbed_N$tinyAM / perturbed_N$SAM - 1)), 1e-4)
add("perturbed_numerical_success", as.numeric(!isTRUE(fitted_tiny$is_converged) || fitted_native$opt$convergence != 0), 0)
perturbed_checks <- show_checks(section_checks)

## 9. Remove one and two calendar years ----
# Use a common cutoff for every fleet.
section_checks <- list()
retro_trace <- capture.output(
  native_peels <- stockassessment::retro(native, year = max(input$years) - 0:1, ncores = 1)
)
retro <- fit_retro(fit, folds = 2, start_from_fit = TRUE, progress = FALSE)
trials <- retro_N <- list()
for (peel in native_peels) {
  terminal <- max(peel$data$years)
  if (terminal == max(input$years)) next
  attempt <- retro$fits[[1L]][[as.character(terminal)]]
  if (is.null(attempt)) {
    add(paste0("retro_", terminal, "_available"), Inf, 0)
  } else {
    add(paste0("retro_", terminal, "_objective"), abs(attempt$opt$objective - peel$opt$objective), 1e-4)
    test <- paste0("retro_", terminal, "_N")
    pair <- samjr_abundance(peel, attempt, label, test, terminal)
    retro_N[[as.character(terminal)]] <- pair
    add(test, max(abs(pair$tinyAM / pair$SAM - 1)), 1e-4)
    add(paste0("retro_", terminal, "_numerical_success"), as.numeric(!isTRUE(attempt$is_converged) || peel$opt$convergence != 0), 0)
  }
  trials[[as.character(terminal)]] <- peel
}
retro_checks <- show_checks(section_checks)

## 10. Inspect the result ----
all_checks <- rbind(joint_checks, fit_checks, parameter_checks, stock_checks, perturbed_checks, retro_checks)
rownames(all_checks) <- NULL
cat(label, "passed", sum(all_checks$passed), "of", nrow(all_checks), "checks.\n")
peel_years <- as.character(max(input$years) - 1:2)
testthat::test_that("the comparison covers both peels and all expected checks", {
  testthat::expect_setequal(names(trials), peel_years)
  testthat::expect_equal(nrow(all_checks), if (has_ar) 35L else 33L)
  if (single_model) testthat::expect_true(all(all_checks$passed))
})
abundance <- do.call(rbind, c(list(perturbed_N), retro_N[peel_years]))
result <- list(checks = all_checks, joint = joint, fit = fit, native = native, input = input,
  abundance = abundance,
  perturbed = list(tinyAM = fitted_tiny, SAM = fitted_native), retro = list(tinyAM = retro, SAM = trials))
