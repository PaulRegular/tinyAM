pkgload::load_all(".", quiet = TRUE)
source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")

x <- run_assessment("dfo_american_plaice_4t_2016", fit = FALSE, silent = TRUE)
model <- .test_stock(x$source)
index <- x$obs$index
rv <- index[index$survey == "DFO Research Vessel Trawl Survey", , drop = FALSE]
sentinel <- index[index$survey == "Mobile Gear Sentinel Survey", , drop = FALSE]
pop <- x$obs$pop_covariates
prior_mean <- pop$M_median * exp(pop$initial_log_SD^2 / 2)
prior_sd <- prior_mean * sqrt(expm1(pop$initial_log_SD^2))

stopifnot(
  identical(x$diagnostics$status, "not_fitted"),
  identical(x$translation_tier, "curated"),
  is.null(x$fit),
  identical(model$dat$F_settings$process, "cor_rw"),
  all(model$dat$F_settings$age_breaks == c(4:15, 17)),
  identical(model$dat$M_settings$process, "off"),
  length(model$dat$M_terms) == 2L,
  model$dat$M_terms[[1L]]$type == "iid", model$dat$M_terms[[1L]]$sd == 1,
  model$dat$M_terms[[2L]]$type == "rw", model$dat$M_terms[[2L]]$sd == 0.075,
  length(model$dat$M_terms[[2L]]$groups) == 2L,
  all(abs(prior_mean - ifelse(pop$age <= 9, 0.6, 0.3)) < 1e-12),
  all(abs(prior_sd - 0.05) < 1e-12),
  all(model$dat$log_sd_catch_supplied == log(0.05)),
  identical(model$dat$index_settings$q_link, "logit"),
  identical(model$dat$rec$type, "rw"),
  identical(as.integer(sort(unique(x$obs$catch$year))), 1976:2015),
  identical(as.integer(sort(unique(x$obs$weight$age))), 4:16),
  identical(as.integer(sort(unique(rv$year))), setdiff(1976:2015, 2003)),
  identical(as.integer(sort(unique(sentinel$year))), 2003:2015),
  nrow(rv) == 39L * 13L,
  nrow(sentinel) == 13L * 13L,
  all(rv$samp_time == 8.5 * 0.083333),
  all(sentinel$samp_time == 7.5 * 0.083333),
  rv$obs[rv$year == 1976 & rv$age == 4] == 214058.45,
  sentinel$obs[sentinel$year == 2003 & sentinel$age == 4] == 6675 / exp(0.5),
  all(x$obs$catch$obs > 0),
  sum(x$obs$catch$obs < 0.5) == 7L,
  length(unique(index$q_key)) == 26L,
  x$obs$weight$obs[x$obs$weight$year == 2003 & x$obs$weight$age == 16] == 0,
  x$comparison$comparison_definitions$ssb$status == "matched",
  identical(x$comparison$comparison_age_groups$F[["4-9"]], 4:9),
  identical(x$comparison$comparison_age_groups$F[["10+"]], 10:16),
  identical(x$comparison$comparison_age_groups$M[["4-9"]], 4:9),
  identical(x$comparison$comparison_age_groups$M[["10+"]], 10:16)
)

cat("Curated 4T American plaice translation prepares both survey series and the mortality processes without fitting.\n")
