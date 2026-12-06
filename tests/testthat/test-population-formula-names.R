.expect_equivalent_population_formulas <- function(a, b) {
  pa <- make_par(a)
  pb <- make_par(b)
  expect_identical(pa, pb)
  if (length(pa$beta_cov)) {
    pa$beta_cov[] <- -.2
    pb <- tinyAM:::.merge_start_par(pb, pa)
    expect_identical(pb$beta_cov, pa$beta_cov)
  }
  evaluate <- function(dat, p) {
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
    list(nll = obj$fn(), gradient = obj$gr(), prediction = obj$report()$log_pred)
  }
  expect_equal(evaluate(a, pa), evaluate(b, pb), tolerance = 1e-10)
}

test_that("stock-recruit curves accept the total symbol and its tidy name", {
  for (curve in c("bh", "ricker")) {
    prep <- function(pred) make_test_dat(years = 2000:2006, ages = 2:6,
      N_settings = list(process = "off"), F_settings = list(process = "off", mu_form = ~ 1),
      R_settings = list(process = "off",
        mu_form = reformulate(paste0(curve, "(", pred, ")"))))
    .expect_equivalent_population_formulas(prep("S_total"), prep("ssb"))
  }
})

test_that("annual biomass and biomass-ratio mortality aliases share named warm starts", {
  d <- cod_obs
  d$pop_covariates$prey <- exp(.4 + sin(d$pop_covariates$year))
  d$pop_covariates$prey_sd <- .1 * d$pop_covariates$prey
  prep <- function(form) make_test_dat(data = d, years = 2000:2005, ages = 2:6,
    N_settings = list(process = "off"), F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_supplied = ~ I(.3), mu_form = form),
    covariate_settings = list(prey = list(process = "rw", process_scale = "log")))
  .expect_equivalent_population_formulas(
    prep(~ 0 + density_dependent(B_total)), prep(~ 0 + density_dependent(biomass)))
  .expect_equivalent_population_formulas(
    prep(~ 0 + density_dependent(prey / B_total)), prep(~ 0 + density_dependent(prey / biomass)))
})


test_that("an ordinary biomass covariate can coexist with the biomass density alias", {
  d <- cod_obs
  d$pop_covariates$biomass <- sin(d$pop_covariates$year)
  dat <- make_test_dat(data = d, years = 2000:2005, ages = 2:6,
    M_settings = list(process = "off", mu_form = ~ 0 + biomass + density_dependent(biomass)))
  expect_identical(colnames(dat$M_modmat), "biomass")
  expect_identical(names(make_par(dat)$beta_cov), "M:density_dependent(B_total)")
})
