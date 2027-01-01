test_that("description coverage follows the choices accepted when preparing fits", {
  supported <- c(lapply(.model_description_population_handlers(), names),
    list(
      covariate_process = names(.model_description_covariate_handlers),
      covariate_scale = names(.model_description_covariate_scales),
      covariate_settings = .model_description_settings$covariate_settings,
      observation_correlation = .model_description_observation_correlations,
      q_link = names(.model_description_q_links),
      delta_link = names(.model_description_delta_links),
      family = names(.model_description_observation_families),
      projection_control = names(.model_description_projection_handlers),
      formula_process = names(.model_description_term_handlers)[1:3],
      selectivity_curve = setdiff(names(.model_description_term_handlers)[-(1:3)], "smooth"),
      smooth = names(.model_description_smooth_forms),
      smooth_basis = names(.model_description_smooth_bases)))
  expect_setequal(names(supported), names(.model_feature_choices))
  for (field in names(.model_feature_choices)) {
    expect_setequal(supported[[field]], .model_feature_choices[[field]])
  }
  expect_setequal(names(.model_description_settings), .settings_names)
  for (setting in setdiff(.settings_names, "covariate_settings")) {
    expect_setequal(.model_description_settings[[setting]], names(.settings_defaults(setting)))
  }
})

test_that("a new prepared formula effect is visible and fails the example coverage check", {
  fit <- description_test_fit()
  fit$dat$q_terms <- list(list(type = "future_form", id = "new catchability"))
  md <- describe_model(fit)
  expect_match(md, "Description coverage", fixed = TRUE)
  expect_match(md, "future_form", fixed = TRUE)
  expect_match(md, "Spawning stock biomass", fixed = TRUE)
  expect_error(.check_model_description_coverage(list(alternative = fit), "example guide"),
               "example guide")
  expect_error(.check_model_description_coverage(list(alternative = fit), "example guide"),
               "alternative.*future_form")
})

test_that("prepared formula reports include the equations selected for each effect", {
  forms <- list(
    iid = ~ (1 | age),
    rw = ~ rw(year, sd = 0.2),
    ar1 = ~ ar1(year, phi = 0.4),
    logistic = ~ logistic(age),
    normal = ~ normal(age),
    double_logistic = ~ double_logistic(age),
    mono = ~ mono(q_block),
    smooth = ~ s(age, k = 4, bs = "tp"),
    tensor = ~ t2(age, year, k = c(4, 4), bs = c("cr", "tp")))
  expected <- c("Independent Gaussian effect", "zero first level", "stationary distribution",
    "Ascending logistic", "Normal-shaped", "Double-logistic",
    "nonnegative steps", "thin-plate regression spline", "Tensor-product")
  for (i in seq_along(forms)) {
    fit <- description_test_fit(index_settings = list(q_form = forms[[i]]))
    section <- .model_description_sections(fit)$survey
    expect_match(paste(section$prose, collapse = " "), expected[[i]], fixed = TRUE)
    expect_length(section$missing, 0L)
    expect_gte(length(section$equations), 3L)
  }
  expect_match(describe_model(description_test_fit(index_settings = list(q_form = forms$ar1))),
               "supplied as 0.4", fixed = TRUE)
})

test_that("annual covariates report the scale, time process and density feedback", {
  data <- cod_obs
  data$pop_covariates$prey <- 3 + cos(data$pop_covariates$year)
  data$pop_covariates$prey_sd <- 0.2
  for (process in c("iid", "rw", "ar1")) {
    control <- list(process = process, process_scale = if (process == "iid") "identity" else "log", sd = 0.35)
    if (process == "ar1") control$phi <- -0.2
    fit <- description_test_fit(data = data, ages = 2:14,
      covariate_settings = list(prey = control),
      M_settings = list(process = "off", mu_supplied = ~ I(0.3),
        mu_form = if (process == "iid") ~ 0 + prey else ~ 0 + density_dependent(prey / B_total)))
    md <- describe_model(fit)
    expect_length(.model_description_missing(fit), 0L)
    expect_match(md, paste("The", toupper(process), "process"), fixed = TRUE)
    expect_match(md, "fixed at 0.35", fixed = TRUE)
    if (process == "iid") {
      expect_match(md, "original units", fixed = TRUE)
      expect_match(md, "original scale", fixed = TRUE)
    } else {
      expect_match(md, "per unit of stock biomass", fixed = TRUE)
      expect_match(md, "\\beta_D\\log D_i", fixed = TRUE)
      expect_match(md, "x_y-\\log B_y", fixed = TRUE)
    }
    if (process == "ar1") expect_match(md, "fixed at -0.2", fixed = TRUE)
  }
})

test_that("age-specific and total density use the correct quantities", {
  forms <- list(~ 0 + density_dependent(N), ~ 0 + density_dependent(B),
                ~ 0 + density_dependent(N_total), ~ 0 + density_dependent(B_total))
  for (i in seq_along(forms)) {
    fit <- description_test_fit(M_settings = list(process = "off",
      mu_supplied = ~ I(0.3), mu_form = forms[[i]]))
    text <- describe_model(fit)
    expect_match(text, .model_description_density_handlers[[i]], fixed = TRUE)
    onset <- if (1L %in% fit$dat$covariate_terms$M[[1L]]$year) "every year" else "each year from year two"
    expect_match(text, paste("at the start of", onset), fixed = TRUE)
    expect_length(.model_description_missing(fit), 0L)
  }
})

test_that("experimental mortality feedback describes the whole ratio and distinct midpoints", {
  fit <- description_test_fit(years = 1986:1995,
    covariate_settings = list(capelin = list(process = "rw", process_scale = "log")),
    M_settings = list(process = "off", mu_supplied = ~ I(.2),
      mu_form = ~ 0 + density_dependent(capelin / biomass, type = "saturating", x50 = 2) +
        density_dependent(abundance, type = "saturating") + density_dependent(B)))
  md <- describe_model(fit)
  expect_length(.model_description_missing(fit), 0L)
  expect_match(md, "experimental saturating", fixed = TRUE)
  expect_match(md, r"(b_M\frac{D_i}{H_M+D_i})", fixed = TRUE)
  expect_match(md, r"(D_i=e^{x_y}/B_y)", fixed = TRUE)
  expect_match(md, r"(\beta_D\log D_i)", fixed = TRUE)
  expect_match(md, "midpoint $H_M$ is fixed at 2", fixed = TRUE)
  expect_match(md, "midpoint $H_M$ is estimated in the units of total abundance", fixed = TRUE)
})
