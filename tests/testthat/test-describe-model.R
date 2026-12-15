test_that("model descriptions read the fitted settings without recomputing the fit", {
  fit <- description_test_fit()
  original <- fit
  alternative <- fit
  alternative$call <- quote(fit_tam(other_data))

  testthat::local_mocked_bindings(
    fit_tam = function(...) stop("Unexpected refit"),
    tidy_tam = function(...) stop("Unexpected tidying"),
    nll_fun = function(...) stop("Unexpected objective evaluation"))
  withr::local_seed(251)
  seed <- .Random.seed

  md <- describe_model(fit)
  expect_type(md, "character")
  expect_length(md, 1L)
  expect_match(md, "## Fit scope", fixed = TRUE)
  expect_match(md, "2003.{1,6}2010")
  expect_match(md, "12+", fixed = TRUE)
  expect_match(md, "$$", fixed = TRUE)
  expect_match(md, "N_{a,y", fixed = TRUE)
  expect_match(md, "M_{a,y} = 0.42", fixed = TRUE)
  expect_match(md, "factor(year)", fixed = TRUE)
  expect_match(md, "factor(age)", fixed = TRUE)
  expect_match(md, "mono(q_block)", fixed = TRUE)
  expect_match(md, "Baranov")
  expect_match(md, "lognormal", ignore.case = TRUE)
  expect_match(md, "S_y", fixed = TRUE)
  expect_false(grepl("capelin|Description coverage", md, ignore.case = TRUE))
  expect_identical(describe_model(alternative), md)
  expect_identical(fit, original)
  expect_identical(.Random.seed, seed)
})

test_that("SAM-like descriptions identify the latent boundaries and correlated F increments", {
  fit <- description_test_fit(
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL)
  )
  md <- describe_model(fit)
  expect_match(md, "latent", ignore.case = TRUE)
  expect_match(md, "independent cohort survival deviations", ignore.case = TRUE)
  expect_match(md, "random-walk recruitment", ignore.case = TRUE)
  expect_match(md, "correlated random walk", ignore.case = TRUE)
  expect_match(md, "M_{a,y} = 0.42", fixed = TRUE)
  expect_false(grepl("Description coverage", md, fixed = TRUE))
})

test_that("NCAM-like descriptions retain age blocks and first M process year", {
  fit <- description_test_fit(
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_ar1", mu_form = ~ 1),
    M_settings = list(process = "cor_ar1", mu_supplied = ~ I(0.3),
                      age_breaks = c(2, 5, 8, 12))
  )
  md <- describe_model(fit)
  expect_match(md, "separable age.year AR\\(1\\)", ignore.case = TRUE)
  expect_match(md, "\\rho_{M}^{d(b,b')}", fixed = TRUE)
  expect_match(md, "\\frac{\\sigma_{\\eta,F}^2}{1-\\phi_{F}^2}", fixed = TRUE)
  expect_match(md, "Age groups", ignore.case = TRUE)
  expect_match(md, "2.4")
  expect_match(md, "5.7")
  expect_match(md, "8.12\\+")
  expect_match(md, "2004")
  expect_match(md, "0.3", fixed = TRUE)
  expect_false(grepl("Description coverage", md, fixed = TRUE))
})

test_that("mixed observation families retain separate likelihoods", {
  fit <- description_test_fit(
    index_settings = list(q_form = ~ mono(q_block), family = stats::Gamma(link = "log"))
  )
  md <- describe_model(fit)
  expect_false(grepl("Description coverage", md, fixed = TRUE))
  expect_match(md, "Gamma", ignore.case = TRUE)
  expect_match(md, "observation_families.html", fixed = TRUE)
  expect_match(md, "M_{a,y} = 0.42", fixed = TRUE)
  expect_match(md, "lognormal", ignore.case = TRUE)
  expect_match(md, "## Spawning stock biomass", fixed = TRUE)
})

test_that("descriptions distinguish fitted and projected years and show linear catchability", {
  fit <- suppressMessages(description_test_fit(
    index_settings = list(q_form = ~ q_block),
    proj_settings = list(n_proj = 2, n_mean = 1, F_mult = 1)
  ))
  md <- describe_model(fit)
  expect_match(md, "Historical years 2003.{1,6}2010")
  expect_match(md, "Projection years 2011.{1,6}2012")
  expect_match(md, "Multipliers of terminal fishing mortality", fixed = TRUE)
  expect_match(md, "q_block", fixed = TRUE)
  expect_false(grepl("Description coverage", md, fixed = TRUE))
  expect_false(grepl("nondecreasing effect", md, fixed = TRUE))
})

test_that("describe_model requires a fitted tinyAM model", {
  reference <- structure(list(pop = list()), class = "tam_ref")
  expect_error(describe_model(reference), "tam_fit")
  expect_error(describe_model(list()), "tam_fit")
})

test_that("catch biomass targets report the supplied values and units", {
  fit <- suppressMessages(description_test_fit(proj_settings = list(
    n_proj = 2, n_mean = 2, catch = c(0, 15))))
  md <- describe_model(fit)
  expect_length(.model_description_missing(fit), 0L)
  expect_match(md, "Catch biomass targets", fixed = TRUE)
  expect_match(md, "2011 = 0, 2012 = 15", fixed = TRUE)
  expect_match(md, "zero catch target gives zero projected removals", fixed = TRUE)
})
