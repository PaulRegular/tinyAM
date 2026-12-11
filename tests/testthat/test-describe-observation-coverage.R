describe_observation_fixture <- function(index_settings = list(q_form = ~1),
                                         catch_settings = list(), F_settings = list(),
                                         sparse_index = FALSE) {
  grid <- expand.grid(age = 2:6, year = 2000:2007)
  value <- seq_len(nrow(grid)) + 5
  value[seq.int(1L, length(value), by = 10L)] <- 0
  index <- transform(grid, obs = value, survey = "RV", samp_time = .2, unit = "fish per tow")
  if (sparse_index) index <- index[index$age == 3, , drop = FALSE]
  catch <- transform(grid, obs = value, unit = "fish")
  if (length(F_settings$age_breaks)) catch$obs[catch$age == min(grid$age)] <- 0
  data <- make_tam_data(
    catch = catch, index = index,
    weight = transform(grid, obs = 1, unit = "kg"),
    maturity = transform(grid, obs = as.numeric(age >= 4)))
  prepare_tam(data, index_settings = index_settings,
              catch_settings = catch_settings, F_settings = F_settings)
}

describe_observation_content <- function(section) {
  paste(c(section$prose, section$notation, section$equations), collapse = "\n")
}

test_that("every positive and delta observation family describes the fitted measure", {
  specs <- list(
    list(lognormal(), "conditional median"),
    list(stats::Gamma(link = "log"), "shape}=\\sigma_{Y,i}^{-2}"),
    list(gengamma(Q = 0), "shape `Q` is fixed at 0"),
    list(gengamma(), "shape `Q` is estimated"),
    list(delta_lognormal(y50 = 14), "scale `y50` that is fixed at 14"),
    list(delta_gamma("poisson-link", y50 = 15), "\\lambda_i=\\log(2)r_i"),
    list(delta_gengamma(Q = .1), "scale `y50` that is estimated")
  )
  for (spec in specs) {
    dat <- describe_observation_fixture(list(q_form = ~1, family = spec[[1L]]))
    report <- .model_description_observations(dat)$survey
    txt <- describe_observation_content(report)
    expect_length(report$missing, 0L)
    expect_match(txt, spec[[2L]], fixed = TRUE)
    if (.is_delta_family(unique(dat$obs_map$family[dat$obs_map$type == "index"]))) {
      expect_match(txt, "arithmetic mean over sampled zeros and positives", fixed = TRUE)
      expect_match(txt, "p_{+,i}=\\Pr(Y_i>0)=", fixed = TRUE)
      expect_match(txt, "p_{0,i}=\\Pr(Y_i=0)=1-p_{+,i}", fixed = TRUE)
      expect_match(txt, "\\log p_{0,i}", fixed = TRUE)
    } else {
      expect_match(txt, "exclude sampled zeros", fixed = TRUE)
    }
  }
})

test_that("Tweedie coverage records its dispersion, zero mass and power setting", {
  skip_if_not_installed("tweedie", minimum_version = "3.2.0")
  for (power in list(NULL, 1.5)) {
    dat <- describe_observation_fixture(
      list(q_form = ~1, family = tweedie(power), sd_form = ~0, sd_supplied = ~I(.4)),
      F_settings = list(process = "off", mu_form = ~1, age_breaks = 3:7))
    sections <- .model_description_observations(dat)
    txt <- describe_observation_content(sections$survey)
    expect_length(sections$survey$missing, 0L)
    expect_match(txt, "dispersion $\\phi_i=\\sigma_{Y,i}^2$", fixed = TRUE)
    expect_match(txt, "\\Pr(Y_i=0)", fixed = TRUE)
    expect_match(txt, "\\sigma_{Y,i}^{\\mathrm{sup}}", fixed = TRUE)
    expect_match(txt, if (is.null(power)) "power` is estimated" else "power` is fixed at 1.5",
                 fixed = TRUE)
    expect_match(describe_observation_content(sections$catch), "Structural catch zeros",
                 fixed = TRUE)
  }
})

test_that("effective observation correlation and catchability transform reach the report", {
  dat <- describe_observation_fixture(
    list(q_form = ~ logistic(age), q_link = "logit", cor_str = "ar1"))
  txt <- describe_observation_content(.model_description_observations(dat)$survey)
  expect_match(txt, "multiply catchability after the inverse link", fixed = TRUE)
  expect_match(txt, "\\operatorname{logit}^{-1}(u_{q,i})\\,\\prod_k s_{k,i}", fixed = TRUE)
  expect_match(txt, "across-age AR(1) correlation within years", fixed = TRUE)
  expect_match(txt, "\\rho_j^{|a_i-a_{i'}|}", fixed = TRUE)

  expect_warning(dat <- describe_observation_fixture(
    list(q_form = ~1, cor_str = "ar1"), sparse_index = TRUE), "no within-year age pairs")
  txt <- describe_observation_content(.model_description_observations(dat)$survey)
  expect_match(txt, "Errors are independent in this fit", fixed = TRUE)
  expect_false(grepl("\\rho_j", txt, fixed = TRUE))

  dat <- describe_observation_fixture(list(q_form = ~q_power(N)))
  txt <- describe_observation_content(.model_description_observations(dat)$survey)
  expect_match(txt, "\\exp(u_{q,i})", fixed = TRUE)
  expect_match(txt, "(N^\\tau_i)^{p_{g(i)}-1}", fixed = TRUE)

  dat <- describe_observation_fixture(list(q_form = ~density_dependent(B_total)))
  txt <- describe_observation_content(.model_description_observations(dat)$survey)
  expect_match(txt, "total biomass at the survey date", fixed = TRUE)
  expect_match(txt, "\\exp(h_{\\mathrm{density},i})", fixed = TRUE)
})

test_that("unknown observation choices are flagged while supported sections remain", {
  dat <- describe_observation_fixture(
    list(q_form = ~1, family = delta_lognormal(y50 = 14)))
  index <- dat$obs_map$type == "index"
  dat$obs_map$delta_type[index] <- "future-link"
  dat$index_settings$q_link <- "future-q-link"
  dat$index_settings$cor_str <- "future-correlation"
  d <- .model_description_observations(dat)
  expect_length(d$catch$missing, 0L)
  expect_setequal(d$survey$missing, c("Catchability link future-q-link",
    "Delta encounter link future-link", "Observation correlation future-correlation"))
  expect_match(describe_observation_content(d$catch), "The Baranov equation", fixed = TRUE)
  dat$obs_map$family[index] <- "future-family"
  expect_true("Observation family future-family" %in%
    .model_description_observations(dat)$survey$missing)
})
