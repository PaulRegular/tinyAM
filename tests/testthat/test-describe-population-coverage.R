description_population_fixture <- function(...) {
  args <- list(years = 2000:2006, ages = 2:6,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "off", mu_form = ~ 1),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_supplied = ~ I(0.3)))
  options <- list(...)
  args[names(options)] <- options
  do.call(make_test_dat, args)
}

description_population_text <- function(section) {
  paste(c(section$prose, section$notation, section$equations), collapse = "\n")
}

test_that("population descriptions distinguish every supported process distribution", {
  kinds <- c(off = "systematic prediction", iid = "mathcal N",
             rw = "\\Delta", ar1 = "annual AR(1)", cor_iid = "independent between years",
             cor_rw = "correlated random walk", cor_ar1 = "separable age")
  rec_kinds <- c(off = "systematic prediction", iid = "mathcal N",
                 rw = "Random-walk recruitment", ar1 = "stationary annual AR(1)")
  for (kind in names(kinds)) {
    temporal <- sub("^cor_", "", kind)
    form <- if (temporal == "rw") NULL else ~ 1
    d <- description_population_fixture(
      N_settings = list(process = kind),
      R_settings = list(process = temporal, mu_form = form),
      F_settings = list(process = kind, mu_form = form),
      M_settings = list(process = kind, mu_supplied = ~ I(0.3), age_breaks = c(2, 4, 7))
    )
    sections <- .model_description_population(d)
    for (component in c("population", "fishing", "natural")) {
      expect_length(sections[[component]]$missing, 0L)
      txt <- description_population_text(sections[[component]])
      expect_match(txt, kinds[[kind]], fixed = TRUE)
      expect_identical(grepl("\\rho_", txt, fixed = TRUE), startsWith(kind, "cor_"))
      expect_identical(grepl("\\phi_", txt, fixed = TRUE), temporal == "ar1")
      expect_identical(grepl("\\operatorname{Cov}", txt, fixed = TRUE), startsWith(kind, "cor_"))
      expect_identical(grepl("\\Delta", txt, fixed = TRUE), temporal == "rw")
    }
    expect_length(sections$recruitment$missing, 0L)
    expect_match(description_population_text(sections$recruitment), rec_kinds[[temporal]], fixed = TRUE)
  }
  d <- description_population_fixture(F_settings = list(process = "cor_rw", mu_form = NULL))
  fishing <- .model_description_population(d)$fishing
  expect_length(fishing$missing, 0L)
  expect_match(description_population_text(fishing), "The annual change has mean zero", fixed = TRUE)
  expect_match(description_population_text(fishing), "correlated random walk", fixed = TRUE)
  expect_match(description_population_text(fishing), "\\rho_{F}^{d(a,a')}", fixed = TRUE)
})

test_that("ARIMA descriptions distinguish lags, differencing and age covariance", {
  d <- description_population_fixture(
    R_settings = list(process = "arima", order = c(2, 0, 1), mu_form = ~ bh(ssb)),
    N_settings = list(process = "arima", order = c(0, 1, 1)),
    F_settings = list(process = "cor_arima", order = c(1, 1, 0), mu_form = NULL),
    M_settings = list(process = "cor_arima", order = c(2, 0, 0), age_breaks = c(2, 4, 7)),
    proj_settings = list(n_proj = 2, n_mean = 1, F_mult = 1))
  fit <- structure(list(dat = d), class = "tam_fit")
  expect_length(.model_description_missing(fit), 0)
  text <- lapply(.model_description_sections(fit), description_population_text)
  expect_match(text$recruitment, "ARIMA(2, 0, 1)", fixed = TRUE)
  expect_match(text$recruitment, r"(\log g(S_{y-\ell}))", fixed = TRUE)
  expect_match(text$recruitment, r"(\sum_{i=1}^{2}\phi_{R,i}\eta_{R,y-i})", fixed = TRUE)
  expect_match(text$recruitment, r"(\theta_{R,1}\epsilon_{R,y-1})", fixed = TRUE)
  expect_match(text$population, r"(w_{N,a,y}=\eta_{N,a,y}-\eta_{N,a,y-1})", fixed = TRUE)
  expect_false(grepl(r"(\rho_)", text$population, fixed = TRUE))
  expect_false(grepl(r"(\phi_)", text$population, fixed = TRUE))
  expect_match(text$fishing, r"(\phi_{F,1}w_{F,a,y-1})", fixed = TRUE)
  expect_match(text$fishing, r"(\rho_{F}^{d(a,a')})", fixed = TRUE)
  expect_false(grepl("random walk", text$fishing, fixed = TRUE))
  expect_match(text$natural, r"(\phi_{M,i}\eta_{M,b,y-i})", fixed = TRUE)
  expect_match(text$natural, r"(\rho_{M}^{d(b,b')})", fixed = TRUE)
  expect_false(grepl(r"(\theta_)", text$natural, fixed = TRUE))
  expect_match(text$projections, "ARIMA forecasts use the fitted process history", fixed = TRUE)
  expect_match(text$projections, "fishing mortality process ends", fixed = TRUE)
})

test_that("projection years never supply historical transitions in descriptions", {
  d <- description_population_fixture(years = 2000:2001,
    N_settings = list(process = "cor_ar1"),
    M_settings = list(process = "off"),
    proj_settings = list(n_proj = 2, n_mean = 1, F_mult = 1))
  n <- description_population_text(.model_description_population(d)$population)
  expect_match(n, "annual AR(1) correlation is zero", fixed = TRUE)
  expect_match(n, "\\rho_{N}", fixed = TRUE)
  expect_false(grepl("\\phi_{N}", n, fixed = TRUE))
})

test_that("a single historical walk state has no increment penalty or age parameter", {
  d <- description_population_fixture(years = 2000:2001,
    N_settings = list(process = "cor_ar1"),
    M_settings = list(process = "cor_rw", first_dev_year = 2001, age_breaks = c(2, 4, 7)))
  m <- description_population_text(.model_description_population(d)$natural)
  expect_match(m, "no increment penalty", fixed = TRUE)
  expect_false(grepl("\\rho_{M}", m, fixed = TRUE))
  d <- description_population_fixture(years = 2000:2001,
    M_settings = list(process = "cor_arima", order = c(0, 1, 0),
                      first_dev_year = 2001, age_breaks = c(2, 4, 7)))
  m <- description_population_text(.model_description_population(d)$natural)
  expect_match(m, "ARIMA(0, 1, 0) has a single historical deviation", fixed = TRUE)
  expect_false(grepl("\\rho_{M}", m, fixed = TRUE))
})

test_that("population descriptions identify all older-age and recruitment initializations", {
  expected <- c(exp = "declines exponentially", free = "separate fixed parameter",
                latent = "unpenalized latent state", mono = "nonincreasing curve",
                capped = "its own decrement")
  for (kind in names(expected)) {
    d <- description_population_fixture(N_settings = list(process = "off", init = kind))
    section <- .model_description_population(d)$initial
    expect_length(section$missing, 0L)
    expect_match(description_population_text(section), expected[[kind]], fixed = TRUE)
    expect_match(description_population_text(section), "N_{a,y_0}", fixed = TRUE)
  }
  for (kind in c("free", "latent")) {
    d <- description_population_fixture(R_settings = list(process = "off", init = kind, mu_form = ~ 1))
    section <- .model_description_population(d)$recruitment
    expect_match(description_population_text(section),
                 if (kind == "free") "fixed parameters" else "latent states", fixed = TRUE)
  }
})

test_that("stock-recruit descriptions show the fitted curve and fixed or estimated parameters", {
  fixed <- description_population_fixture(R_settings = list(process = "ar1",
    mu_form = ~ bh(ssb, lag = 3), sd = 0.3, phi = 0.4))
  estimated <- description_population_fixture(R_settings = list(process = "ar1",
    mu_form = ~ ricker(ssb, lag = 2)))
  bh <- description_population_text(.model_description_population(fixed)$recruitment)
  ricker <- description_population_text(.model_description_population(estimated)$recruitment)
  expect_match(bh, "Boundary years 2000.2002")
  expect_match(bh, "\\ell=3", fixed = TRUE)
  expect_match(bh, "\\frac{\\alpha S}{1+\\beta S}", fixed = TRUE)
  expect_match(bh, "process SD is fixed at 0.3", fixed = TRUE)
  expect_match(bh, "correlation is fixed at 0.4", fixed = TRUE)
  expect_match(ricker, "Boundary years 2000.2001")
  expect_match(ricker, "\\ell=2", fixed = TRUE)
  expect_match(ricker, "\\alpha S e^{-\\beta S}", fixed = TRUE)
  expect_match(ricker, "estimates the recruitment process SD", fixed = TRUE)
  expect_match(ricker, "estimates the annual recruitment correlation", fixed = TRUE)
})

test_that("mortality descriptions preserve fleet scopes, structural zeros and block support", {
  obs <- cod_obs
  trawl <- transform(obs$catch, fleet = "Trawl", obs = ifelse(age < 3, 0, obs * 0.6))
  obs$catch <- rbind(trawl, transform(obs$catch, fleet = "Gillnet", obs = obs * 0.4))
  d <- description_population_fixture(
    data = obs,
    F_settings = list(process = "cor_ar1",
      mu_form = ~ 0 + for_fleet("Trawl", ~ 1) + for_fleet("Gillnet", ~ age),
      age_breaks = list(Trawl = c(3, 7), Gillnet = NULL),
      cor_form = list(age = ~ fleet, year = ~ 1), sd_form = ~ fleet,
      mean_ages = 3:6),
    M_settings = list(process = "iid", mu_supplied = ~ I(0.3),
                      first_dev_year = 2002, age_breaks = c(3, 5))
  )
  sections <- .model_description_population(d)
  f <- description_population_text(sections$fishing)
  m <- description_population_text(sections$natural)
  expect_length(sections$fishing$missing, 0L)
  expect_match(f, "F_{a,y}=\\sum_f F_{a,y,f}", fixed = TRUE)
  expect_match(f, "Scoped formulas", fixed = TRUE)
  expect_match(f, "Fleet \x60Trawl\x60 .* have structural zero fishing mortality")
  expect_match(f, "age correlation is zero.*Trawl")
  expect_match(f, "sharing an estimated year correlation")
  expect_match(f, "average .* uses ages 3.6 in both sums")
  expect_match(f, "\\sum_a N_{a,y}F_{a,y}", fixed = TRUE)
  expect_match(m, "\\sum_a N_{a,y}M_{a,y}", fixed = TRUE)
  expect_length(sections$natural$missing, 0L)
  expect_match(m, "Ages 2, 6 retain their systematic natural mortality.", fixed = TRUE)
  expect_match(m, "Deviations begin in 2002.", fixed = TRUE)
  expect_match(m, "\\eta_{M,b(a),y}", fixed = TRUE)
})
