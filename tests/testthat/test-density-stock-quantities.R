density_quantity_data <- function(data = cod_obs, ..., q_form = ~ 1, M_form = NULL,
                                  M_process = "off", M_breaks = NULL,
                                  projection = NULL, q_link = "log") {
  make_test_dat(data = data, years = 2000:2005, ages = 2:6,
    N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = M_process, mu_supplied = ~ I(.3), mu_form = M_form,
      age_breaks = M_breaks),
    index_settings = list(q_form = q_form, q_link = q_link),
    proj_settings = projection, ...)
}

density_quantity_objective <- function(dat, pars) {
  RTMB::MakeADFun(function(p) nll_fun(p, dat), pars, silent = TRUE)
}

test_that("mortality distinguishes age-specific biomass from whole-stock abundance and biomass", {
  forms <- list(
    B = ~ 0 + density_dependent(B),
    N_total = ~ 0 + density_dependent(N_total),
    B_total = ~ 0 + density_dependent(B_total)
  )
  for (key in names(forms)) {
    dat <- density_quantity_data(M_form = forms[[key]], projection = list(n_proj = 1L, catch = .005))
    pars <- make_par(dat)
    pars$beta_cov[] <- -.12
    obj <- density_quantity_objective(dat, pars)
    report <- obj$report()
    mass <- report$N * report$W
    expect_equal(unname(mass[, "6"]),
      unname(rowSums(report$N_plus * dat$W_plus_input)), tolerance = 1e-10)
    quantities <- list(B = mass, N_total = rowSums(report$N), B_total = rowSums(mass))
    expected <- matrix(.3, length(dat$years), length(dat$ages)) * quantities[[key]]^-.12
    expected[1L, ] <- .3
    expect_equal(unname(report$M), unname(expected), tolerance = 1e-9)
    expect_equal(report$M, report$mu_M)
    y <- which(dat$is_proj)
    catch <- report$N[y, ] * report$F[y, ] * -expm1(-report$Z[y, ]) / report$Z[y, ]
    expect_equal(sum(catch * report$W_catch[y, ]), .005, tolerance = 1e-6)
    expect_true(all(is.finite(obj$gr())))
  }
})

test_that("whole-stock abundance aliases preserve the model and shared mortality states", {
  a <- density_quantity_data(M_form = ~ 0 + density_dependent(N_total),
    M_process = "ar1", M_breaks = c(2, 7))
  b <- density_quantity_data(M_form = ~ 0 + density_dependent(abundance),
    M_process = "ar1", M_breaks = c(2, 7))
  expect_identical(a$covariate_terms$M, b$covariate_terms$M)
  pa <- make_par(a)
  pa$beta_cov[] <- .13
  pb <- tinyAM:::.merge_start_par(make_par(b), pa)
  expect_identical(pb, pa)
  oa <- density_quantity_objective(a, pa)
  ob <- density_quantity_objective(b, pb)
  expect_equal(oa$fn(), ob$fn())
  expect_equal(oa$gr(), ob$gr())
  expect_equal(oa$report()$mu_M, ob$report()$mu_M)
  expect_error(density_quantity_data(M_form = ~ 0 + density_dependent(B),
    M_process = "ar1", M_breaks = c(2, 7)), "separate M state|single.age|age_breaks")
})

test_that("a stock total in mortality guards against circular same-year recruitment", {
  d <- cod_obs
  d$maturity$obs[d$maturity$age == 2L] <- 0
  d$maturity$spawn_time <- .4
  expect_error(density_quantity_data(d, M_form = ~ 0 + density_dependent(N_total),
    R_settings = list(process = "off", mu_form = ~ bh(ssb, lag = 0))), "circular")
})

density_survey_input <- function() {
  d <- cod_obs
  # Terminal ages share a sampling time so an aggregated index still refers
  # to a well-defined time, while the remaining age rows have varying times.
  d$index$samp_time <- .05 + .08 * pmin(d$index$age, 6L)
  d$index$density_group <- ifelse(d$index$age < 4L, "young", NA_character_)
  d
}

survey_stock_quantities <- function(obs, report) {
  out <- vapply(seq_len(nrow(obs)), function(i) {
    year <- as.character(obs$year[i])
    age <- as.character(obs$age[i])
    N <- report$N[year, ] * exp(-obs$samp_time[i] * report$Z[year, ])
    B <- N * report$W[year, ]
    c(N = unname(N[age]), B = unname(B[age]), N_total = sum(N), B_total = sum(B))
  }, numeric(4))
  t(out)
}

test_that("density effects on catchability use the survey row's date for every age", {
  forms <- list(
    N = ~ 1 + density_dependent(N),
    B = ~ 1 + density_dependent(B),
    N_total = ~ 1 + density_dependent(N_total),
    B_total = ~ 1 + density_dependent(B_total)
  )
  d <- density_survey_input()
  for (key in names(forms)) {
    dat <- density_quantity_data(d, q_form = forms[[key]], projection = list(n_proj = 1L, F_mult = .8))
    pars <- make_par(dat)
    slope <- -.17
    if (key == "N") pars$log_q_power[] <- log1p(slope) else pars$beta_cov[] <- slope
    obj <- density_quantity_objective(dat, pars)
    report <- obj$report()
    index <- dat$obs$index
    quantities <- survey_stock_quantities(index, report)
    effect <- slope * log(quantities[, key])
    expect_equal(as.numeric(report$log_q_obs - report$log_q_base), unname(effect), tolerance = 1e-9)
    expected <- report$log_q_base + effect + log(quantities[, "N"])
    expect_equal(as.numeric(report$log_pred[dat$obs_map$type == "index"]), unname(expected), tolerance = 1e-9)
    expect_true(all(is.finite(obj$gr())))
  }
})

test_that("survey total aliases are equivalent in separate survey scopes and groups", {
  d <- density_survey_input()
  second <- d$index
  second$survey <- "Early RV"
  second$samp_time <- second$samp_time / 2
  d$index <- rbind(d$index, second)
  a <- density_quantity_data(d, q_form = ~ survey +
    for_survey("Fall 2J3KL", ~ 0 + density_dependent(N_total, by = density_group)) +
    for_survey("Early RV", ~ 0 + density_dependent(B_total)))
  b <- density_quantity_data(d, q_form = ~ survey +
    for_survey("Fall 2J3KL", ~ 0 + density_dependent(abundance, by = density_group)) +
    for_survey("Early RV", ~ 0 + density_dependent(biomass)))
  pars <- make_par(a)
  pars$beta_cov[grepl("N_total", names(pars$beta_cov), fixed = TRUE)] <- -.23
  pars$beta_cov[grepl("B_total", names(pars$beta_cov), fixed = TRUE)] <- .08
  expect_length(pars$beta_cov, 2L)
  expect_identical(make_par(a), make_par(b))
  starts <- tinyAM:::.merge_start_par(make_par(b), pars)
  expect_identical(starts$beta_cov, pars$beta_cov)
  oa <- density_quantity_objective(a, pars)
  ob <- density_quantity_objective(b, starts)
  expect_equal(oa$fn(), ob$fn(), tolerance = 1e-10)
  expect_equal(oa$gr(), ob$gr(), tolerance = 1e-10)
  expect_equal(oa$report()$log_pred, ob$report()$log_pred, tolerance = 1e-10)

  r <- oa$report()
  i <- a$obs$index
  qty <- survey_stock_quantities(i, r)
  young <- i$survey == "Fall 2J3KL" & i$age < 4L
  early <- i$survey == "Early RV"
  expected <- ifelse(young, -.23 * log(qty[, "N_total"]),
    ifelse(early, .08 * log(qty[, "B_total"]), 0))
  expect_equal(as.numeric(r$log_q_obs - r$log_q_base), unname(expected), tolerance = 1e-9)
  estimates <- tinyAM:::.tidy_obs_predictions(list(dat = a, rep = r))$index
  expect_equal(estimates$q_base, unname(exp(r$log_q_base)))
  expect_equal(estimates$q, unname(exp(r$log_q_obs)))
  expect_true(all(is.na(estimates$q_base_unit[young | early])))
  expect_equal(estimates$q_base_unit[!(young | early)], estimates$q_unit[!(young | early)])
  expect_error(density_quantity_data(d, q_form = ~ 1 + density_dependent(biomass),
    q_link = "logit"), "q_link|log link")
  expect_error(density_quantity_data(d, q_form = ~ 1 + density_dependent(N_total) +
    density_dependent(B)), "one.*density|overlap")
})


test_that("redrawn lognormal indices include the signed density effect on catchability", {
  dat <- density_quantity_data(density_survey_input(), q_form = ~ 1 + density_dependent(biomass))
  no_effect <- pars <- make_par(dat)
  pars$beta_cov[] <- .09
  set.seed(724)
  simulated <- nll_fun(pars, dat, simulate = TRUE)
  set.seed(724)
  baseline <- nll_fun(no_effect, dat, simulate = TRUE)
  expect_identical(simulated$log_r, baseline$log_r)
  pars$log_r <- simulated$log_r
  report <- density_quantity_objective(dat, pars)$report()
  index <- dat$obs_map$type == "index"
  observed <- dat$is_observed[index]
  log_observed <- function(draw) draw$log_obs[index][observed]
  qty <- survey_stock_quantities(dat$obs$index, report)
  expect_equal(unname(log_observed(simulated) - log_observed(baseline)),
    unname(.09 * log(qty[observed, "B_total"])), tolerance = 1e-9)
})
