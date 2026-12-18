test_that("make_par builds shapes and starting values consistent with dat", {
  dat <- make_test_dat(
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "ar1", mu_form = ~ F_a_block + F_y_block),
    M_settings = list(process = "iid", mu_form = ~1, mu_supplied = NULL, age_breaks = seq(2, 14, 2))
  )
  par <- make_par(dat)

  # basic presence
  expect_true(all(c("log_sd_r", "log_sd_f", "log_q", "log_sd_catch", "log_sd_index", "log_r", "log_f") %in% names(par)))

  # shapes match the design matrices / grids
  expect_length(par$log_q, ncol(dat$q_modmat))
  expect_length(par$log_sd_catch, ncol(dat$sd_catch_modmat))
  expect_length(par$log_sd_index, ncol(dat$sd_index_modmat))
  expect_equal(length(par$log_r), length(dat$years) - 1L)

  # log_f rows are for historical years only (no projections here)
  expect_equal(dim(par$log_f), c(sum(!dat$is_proj), length(dat$ages)))
  expect_equal(sum(!dat$is_proj), length(dat$years)) # sanity

  # N process = iid -> log_n + log_sd_n
  expect_true("log_sd_n" %in% names(par))
  expect_equal(dim(par$log_n), c(length(dat$years) - 1L, length(dat$ages) - 1))

  # Temporal AR1 has one persistence parameter per group
  expect_true("logit_phi_f" %in% names(par))
  expect_identical(names(par$logit_phi_f), "year")
  expect_null(par$logit_rho_f)

  # M process iid => log_sd_m present; mu_form => mu_m present with right length
  expect_true("log_sd_m" %in% names(par))
  expect_true("mu_m" %in% names(par))
  expect_length(par$mu_m, ncol(dat$M_modmat))

  # First-year recruitment always has a fixed anchor
  expect_true("log_r0" %in% names(par))

  expect_false("missing" %in% names(par))

  # This model has zero starts apart from the survey scale.
  numeric_slots <- Filter(is.numeric, par[names(par) != "log_q"])
  expect_true(all(unlist(numeric_slots) == 0))
})

test_that("log catchability starts use matched historical observations by survey", {
  data <- cod_obs
  data$catch$obs <- 20
  a <- transform(data$index, survey = "A", obs = 2)
  b <- transform(a, survey = "B", obs = 2000)
  data$index <- rbind(b, a)
  prepare <- function(form) {
    make_test_dat(data = data, years = 2000:2003, ages = 2:20,
      index_settings = list(q_form = form))
  }
  par <- make_par(prepare(~ 0 + survey))
  expect_equal(par$log_q, c(surveyA = log(0.1), surveyB = log(100)))
  expect_equal(.merge_start_par(par, list(log_q = par$log_q * 0))$log_q, par$log_q * 0)
  expect_equal(unname(make_par(prepare(~ 1))$log_q), 0)

  # Only two valid pairs for A, and none for B. Out-of-window rows don't count.
  data$catch$obs[data$catch$year == 2000] <- NA_real_
  data$catch$obs[data$catch$year == 2001] <- 0
  i <- data$index
  i$obs[i$year %in% 2002:2003] <- NA_real_
  i$obs[i$survey == "A" & i$year == 2002 & i$age == 2] <- 5
  i$obs[i$survey == "A" & i$year == 2003 & i$age == 3] <- 20
  data$index <- i
  expect_equal(make_par(prepare(~ 0 + survey))$log_q, c(surveyA = log(0.5), surveyB = 0))
})

test_that("a single survey starts at one scale across age groups", {
  data <- cod_obs
  data$catch$obs <- 10
  data$index$obs <- 2
  starts <- function(form, link = "log") {
    make_par(make_test_dat(data = data, years = 2000:2003, ages = 2:20,
      index_settings = list(q_form = form, q_link = link)))
  }
  q <- starts(~ factor(age))$log_q
  expect_equal(q[["(Intercept)"]], log(0.2))
  expect_true(all(q[-1] == 0))
  expect_true(all(starts(~ 0 + factor(age))$log_q == log(2) - log(10)))
  expect_true(all(starts(~ factor(age), "logit")$logit_q == 0))
})

test_that("make_par shapes adapt when projections are enabled", {
  dat <- make_test_dat(
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL),
    M_settings = list(process = "iid", mu_form = NULL, mu_supplied = ~ I(0.3), age_breaks = seq(2, 14, 2)),
    proj_settings = list(n_proj = 2, n_mean = 3, F_mult = 1)
  )
  par <- make_par(dat)

  expect_equal(nrow(par$log_f), sum(!dat$is_proj))
  expect_equal(ncol(par$log_f), length(dat$ages))

  expect_equal(length(par$log_r), length(dat$years) - 1L)
  expect_equal(dim(par$log_n), c(length(dat$years) - 1L, length(dat$ages) - 1))
})

test_that("make_par includes/excludes mean-structure parameters appropriately", {
  # F mu_form present -> log_mu_f created
  datF <- make_test_dat(
    F_settings = list(process = "iid", mu_form = ~ F_a_block + F_y_block),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  parF <- make_par(datF)
  expect_true("log_mu_f" %in% names(parF))
  expect_length(parF$log_mu_f, ncol(datF$F_modmat))

  # F mu_form absent -> log_mu_f absent
  datF0 <- make_test_dat(
    F_settings = list(process = "rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  parF0 <- make_par(datF0)
  expect_false("log_mu_f" %in% names(parF0))

  # M mu_form present -> mu_m created
  datM <- make_test_dat(
    F_settings = list(process = "iid", mu_form = ~1),
    M_settings = list(process = "iid", mu_form = ~1, mu_supplied = NULL, age_breaks = seq(2, 14, 2))
  )
  parM <- make_par(datM)
  expect_true("mu_m" %in% names(parM))
  expect_length(parM$mu_m, ncol(datM$M_modmat))

  # Only M mu_supplied -> mu_m absent
  datM0 <- make_test_dat(
    F_settings = list(process = "iid", mu_form = ~1),
    M_settings = list(process = "iid", mu_form = NULL, mu_supplied = ~ I(0.3), age_breaks = seq(2, 14, 2))
  )
  parM0 <- make_par(datM0)
  expect_false("mu_m" %in% names(parM0))
})

test_that("make_par adds AR1 parameters only for processes set to ar1", {
  dat <- make_test_dat(
    N_settings = list(process = "ar1", init = "exp"),
    F_settings = list(process = "iid", mu_form = ~1),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  par <- make_par(dat)

  expect_true("logit_phi_n" %in% names(par))
  expect_identical(names(par$logit_phi_n), "year")
  expect_null(par$logit_rho_n)
  expect_false("logit_phi_f" %in% names(par))
  expect_false("logit_phi_m" %in% names(par))
})

test_that("make_par enforces M mu_form constancy within age_blocks (when provided)", {
  dat_bad <- make_test_dat(
    M_settings = list(
      process = "iid",
      mu_form = ~ factor(age), # varies by age
      mu_supplied = NULL,
      age_breaks = c(2, 3, 5, 7, 9, 11, 12, 14) # some blocks with >1 age
    )
  )
  expect_error(
    make_par(dat_bad),
    "M mean structure varies within M age_blocks"
  )
})

test_that("make_par starts latent M states at year 2 by default", {
  dat <- make_test_dat(
    M_settings = list(process = "iid", mu_form = ~1, mu_supplied = NULL)
  )
  par <- make_par(dat)
  expect_equal(rownames(par$log_m)[1], as.character(dat$years[2]))

  dat <- make_test_dat(
    M_settings = list(process = "iid", mu_form = ~1, mu_supplied = NULL, first_dev_year = 1983)
  )
  par <- make_par(dat)
  expect_equal(rownames(par$log_m)[1], as.character(dat$years[1]))
})
