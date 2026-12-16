# The scenario repeats a known historical value, which gives a direct check
# of the transformed and smoothed effects at every age.
scenario_design_data <- function() {
  dat <- lapply(cod_obs, function(d) d[d$year %in% 2000:2005, , drop = FALSE])
  for (nm in c("catch", "index", "pop_covariates")) {
    d <- dat[[nm]]
    d$temp <- d$year - 1999
    d$is_proj <- FALSE
    future <- d[d$year == 2005 & d$age %in% 2:8, , drop = FALSE]
    future[setdiff(names(future), c("age", "survey"))] <- NA
    future$year <- 2006
    future$is_proj <- TRUE
    future$temp <- 3
    dat[[nm]] <- rbind(d, future)
  }
  dat
}

test_that("projection values use historical transformations for population and observation formulas", {
  dat <- scenario_design_data()
  args <- list(ages = 2:8, years = 2000:2005,
    R_settings = list(process = "iid", mu_form = ~ scale(temp)),
    N_settings = list(process = "off", mu_form = ~ poly(temp, 2)),
    M_settings = list(mu_supplied = NULL, mu_form = ~ scale(temp)),
    index_settings = list(q_form = ~ 0 + for_survey("Fall 2J3KL", ~ poly(temp, 2)),
      sd_form = ~ scale(temp)),
    catch_settings = list(sd_form = ~ poly(temp, 2)))
  historical <- lapply(dat, function(d) d[d$year <= 2005, , drop = FALSE])
  base <- do.call(prepare_tam, c(list(data = historical), args))
  projected <- do.call(prepare_tam, c(list(data = dat, proj_settings = list(n_proj = 2)), args))

  check <- function(past, full, year) {
    expect_equal(full[year <= 2005, , drop = FALSE], past, ignore_attr = TRUE)
    expect_equal(full[year == 2006, , drop = FALSE], full[year == 2002, , drop = FALSE], ignore_attr = TRUE)
    expect_equal(full[year == 2007, , drop = FALSE], full[year == 2005, , drop = FALSE], ignore_attr = TRUE)
  }
  check(base$rec$matrix, projected$rec$matrix, projected$years)
  check(base$N_modmat, projected$N_modmat, projected$pop_data$year)
  check(base$M_modmat, projected$M_modmat, projected$pop_data$year)
  check(base$q_modmat, projected$q_modmat, projected$obs$index$year)
  check(base$sd_index_modmat, projected$sd_index_modmat, projected$obs$index$year)
  check(base$sd_catch_modmat, projected$sd_catch_modmat, projected$obs$catch$year)
})

test_that("recruitment projections use the fitted smooth or historical RW increments", {
  dat <- scenario_design_data()
  projected <- prepare_tam(dat, ages = 2:8, proj_settings = list(n_proj = 1),
    R_settings = list(process = "off", mu_form = ~ s(temp, k = 4)))
  term <- projected$R_terms[[1L]]
  expect_equal(term$design[7, ], term$design[3, ])
  expect_equal(term$smooth_fixed[7, ], term$smooth_fixed[3, ])

  # Only the youngest age enters recruitment. Keep the forecast within the
  # historical range across all ages but allow no historical RW contrasts.
  dat$pop_covariates$temp[dat$pop_covariates$age == 2 & !dat$pop_covariates$is_proj] <- 4
  expect_warning(rw <- prepare_tam(dat, ages = 2:8,
    proj_settings = list(n_proj = 1), R_settings = list(process = "rw", mu_form = ~ temp)),
    "cancel")
  expect_equal(ncol(rw$rec$matrix), 0L)
})

test_that("projection formulas reject new coefficients and changes to historical terms", {
  d <- data.frame(x = c(1:6, 2.5), is_proj = c(rep(FALSE, 6), TRUE))
  expect_error(.parse_q_formula(~ mono(x), d), "new level")
  expect_error(.parse_q_formula(~ factor(x), d), "new level")
  expect_error(.parse_q_formula(~ I(x - mean(x)), d), "changes the historical design")
})

test_that("projection coordinates cannot change the state grid of a non-year process", {
  d <- data.frame(year = 2000:2006, block = c(1:6, 0), obs = 1,
    is_proj = c(rep(FALSE, 6), TRUE))
  expect_error(.parse_q_formula(~ ar1(block), d), "historical range")
  d$block[7] <- 1000000
  expect_error(.parse_q_formula(~ rw(block), d), "historical range")
  term <- .parse_q_formula(~ rw(year), d)$q_terms[[1L]]
  expect_equal(term$groups[[1L]]$levels, 2000:2006)
})

test_that("supplied M cannot rescale historical years on the default population grid", {
  x <- cod_obs
  x$pop_covariates <- NULL
  expect_error(prepare_tam(x, years = 2010:2025, ages = 2:6,
    M_settings = list(mu_supplied = ~ I(exp(scale(year)))),
    proj_settings = list(n_proj = 3)), "changes historical values")
})

test_that("projection rows do not reorder estimated group coefficients", {
  d <- data.frame(year = c(1, 2, 1, 1), group = c("a", "c", "b", "c"),
    obs = c(1, NA, 2, 3), is_proj = c(FALSE, TRUE, FALSE, FALSE))
  design <- .parse_q_formula(~ q_power(N, by = group) + iid(year, by = group, sd = .2), d)
  expect_identical(design$q_power$levels, c("a", "b", "c"))
  expect_identical(design$q_power$index, c(1L, 3L, 2L, 3L))
  expect_identical(vapply(design$q_terms[[1L]]$groups, `[[`, "", "group"), c("a", "b", "c"))
})
