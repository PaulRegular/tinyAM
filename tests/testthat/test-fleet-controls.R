fleet_control_data <- function(controls, ..., data = sim_cod_obs) {
  prepare_tam(data, years = 1:7, ages = 2:8,
    index_settings = list(q_form = ~ survey),
    proj_settings = controls, ...)
}

test_that("fleet controls align by name and calendar year", {
  fleets <- sort(unique(as.character(sim_cod_obs$catch$fleet)))
  mult <- setNames(as.list(seq_along(fleets)), rev(fleets))
  mult$Trawl <- c(`9` = 0, `8` = .5)
  d <- fleet_control_data(list(n_proj = 2, F_mult = mult))
  k <- d$proj_settings$F_mult
  expect_identical(colnames(k), d$fleets)
  expect_identical(rownames(k), c("8", "9"))
  expect_equal(unname(k[, "Trawl"]), c(.5, 0))
  expect_equal(unname(k[, "Gillnet"]), rep(mult$Gillnet, 2))
  expect_false(any(.projection_closed(d)[!d$is_proj, ]))
  expect_equal(.projection_closed(d)[d$is_proj, ], k == 0)

  target <- k[2:1, rev(d$fleets)]
  a <- fleet_control_data(list(n_proj = 2, catch = target))
  expect_equal(a$proj_settings$catch, k)
  expect_null(a$proj_settings$F_mult)
  b <- fleet_control_data(list(n_proj = 1, catch = k[1, , drop = FALSE]))
  expect_equal(b$proj_settings$catch, k[1, , drop = FALSE])
  shared <- fleet_control_data(list(n_proj = 2, catch = c(1, 0)))
  expect_equal(unname(shared$proj_settings$catch), c(1, 0))
  expect_true(all(.projection_closed(shared)["9", ]))
})

test_that("fleet controls reject ambiguous, incomplete and invalid targets", {
  x <- fleet_control_data(list(n_proj = 2))
  control <- function(value) {
    x$proj_settings$F_mult <- value
    .projection_control(x, "F_mult")
  }
  z <- matrix(1, 2, length(x$fleets), dimnames = list(8:9, x$fleets))
  expect_error(control(z[, -1, drop = FALSE]), "every fleet")
  expect_error(control(unname(z)), "every projection year")
  expect_error(control(z[c(1, 1), ]), "every projection year")
  expect_error(control(z[, c(1, 1, 2)]), "every fleet")
  expect_error(control(list(Trawl = 1)), "every fleet")
  expect_error(control(list(1, 1, 1)), "every fleet")
  expect_error(control(setNames(rep(list(1), 3), c("Unknown", "Trawl", "Gillnet"))), "every fleet")
  for (value in list(NA_real_, Inf, -1, "2", 1:3, c(`8` = 1, `10` = 1))) {
    rates <- setNames(rep(list(1), length(x$fleets)), x$fleets)
    rates$Trawl <- value
    expect_error(control(rates), "Trawl")
  }
  expect_error(prepare_tam(cod_obs, proj_settings = list(n_proj = 2, catch = list(A = 1))),
    "fleet column")
  expect_error(.retro_projection(list(F_mult = matrix(1))), "one finite")
  expect_error(.retro_projection(list(catch = z)), "observed")
})

test_that("each fleet scales its terminal F and closures change total selectivity", {
  mult <- list(Trawl = c(0, 0, 1.2), Gillnet = c(.5, 0, 1), Longline = c(.8, 0, 0))
  x <- sim_cod_obs
  unfished <- with(x$catch, (fleet == "Gillnet" & age < 4) | (fleet == "Longline" & age < 5))
  x$catch$obs[unfished] <- 0
  d <- fleet_control_data(list(n_proj = 3, F_mult = mult), data = x,
    F_settings = list(age_breaks = list(Trawl = NULL, Gillnet = c(4, 6, 9),
      Longline = c(5, 7, 9)), mean_ages = 2:3), N_settings = list(process = "off"))
  p <- make_par(d)
  p$log_f[] <- rep(log(seq(.03, .25, length.out = ncol(p$log_f))), each = nrow(p$log_f))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  r <- obj$report()
  expect_true(all(is.finite(obj$gr())))
  for (f in names(mult)) {
    for (i in 1:3) {
      expect_equal(r$F_fleet[7 + i, , f], r$F_fleet[7, , f] * mult[[f]][i])
    }
  }
  expect_equal(r$F, apply(r$F_fleet, 1:2, sum))
  expect_equal(r$F_bar[8], c(`8` = 0), ignore_attr = TRUE)
  expect_equal(r$selectivity[8, ], r$F[8, ] / max(r$F[8, ]))
  expect_equal(r$selectivity[9, ], r$selectivity[7, ])
  expect_equal(r$total_yield_pred[9], 0, ignore_attr = TRUE)
  expect_equal(unname(r$N[9, 2]), unname(r$N[8, 1] * exp(-r$Z[8, 1])))
  expect_true(all(r$catch_pred_by_fleet[8, , "Trawl"] == 0))
})

test_that("identical fleet multipliers reproduce a shared control", {
  k <- c(1.2, .7)
  shared <- fleet_control_data(list(n_proj = 2, F_mult = k))
  separate <- fleet_control_data(list(n_proj = 2,
    F_mult = list(Trawl = k, Gillnet = k, Longline = k)))
  p <- make_par(shared)
  p$log_f[] <- log(.05)
  a <- RTMB::MakeADFun(function(p) nll_fun(p, shared), p, silent = TRUE)
  b <- RTMB::MakeADFun(function(p) nll_fun(p, separate), p, silent = TRUE)
  expect_equal(a$fn(), b$fn())
  expect_equal(a$gr(), b$gr())
  expect_equal(a$report(), b$report())
})

test_that("joint fleet targets recover a known fishing trajectory and shared mortality", {
  x <- sim_cod_obs
  x$weight$is_proj <- FALSE
  w <- subset(x$weight, year == 7 & type == "catch" & age == 10 & fleet == "Trawl")
  x$weight <- rbind(x$weight, transform(w, year = 8, obs = 3.2, is_proj = TRUE))
  scenario <- function(control) fleet_control_data(c(list(n_proj = 4), control),
    N_settings = list(process = "off"), data = x)
  d <- scenario(list(F_mult = list(
    Trawl = c(1.2, .4, 0, 0), Gillnet = c(.4, 1, 0, 1), Longline = c(.7, 0, 0, 0))))
  p <- make_par(d)
  p$log_f[] <- rep(log(seq(.02, .18, length.out = ncol(p$log_f))), each = nrow(p$log_f))
  p$log_r0 <- log(1e5)
  p$log_r[] <- log(1e5)
  known <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  reference <- known$report()
  targets <- apply(reference$yield_pred_by_fleet[d$is_proj, , ], c(1, 3), sum)
  q <- scenario(list(catch = targets))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, q), p, silent = TRUE)
  r <- obj$report()
  expect_equal(obj$fn(), known$fn())
  expect_equal(obj$gr(), known$gr())
  for (nm in c("F_fleet", "F", "Z", "N", "N_plus", "S_total", "W_catch_fleet",
               "total_yield_pred", "catch_pred_by_fleet", "log_pred", "selectivity")) {
    expect_equal(r[[nm]], reference[[nm]], tolerance = 1e-8, info = nm)
  }
  expect_equal(apply(r$yield_pred_by_fleet[q$is_proj, , ], c(1, 3), sum),
    targets, tolerance = 1e-8)
  expect_equal(r$Z, r$M + apply(r$F_fleet, 1:2, sum))
})
