fleet_control_data <- function(controls, ...) {
  prepare_tam(sim_cod_obs, years = 1:7, ages = 2:8,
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
