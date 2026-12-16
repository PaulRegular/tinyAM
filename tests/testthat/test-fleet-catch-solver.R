test_that("fleet multipliers recover the catches generated under shared total mortality", {
  N <- c(2000, 1500, 1000, 500)
  M <- c(.25, .25, .3, .4)
  W <- cbind(c(.2, .5, .9, 1.2), c(.3, .6, .7, 1.1), c(.1, .6, .8, 1.3))
  ref <- cbind(c(.4, .3, .1, 0), c(0, .15, .3, .45), c(0, .2, .3, .2))
  active <- ref > 0
  for (k in list(c(A = .25, B = 1.5, C = 2), c(A = 0, B = 4, C = 2),
                 c(A = 1, B = 0, C = 0), c(A = 0, B = 0, C = 0))) {
    F <- sweep(ref, 2, k, "*")
    Z <- M + rowSums(F)
    quota <- stats::setNames(colSums(N * W * F * (1 - exp(-Z)) / Z), names(k))
    result <- .solve_fleet_catch(quota, N, W, ref, M, 2026, active)
    expect_equal(result, k, tolerance = 1e-10)
    expect_equal(.solve_fleet_catch(quota / 1000, N / 1000, W, ref, M, 2026, active),
      k, tolerance = 1e-10)
    expect_true(all(result[k == 0] == 0))
  }
})

test_that("jointly infeasible fleet catches fail even when each target alone is feasible", {
  W <- matrix(1, 1, 2)
  ref <- matrix(.2, 1, 2)
  run <- function(target) .solve_fleet_catch(target, 100, W, ref, .3, 2030, ref > 0)
  expect_error(run(c(A = 100, B = 0)), "2030.*infeasible")
  expect_error(run(c(A = 60, B = 60)), "2030.*infeasible")
  expect_error(run(c(A = 50, B = 50)), "2030.*infeasible")
  expect_equal(unname(run(c(A = 0, B = 60))["B"]),
    .solve_catch(60, 100, 1, .2, .3, 2030), tolerance = 1e-8)

  # Both fleets take the same ages, but only one age counts toward each
  # fleet's target. The biomass bounds alone cannot detect this conflict.
  ref <- matrix(c(.2, .1, .2, .1), 2, 2)
  expect_error(.solve_fleet_catch(c(A = 90, B = 90), c(100, 100), diag(2),
    ref, c(.2, .2), 2031, ref > 0), "2031.*infeasible")
})

test_that("fleet catch derivatives propagate abundance, weights, selectivity and mortality", {
  N <- c(14000, 9000, 2400)
  W <- cbind(c(.2, .6, .9), c(.1, .65, .8))
  ref <- cbind(c(.12, .17, .24), c(.1, .1, .13))
  M <- c(.3, .2, .15)
  x <- log(c(N, W, ref, M))
  fn <- function(z) {
    values <- exp(z)
    .solve_fleet_catch(c(A = 1100, B = 1300), values[1:3], RTMB::matrix(values[4:9], 3),
      RTMB::matrix(values[10:15], 3), values[16:18], 2026, ref > 0)
  }
  # A fit can begin at very low abundance. The tape must still work at the solution.
  initial <- x
  initial[1:3] <- 0
  tape <- RTMB::MakeTape(fn, initial)
  expect_true(all(is.finite(tape$jacobian(initial))))
  expect_equal(as.numeric(tape(x)), unname(fn(x)), tolerance = 1e-10)
  finite <- vapply(seq_along(x), function(i) {
    step <- numeric(length(x))
    step[i] <- 1e-5
    (fn(x + step) - fn(x - step)) / 2e-5
  }, numeric(2))
  expect_equal(tape$jacobian(x), unname(finite), tolerance = 1e-6)
})
