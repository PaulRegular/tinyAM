test_that("an optimizer error retries data-based catchability only for default starts", {
  attempts <- numeric()
  local_mocked_bindings(nlminb = function(start, ...) {
    attempts <<- c(attempts, unname(start[names(start) == "log_q"]))
    stop("non-finite gradient")
  })
  fit <- function(start = NULL) fit_tam(
    cod_obs, years = 2000:2003, ages = 2:6, index_settings = list(q_form = ~ 1),
    start_par = start, silent = TRUE
  )
  expect_warning(expect_error(fit(), "non-finite gradient"), "Retrying once")
  expect_length(attempts, 2L)
  expect_true(attempts[1] != 0)
  expect_equal(attempts[2], 0)
  attempts <- numeric()
  expect_error(fit(list(log_q = -3)), "non-finite gradient")
  expect_equal(attempts, -3)
})

test_that("a catchability retry replaces a returned fit only on optimizer success", {
  retry_code <- 0L
  local_mocked_bindings(
    MakeADFun = function(func, parameters, ...) {
      label <- if (all(parameters$log_q == 0)) "retry" else "first"
      list(par = parameters$log_q, fn = function(...) stop(label))
    },
    nlminb = function(start, ...) {
      list(convergence = if (all(start == 0)) retry_code else 1L, message = "false convergence")
    }
  )
  # The first evaluation after optimization identifies the selected objective.
  fit <- function() fit_tam(cod_obs, years = 2000:2003, ages = 2:6,
    index_settings = list(q_form = ~ 1), silent = TRUE)
  expect_warning(expect_error(fit(), "^retry$"), "Retrying once")
  retry_code <- 1L
  expect_warning(expect_error(fit(), "^first$"), "Retrying once")
})

test_that("fit starts use stored modes without requiring uncertainty", {
  dat <- prepare_tam(cod_obs, years = 1983:1990, ages = 2:5)
  p <- make_par(dat)
  source <- structure(list(parameter_values = 123,
    obj = list(env = list(parList = function(par) { expect_equal(par, 123); p })),
    sdrep = NULL, dat = dat), class = "tam_fit")
  before <- source
  expect_equal(.start_parameters(source, dat), p)
  expect_identical(source, before)
  expect_equal(.merge_start_par(p, .start_parameters(source, dat)), p)
  changed <- dat; changed$index_settings$q_link <- "logit"
  expect_message(starts <- .start_parameters(source, changed), "q_link changed")
  expect_false("log_q" %in% names(starts))
  expect_equal(starts$log_f, p$log_f)
  expect_error(.start_parameters(1, dat), "named parameter list")
})

test_that("catch projections separate historical N states and zero-start innovations", {
  for (process in c("iid", "rw", "ar1")) {
    args <- list(data = cod_obs, years = 1983:1985, ages = 2:4,
      N_settings = list(process = process), index_settings = list(q_form = ~ 1))
    catch <- do.call(prepare_tam, c(args,
      list(proj_settings = list(n_proj = 2, catch = c(1, 2)))))
    par <- make_par(catch)
    expect_identical(rownames(par$log_n), as.character(1984:1985))
    expect_identical(dimnames(par$eta_n_proj),
      list(year = as.character(1986:1987), age = as.character(3:4)))
    expect_true(all(par$eta_n_proj == 0))

    fixed_F <- do.call(prepare_tam, c(args,
      list(proj_settings = list(n_proj = 2, F_mult = 1))))
    fixed_par <- make_par(fixed_F)
    expect_identical(rownames(fixed_par$log_n), as.character(1984:1987))
    expect_null(fixed_par$eta_n_proj)
    historical <- make_par(do.call(prepare_tam, args))
    expect_identical(rownames(historical$log_n), as.character(1984:1985))
    expect_null(historical$eta_n_proj)
  }
})

test_that("catch projection innovations are random without supplying historical process support", {
  setup <- NULL
  local_mocked_bindings(MakeADFun = function(func, parameters, random, map, ...) {
    setup <<- list(parameters = parameters, random = random, map = map)
    cli::cli_abort("Parameter setup complete.")
  })
  for (process in c("rw", "ar1")) {
    years <- if (process == "rw") 1983:1985 else 1983:1984
    expect_error(fit_tam(cod_obs, years = years, ages = 2:3,
      N_settings = list(process = process), R_settings = list(process = "off", mu_form = ~ 1),
      F_settings = list(process = "off", mu_form = ~ 1), index_settings = list(q_form = ~ 1),
      proj_settings = list(n_proj = 3, catch = 1), silent = TRUE), "Parameter setup complete")
    expect_true(all(c("log_n", "eta_n_proj") %in% setup$random))
    expect_identical(dim(setup$parameters$log_n), c(length(years) - 1L, 1L))
    expect_identical(dim(setup$parameters$eta_n_proj), c(3L, 1L))
    if (process == "rw") {
      expect_null(setup$map$log_sd_n)
    } else {
      expect_null(setup$parameters$logit_phi_n)
    }
  }
  # The first level alone carries no information on the RW innovation SD.
  short <- function(projection) fit_tam(cod_obs, years = 1983:1984, ages = 2:3,
    N_settings = list(process = "rw"), R_settings = list(process = "off", mu_form = ~ 1),
    F_settings = list(process = "off", mu_form = ~ 1), index_settings = list(q_form = ~ 1),
    proj_settings = projection, silent = TRUE)
  expect_error(short(NULL), "Parameter setup complete")
  expect_identical(is.na(setup$map$log_sd_n), TRUE)
  expect_error(short(list(n_proj = 3, catch = 1)), "one historical increment")
})

test_that("fit starts do not treat source forecasts as historical N states", {
  prepare <- function(years, projection) prepare_tam(cod_obs,
    years = years, ages = 2:4, N_settings = list(process = "iid"),
    index_settings = list(q_form = ~ 1), proj_settings = projection)
  target <- prepare(1983:1987, list(n_proj = 2, catch = 1))
  for (control in c("F_mult", "old_catch", "catch")) {
    source_dat <- prepare(1983:1985, if (control == "F_mult")
      list(n_proj = 3, F_mult = 1) else list(n_proj = 3, catch = 1))
    par <- make_par(source_dat)
    if (control == "old_catch") {
      par$log_n <- matrix(0, 5L, 2L,
        dimnames = list(year = as.character(1984:1988), age = as.character(3:4)))
      par$eta_n_proj <- NULL
    }
    par$log_n[] <- seq_along(par$log_n)
    if (!is.null(par$eta_n_proj)) par$eta_n_proj[] <- 7
    source_values <- par
    source <- structure(list(dat = source_dat, parameter_values = 123,
      obj = list(env = list(parList = function(par) {
        expect_equal(par, 123)
        source_values
      }))), class = "tam_fit")
    original <- source
    starts <- .start_parameters(source, target)
    expect_identical(rownames(starts$log_n), as.character(1984:1985))
    expect_null(starts$eta_n_proj)
    merged <- .merge_start_par(make_par(target), starts)
    expect_equal(merged$log_n[as.character(1984:1985), ],
      par$log_n[as.character(1984:1985), ])
    expect_true(all(merged$log_n[as.character(1986:1987), ] == 0))
    expect_true(all(merged$eta_n_proj == 0))
    expect_identical(source, original)
    if (control == "F_mult") {
      expect_identical(.start_parameters(source, source_dat)$log_n, par$log_n)
    }
  }
  manual <- make_par(target)
  manual$eta_n_proj[] <- -.2
  expect_identical(.start_parameters(manual, target), manual)
  expect_identical(.merge_start_par(make_par(target), manual)$eta_n_proj,
    manual$eta_n_proj)
})
