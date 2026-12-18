#' Sample historical states conditional on fitted parameters
#'
#' Use Stan to examine uncertainty in population trajectories and other
#' random effects. The sampler holds all fitted fixed parameters at their
#' estimates, including process standard deviations and correlations.
#' It samples the random effects jointly using the original model equations.
#'
#' @param fit One historical `tam_fit` with random effects.
#' @param chains Number of Stan chains to run in sequence.
#' @param iter Iterations per chain, including warmup.
#' @param warmup Iterations per chain used for adaptation and discarded.
#' @param seed Non-negative integer seed. The caller's random stream is preserved.
#' @param control Named list of Stan sampler controls, such as
#'   `list(adapt_delta = 0.95, max_treedepth = 12)`.
#' @param refresh Number of iterations between progress updates. Use zero for
#'   quiet sampling. Stan warnings remain visible.
#' @details
#' This experimental diagnostic requires R 4.5 or later and the optional
#' package `tmbstan`. It rebuilds the joint likelihood, fixes the parameters
#' estimated by the outer optimizer and starts each chain at the conditional
#' mode. Stan samples the remaining parameters with the No-U-Turn Sampler
#' and the Laplace approximation disabled.
#'
#' Review convergence warnings, divergent transitions, effective sample sizes
#' and R-hat values before interpreting draws. Check that the conditional
#' distribution is proper, especially with unpenalized initial states.
#' The samples exclude fixed-parameter uncertainty. Any bias in the fixed
#' estimates remains. Differences from the fitted intervals can reflect
#' this conditioning as well as the Gaussian approximation.
#'
#' @return A `tam_samples` object. `stanfit` contains the Stan fit.
#'   `as.array(x$stanfit)` gives retained draws by iteration, chain and
#'   parameter. Matrix parameters use R's column order. The final column
#'   `lp__` contains the log density. `fixed` contains
#'   the held estimates. `population` contains arrays by retained iteration,
#'   chain and year for abundance, biomass, SSB, recruitment, mean F and
#'   mean M. `diagnostics` gives the number of divergent transitions and
#'   maximum tree depth reached per chain after warmup. Use [get_ssb()]
#'   and the other annual getters for medians and central intervals.
#' @examples
#' \dontrun{
#' if (getRversion() >= "4.5.0" && requireNamespace("tmbstan", quietly = TRUE)) {
#'   fit <- fit_tam(cod_obs, years = 1983:2025, ages = 2:14, silent = TRUE)
#'   draws <- sample_tam(fit, chains = 4, iter = 2000, seed = 42)
#'   draws
#'   draws$diagnostics
#'   rstan::summary(draws$stanfit)$summary
#'   get_ssb(Fitted = fit, Conditional = draws)
#'   get_recruitment(draws, interval = 0.8)
#'   out <- tidy_tam(fit, draws)
#'   plot_draws(draws, variable = "ssb", n = 50)
#'   vis_tam(fit, draws)
#' }
#' }
#' @seealso [check_laplace()], [check_tam()], [get_ssb()], [tidy_tam()],
#'   [vis_tam()], [plot_draws()]
#' @export
sample_tam <- function(fit, chains = 4L, iter = 2000L, warmup = floor(iter / 2),
                       seed = 123456L, control = list(), refresh = 100L) {
  .require_tam_fit(fit, "fit")
  if (is.null(fit$obj) || !length(fit$parameter_values)) {
    cli::cli_abort("Sampling requires the fitted objective and stored parameter values.")
  }
  if (!length(fit$obj$env$.random)) cli::cli_abort("There are no random effects to sample.")
  if (any(fit$dat$is_proj)) cli::cli_abort("Use a historical fit without projections.")
  if (!isTRUE(fit$is_converged)) cli::cli_abort("Check model convergence with {.fn check_tam} before sampling.")
  for (arg in c("chains", "iter", "warmup", "refresh")) {
    x <- get(arg)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
        x > .Machine$integer.max || x != floor(x)) {
      cli::cli_abort("{.arg {arg}} must be a non-negative integer.")
    }
  }
  if (chains < 1 || iter - warmup < 2) {
    cli::cli_abort("Use at least one chain and retain at least two iterations per chain after warmup.")
  }
  .validate_named_list(control, "control", allow_empty = TRUE)
  seed <- .validate_process_seed(seed, arg = "seed")
  if (getRversion() < "4.5.0" || !requireNamespace("tmbstan", quietly = TRUE) ||
      utils::packageVersion("tmbstan") < "1.2.1" || !requireNamespace("rstan", quietly = TRUE)) {
    cli::cli_abort("Sampling requires R 4.5 or later and {.pkg tmbstan} 1.2.1 or later. Install it with {.code install.packages('tmbstan')}.")
  }
  target <- .conditional_objective(fit)
  if (.has_unpenalized_states(fit$dat)) {
    cli::cli_inform("Unpenalized starting states are sampled. Check that the data identify them.")
  }
  # tmbstan temporarily sets R_PROFILE and restores an unset value as "".
  if (is.na(Sys.getenv("R_PROFILE", unset = NA_character_))) on.exit(Sys.unsetenv("R_PROFILE"))
  stanfit <- .with_diagnostic_seed(seed, tmbstan::tmbstan(target,
    laplace = FALSE, chains = chains, cores = 1L, iter = iter, warmup = warmup,
    init = rep("par", chains), seed = seed, control = control, refresh = refresh))
  if (!identical(as.numeric(dim(stanfit)), c(iter - warmup, chains, length(target$par) + 1))) {
    cli::cli_abort("Stan did not return all requested draws. Review the sampler messages.")
  }
  draws <- as.array(stanfit)
  if (any(!is.finite(draws))) cli::cli_abort("Stan returned non-finite samples.")
  population <- .sample_population(fit, draws)
  sampler <- rstan::get_sampler_params(stanfit, inc_warmup = FALSE)
  diagnostics <- data.frame(chain = seq_along(sampler),
    divergences = vapply(sampler, function(x) sum(x[, "divergent__"]), numeric(1)),
    max_depth = vapply(sampler, function(x) max(x[, "treedepth__"]), numeric(1)))
  structure(list(stanfit = stanfit, fixed = fit$opt$par, seed = seed,
    population = population, diagnostics = diagnostics,
    metadata = lapply(fit$pop[names(population)], function(x) {
      x[intersect(c("year", "is_proj", "unit", "spawn_time", "timing"), names(x))]
    })), class = "tam_samples")
}

# Map every fitted fixed coefficient to its stored value, including coefficients
# on a bound. Leave all former random effects exposed to Stan in fitted order.
.conditional_objective <- function(fit, report = FALSE) {
  mode <- fit$parameter_values
  env <- fit$obj$env
  par <- env$parList(par = mode)
  fixed <- setdiff(names(par), env$.random)
  map <- fit$parameter_map
  map[fixed] <- lapply(par[fixed], function(x) factor(rep(NA, length(x))))
  dat <- fit$dat
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, map = map,
    ADreport = report, silent = TRUE)
  if (!isTRUE(all.equal(obj$par, mode[env$lrandom()])) ||
      !isTRUE(all.equal(fit$opt$par, mode[!env$lrandom()]))) {
    cli::cli_abort("Conditional parameter order or estimates differ from the fitted model.")
  }
  obj
}

# Evaluate the model's existing annual reports on the same parameter tape as
# the fit. Preserve chain and iteration indices for downstream diagnostics.
.sample_population <- function(fit, draws) {
  obj <- .conditional_objective(fit, report = TRUE)
  groups <- rle(names(obj$par))
  labels <- unlist(Map(function(name, n) {
    if (n == 1L) name else sprintf("%s[%d]", name, seq_len(n))
  }, groups$values, groups$lengths), use.names = FALSE)
  if (!identical(dimnames(draws)[[3L]], c(labels, "lp__"))) {
    cli::cli_abort("Stan draw columns do not match the fitted random effects.")
  }
  annual <- .annual_reports
  index <- obj$env$ADreportIndex()[paste0("log_", names(annual))]
  years <- fit$dat$years
  if (any(lengths(index) != length(years))) cli::cli_abort("Annual model reports are incomplete.")
  tape <- RTMB::GetTape(obj)
  positions <- unlist(index, use.names = FALSE)
  values <- apply(draws, 1:2, function(x) exp(tape(x[seq_along(labels)])[positions]))
  if (any(!is.finite(values))) cli::cli_abort("Non-finite population estimates in the sampled states.")
  out <- lapply(seq_along(annual), function(i) {
    rows <- (i - 1L) * length(years) + seq_along(years)
    tab <- aperm(values[rows, , , drop = FALSE], c(2, 3, 1))
    dimnames(tab) <- c(dimnames(draws)[1:2], list(year = as.character(years)))
    tab
  })
  names(out) <- unname(annual)
  # Structurally zero fishing mortality has a finite log-report placeholder.
  zero <- fit$rep$F_bar == 0 & tape(obj$par)[index$log_F_bar] == 0
  out$F_bar[, , zero] <- 0
  out
}

#' @rdname sample_tam
#' @param x A `tam_samples` object.
#' @param ... Unused.
#' @export
print.tam_samples <- function(x, ...) {
  d <- dim(x$population$ssb)
  cat("Conditional Stan samples with fixed parameters held at fitted values\n")
  cat(sprintf("%d chains with %d retained draws each (seed %d)\n", d[2], d[1], x$seed))
  print(x$diagnostics, row.names = FALSE)
  cat("Review R-hat and effective sample sizes in rstan::summary(x$stanfit).\n")
  invisible(x)
}
