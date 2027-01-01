#' Sample historical states conditional on fitted parameters
#'
#' Use Stan or a Gaussian approximation to examine uncertainty in historical
#' states and their predictions. The sampler holds all fixed parameters at their
#' estimates, including process standard deviations and correlations.
#' It samples the random effects jointly using the original model equations.
#'
#' @param fit One historical `tam_fit` with random effects.
#' @param method `"mle-mcmc"` (default) samples the conditional distribution
#'   with Stan. `"mle-mvn"` draws from its Gaussian approximation using the
#'   stored conditional mode and precision. Both use the same predictions.
#' @param chains Number of sequential Stan chains or batches of independent
#'   Gaussian samples.
#' @param iter Iterations per chain, including warmup. Defaults to 2,000 for
#'   Stan and 1,000 for Gaussian samples.
#' @param warmup Iterations used for adaptation in each Stan chain. The
#'   Gaussian method requires zero warmup.
#' @param seed Non-negative integer seed. The caller's random stream is preserved.
#' @param control Named list of Stan sampler controls, such as
#'   `list(adapt_delta = 0.95, max_treedepth = 12)`.
#' @param refresh Number of iterations between progress updates. Use zero for
#'   quiet sampling. Stan warnings remain visible.
#' @details
#' The experimental Stan method requires R 4.5 or later and the optional
#' package `tmbstan`. It rebuilds the joint likelihood, fixes the parameters
#' estimated by the outer optimizer and starts each chain at the conditional
#' mode. Stan samples the remaining parameters with the No-U-Turn Sampler
#' and the Laplace approximation disabled.
#'
#' The Gaussian method needs no Stan installation. It uses the random-effect
#' block of the joint precision matrix, conditional on the same fixed estimates.
#' It requires a valid stored precision matrix. Compare the two methods to
#' investigate the effect of approximating the conditional distribution.
#' Use [residuals.tam_fit()] with `draws` to examine one retained state.
#'
#' Review convergence warnings, divergent transitions, effective sample sizes
#' and R-hat values before interpreting draws. Check that the conditional
#' distribution is proper, especially with unpenalized initial states.
#' The samples exclude fixed-parameter uncertainty. Any bias in the fixed
#' estimates remains. Differences from the fitted intervals can reflect
#' this conditioning as well as the Gaussian approximation.
#'
#' @return A `tam_samples` object. `method` identifies the sampling method.
#'   Gaussian samples store random effects in `states` by iteration, batch
#'   and parameter. For Stan samples, `stanfit` contains the Stan fit.
#'   `as.array(x$stanfit)` gives retained draws by iteration, chain and
#'   parameter. Matrix parameters use R's column order. The final column
#'   `lp__` contains the log density. `fixed` contains
#'   the held estimates. `population` contains arrays by retained iteration,
#'   chain and year for abundance, biomass, SSB, recruitment, mean F, mean M,
#'   surplus production and its rate. The last two use consecutive biomass
#'   estimates and omit the final year. `predictions` contains arrays with
#'   the same first two dimensions
#'   for catches and survey indices by age, annual yield, fleet yield where
#'   applicable and summed survey indices. The last dimension follows the rows
#'   of `prediction_metadata`. Each draw uses the observation predictions from
#'   [tidy_obs_pred()]. Annual totals are calculated before taking quantiles.
#'   Intervals exclude future observation noise.
#'   For Stan, `diagnostics` gives the number of divergent transitions and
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
#'   gaussian <- sample_tam(fit, method = "mle-mvn")
#'   vis_tam(Fitted = fit, Gaussian = gaussian, Stan = draws)
#' }
#' }
#' @seealso [check_laplace()], [check_tam()], [get_ssb()], [tidy_tam()],
#'   [vis_tam()], [plot_draws()]
#' @export
sample_tam <- function(fit, chains = 4L, iter = if (method == "mle-mvn") 1000L else 2000L,
                       warmup = if (method == "mle-mvn") 0L else floor(iter / 2),
                       seed = 123456L, control = list(), refresh = 100L,
                       method = c("mle-mcmc", "mle-mvn")) {
  method <- match.arg(method)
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
  if (.has_unpenalized_states(fit$dat)) {
    cli::cli_inform("Unpenalized starting states are sampled. Check that the data identify them.")
  }
  if (method == "mle-mvn") {
    if (warmup != 0 || length(control)) {
      cli::cli_abort("Gaussian sampling requires zero warmup and no Stan controls.")
    }
    random <- .fitted_random_indices(fit)
    precision <- .diagnostic_joint_precision(fit)
    factor <- .precision_factor(precision[random, random, drop = FALSE])
    mode <- fit$parameter_values[random]
    values <- .with_diagnostic_seed(seed, replicate(iter * chains,
      mode + .precision_perturbation(factor), simplify = "matrix"))
    states <- array(t(matrix(values, nrow = length(mode))), c(iter, chains, length(mode)),
      dimnames = list(iterations = NULL, chains = paste0("batch:", seq_len(chains)),
        parameters = .state_labels(fit)))
    sampler <- list(states = states)
  } else {
    sampler <- .sample_stan(fit, chains, iter, warmup, seed, control, refresh)
  }
  .conditional_samples(fit, method, seed, sampler)
}

.conditional_samples <- function(fit, method, seed, sampler) {
  out <- structure(c(list(method = method, seed = seed, fixed = fit$opt$par,
    source = .sample_source(fit)), sampler), class = "tam_samples")
  reports <- .sample_reports(fit, .sample_states(out))
  # Saved fits from before surplus production have no metadata for those series.
  reports$population <- reports$population[intersect(names(reports$population), names(fit$pop))]
  out$metadata <- lapply(fit$pop[names(reports$population)], function(x) {
    x[intersect(c("year", "is_proj", "unit", "spawn_time", "timing"), names(x))]
  })
  out[names(reports)] <- reports
  out
}

.sample_stan <- function(fit, chains, iter, warmup, seed, control, refresh) {
  if (getRversion() < "4.5.0" || !requireNamespace("tmbstan", quietly = TRUE) ||
      utils::packageVersion("tmbstan") < "1.2.1" || !requireNamespace("rstan", quietly = TRUE)) {
    cli::cli_abort("Sampling requires R 4.5 or later and {.pkg tmbstan} 1.2.1 or later. Install it with {.code install.packages('tmbstan')}.")
  }
  target <- .conditional_objective(fit)
  # tmbstan temporarily sets R_PROFILE and restores an unset value as "".
  if (is.na(Sys.getenv("R_PROFILE", unset = NA_character_))) on.exit(Sys.unsetenv("R_PROFILE"))
  stanfit <- .with_diagnostic_seed(seed, tmbstan::tmbstan(target,
    laplace = FALSE, chains = chains, cores = 1L, iter = iter, warmup = warmup,
    init = rep("par", chains), seed = seed, control = control, refresh = refresh))
  if (!identical(as.numeric(dim(stanfit)), c(iter - warmup, chains, length(target$par) + 1))) {
    cli::cli_abort("Stan did not return all requested draws. Review the sampler messages.")
  }
  sampler <- rstan::get_sampler_params(stanfit, inc_warmup = FALSE)
  diagnostics <- data.frame(chain = seq_along(sampler),
    divergences = vapply(sampler, function(x) sum(x[, "divergent__"]), numeric(1)),
    max_depth = vapply(sampler, function(x) max(x[, "treedepth__"]), numeric(1)))
  list(stanfit = stanfit, diagnostics = diagnostics)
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
  if (report) dat$.sample_reports <- TRUE
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, map = map,
    ADreport = report, silent = TRUE)
  if (!isTRUE(all.equal(obj$par, mode[env$lrandom()])) ||
      !isTRUE(all.equal(fit$opt$par, mode[!env$lrandom()]))) {
    cli::cli_abort("Conditional parameter order or estimates differ from the fitted model.")
  }
  obj
}

# Check Stan's flattened column labels before using RTMB's parameter order.
.state_labels <- function(fit) {
  groups <- rle(names(fit$parameter_values[fit$obj$env$lrandom()]))
  unlist(Map(function(name, n) {
    if (n == 1L) name else sprintf("%s[%d]", name, seq_len(n))
  }, groups$values, groups$lengths), use.names = FALSE)
}

.stan_states <- function(draws, labels) {
  if (!identical(dimnames(draws)[[3L]], c(labels, "lp__"))) {
    cli::cli_abort("Stan draw columns do not match the fitted random effects.")
  }
  draws[, , seq_along(labels), drop = FALSE]
}

# Bind retained states to the likelihood and row order that generated them.
.sample_source <- function(fit) {
  list(mode = fit$parameter_values, map = fit$parameter_map,
    labels = .state_labels(fit), rows = fit$dat$obs_map,
    obs = fit$dat$obs_values, log_pred = fit$rep$log_pred, sd = fit$rep$sd_obs)
}

.validate_sample_fit <- function(fit, draws) {
  if (!inherits(draws, "tam_samples") || !identical(fit$opt$par, draws$fixed) ||
      !identical(.sample_source(fit), draws$source)) {
    cli::cli_abort("Supply conditional samples generated from the same fitted model and observations.")
  }
  invisible(TRUE)
}

.sample_states <- function(draws) {
  if (!inherits(draws, "tam_samples") || !is.character(draws$method) ||
      length(draws$method) != 1L || !draws$method %in% c("mle-mcmc", "mle-mvn")) {
    cli::cli_abort("Use samples from {.fn sample_tam} with a known sampling method.")
  }
  labels <- draws$source$labels
  if (identical(draws$method, "mle-mcmc")) {
    if (!requireNamespace("rstan", quietly = TRUE)) {
      cli::cli_abort("Install {.pkg rstan} to extract retained Stan states.")
    }
    a <- as.array(draws$stanfit)
    if (any(!is.finite(a))) cli::cli_abort("Stan returned non-finite samples.")
    a <- .stan_states(a, labels)
  } else {
    a <- draws$states
  }
  if (length(dim(a)) != 3L || any(dim(a) < 1L) ||
      !identical(dimnames(a)[[3L]], labels) || any(!is.finite(a))) {
    cli::cli_abort("Retained draws must contain finite states in the fitted parameter order.")
  }
  a
}

# Keep observed rows in their original order, including unfished ages and gaps.
.sample_observations <- function(draws, interval, fits, seed) {
  out <- draws$prediction_metadata[c("catch", "index")]
  matched <- Filter(function(x) inherits(x, "tam_fit") && identical(x$opt$par, draws$fixed) &&
    identical(.sample_source(x), draws$source), fits)
  if (length(matched)) {
    sampled <- .draw_observation_quantiles(matched[[1L]], draws, seed)
    attr(out, "quantile") <- attr(sampled, "quantile")
    attr(out, "residual_seed") <- attr(sampled, "residual_seed")
  }
  for (name in names(out)) {
    d <- out[[name]]
    if (!nrow(d)) next
    stats <- .draw_summary(draws$predictions[[name]], interval)
    names(stats)[1L] <- "pred"
    d$interval_type <- "conditional credible"
    d$pred_scale <- ifelse(d$family == "lognormal", "median", "mean")
    if (length(matched)) {
      fields <- grep("^quantile_", names(sampled[[name]]), value = TRUE)
      d[fields] <- sampled[[name]][fields]
    }
    out[[name]] <- cbind(d, stats)
  }
  out
}

#' @rdname sample_tam
#' @param x A `tam_samples` object.
#' @param ... Unused.
#' @export
print.tam_samples <- function(x, ...) {
  d <- dim(x$population$ssb)
  if (identical(x$method, "mle-mvn")) {
    cat(sprintf("%d independent conditional Gaussian draws at fitted fixed parameters (seed %d)\n",
      d[1] * d[2], x$seed))
    return(invisible(x))
  }
  cat("Conditional Stan samples with fixed parameters held at fitted values\n")
  cat(sprintf("%d chains with %d retained draws each (seed %d)\n", d[2], d[1], x$seed))
  print(x$diagnostics, row.names = FALSE)
  cat("Review R-hat and effective sample sizes in rstan::summary(x$stanfit).\n")
  invisible(x)
}
