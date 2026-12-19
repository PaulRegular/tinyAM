#' Check the Laplace approximation by simulation
#'
#' Simulate new population states and observations at the fitted parameter
#' values. Check whether the simulator agrees with the likelihood and
#' estimate how much the Laplace approximation could shift parameter estimates.
#' Run this separately from [check_tam()] on candidate assessment models.
#'
#' @inheritParams check_tam
#' @param n Number of simulated data sets per model. Use many more simulations
#'   than estimated fixed parameters. Increase `n` and repeat with another
#'   seed to check the stability of an important finding.
#' @param seed Non-negative integer. Each model starts from the same local
#'   random seed. The caller's random number stream is preserved.
#'
#' @details
#' Each simulation uses [nll_fun()] to generate new states, formula effects
#' and observations. Observation gaps stay in the same places. The fixed
#' parameters stay at their fitted values. Only the conditional modes of
#' the random effects are optimized for each simulated data set.
#'
#' 1. Examine the joint test first. A small p-value can indicate a mismatch
#'    between simulation and the joint likelihood. Investigate this before
#'    interpreting the marginal test.
#' 2. The marginal test checks whether the gradients after integrating out
#'    the random effects average to zero. With enough simulations it can
#'    detect small approximation errors.
#' 3. Compare the estimated bias with the fitted standard error. Assess the
#'    importance of a shift for the quantities that inform management.
#'    These estimates describe local approximation error on the model's
#'    internal scales. They do not measure total estimator bias or establish
#'    that the model fits the data well.
#'
#' The calculations follow `TMB::checkConsistency()` using tinyAM's simulator.
#' For each test, let \eqn{g} be the mean gradient of the negative
#' log likelihood with respect to fixed parameters and \eqn{V} the sample
#' covariance of the gradients. The test compares \eqn{n g^T V^{-1} g}
#' with a chi-squared distribution with one degree of freedom per fixed
#' parameter. The estimated parameter bias is \eqn{-V^{-1}g} from the
#' marginal gradients. Both calculations use only replicates with finite
#' gradients for both tests. Inspect any failures. Selective failures can
#' distort the results. The chi-squared approximation can be poor when the
#' number of simulations is close to the number of fixed parameters.
#'
#' Supported fits use historical lognormal observations without projections
#' or measured covariate processes. Fits without random effects need no
#' Laplace approximation. For N, F and M random walks and latent initial
#' abundances, simulation holds unpenalized starting states at fitted values
#' while the likelihood integrates them out. Treat these checks as exploratory.
#' Active parameter bounds also limit interpretation of the estimated bias.
#'
#' @return A `tam_laplace_check` list with `status`, `notes`, `seed`, requested
#'   `n` and usable `n_used`. The status describes the calculation only.
#'   `"ok"` means both tests ran with all replicates. `"partial"` indicates
#'   failed replicates or an unavailable joint test. `"unavailable"` means
#'   the marginal test could not be computed. `"not_applicable"` identifies
#'   a model with no random effects.
#'   For a simulated model, `joint` and `marginal` each contain a `p.value`
#'   and a `scores` matrix of negative log likelihood gradients with one
#'   row per simulation and one column per estimated fixed parameter.
#'   `failures` identifies omitted replicates and their reasons. The
#'   `parameters` table gives fitted estimates, estimated bias, standard errors,
#'   signed `bias_over_se` and active bounds. Unavailable statistics are
#'   `NA`. Multiple models or an explicit `model_list` return a named list
#'   of checks. The original fits and their convergence status are unchanged.
#' @examples
#' \dontrun{
#' fit <- fit_tam(cod_obs, years = 1983:2025, ages = 2:14)
#' check_tam(fit)
#' chk <- check_laplace(fit, n = 200, seed = 42)
#' chk
#' chk$parameters
#' chk$failures
#' alternative <- update(fit, F_settings = list(process = "ar1", mu_form = ~ 1))
#' checks <- check_laplace(Base = fit, Alternative = alternative)
#' checks$Alternative$marginal$p.value
#' }
#' @seealso [check_tam()], [sim_tam()], [process_residuals()]
#' @export
check_laplace <- function(fit, ..., n = 200L, seed = 123456L, model_list = NULL) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 2 || n > .Machine$integer.max || n != floor(n)) {
    cli::cli_abort("{.arg n} must be an integer of at least two.")
  }
  seed <- .validate_process_seed(seed, arg = "seed")
  dots <- list(...)
  expressions <- as.list(substitute(list(...)))[-1L]
  if (!missing(fit)) {
    dots <- c(list(fit), dots)
    expressions <- c(list(substitute(fit)), expressions)
  }
  models <- .dots_or_list(dots, expressions, model_list)$fits
  checks <- lapply(models, .check_laplace_fit, n = as.integer(n), seed = seed)
  if (is.null(model_list) && length(checks) == 1L) return(checks[[1L]])
  structure(checks, class = c("tam_laplace_checks", "list"))
}

# Record one objective per fit. Observations travel as a final fixed block
# so each new data set can use the same differentiation tape.
.check_laplace_fit <- function(fit, n, seed) {
  .require_tam_fit(fit, arg = "fit")
  dat <- fit$dat
  random <- fit$obj$env$.random
  result <- structure(list(status = "unavailable", notes = character(),
    seed = seed, n = n, n_used = 0L), class = "tam_laplace_check")
  skip <- function(reason, status = "unavailable") {
    result$status <- status
    result$notes <- reason
    result
  }
  if (is.null(fit$obj) || !length(fit$parameter_values)) {
    return(skip("The fitted objective and stored parameter values are required."))
  }
  if (!length(random)) {
    return(skip("No random effects to integrate.", "not_applicable"))
  }
  if (any(dat$is_proj)) return(skip("Use a historical fit without projections."))
  if (.obs_has_non_lognormal(dat)) return(skip("Only lognormal observations are supported."))
  if (length(dat$covariates)) return(skip("Measured covariate processes are not supported."))
  if (any(random %in% names(fit$parameter_map))) return(skip("Mapped random effects are not supported."))
  fixed <- fit$opt$par
  if (n <= length(fixed)) {
    return(skip(sprintf("Use n greater than the number of fixed parameters (%d).", length(fixed))))
  }
  par <- fit$obj$env$parList(par = fit$parameter_values)
  objective <- function(p) {
    dat$observed <- p$observed
    p$observed <- NULL
    nll_fun(p, dat)
  }
  obj <- RTMB::MakeADFun(objective, c(par, list(observed = dat$observed)),
    random = random, map = fit$parameter_map, silent = TRUE)
  mode <- obj$env$par
  if (!isTRUE(all.equal(mode[names(mode) != "observed"], fit$parameter_values)) ||
      !isTRUE(all.equal(obj$par[names(obj$par) != "observed"], fixed))) {
    cli::cli_abort("The reconstructed objective does not match the stored parameter order or estimates.")
  }
  simulate <- function() {
    draw <- nll_fun(par, dat, simulate = TRUE)
    draw$observed <- draw$log_obs[dat$is_observed]
    draw
  }
  scores <- .with_diagnostic_seed(seed, .laplace_scores(obj, simulate, n))
  result$failures <- scores$failures
  result$n_used <- n - nrow(scores$failures)
  result$status <- if (result$n_used == n) "ok" else "partial"
  notes <- character()
  if (!isTRUE(fit$is_converged)) notes <- c(notes, "Review fit convergence before interpreting this check.")
  if (.has_unpenalized_states(dat)) {
    notes <- c(notes, "Exploratory only. Simulations condition on unpenalized starting states integrated in the fit.")
  }
  active <- fit$diagnostics$active_bounds
  if (is.null(active)) active <- rep(FALSE, length(fixed))
  if (any(active)) notes <- c(notes, "Active parameter bounds limit interpretation of the bias estimates.")
  if (nrow(scores$failures)) {
    notes <- c(notes, "Some simulations failed. Inspect $failures for possible selection bias.")
  }
  use <- !seq_len(n) %in% scores$failures$replicate
  result$joint <- .laplace_test(scores$joint, use)
  result$marginal <- .laplace_test(scores$marginal, use)
  if (is.na(result$joint$p.value) || is.na(result$marginal$p.value)) {
    result$status <- if (is.na(result$marginal$p.value)) "unavailable" else "partial"
    notes <- c(notes, "Too few usable simulations or singular gradient covariance. Increase n and check identifiability.")
  } else if (result$joint$p.value < 0.05) {
    notes <- c(notes, "Investigate agreement between simulation and likelihood before interpreting the marginal test.")
  }
  se <- rep(NA_real_, length(fixed))
  if (isTRUE(fit$sdrep$pdHess) && isTRUE(all.equal(fit$sdrep$par.fixed, fixed))) {
    v <- diag(fit$sdrep$cov.fixed)
    if (length(v) == length(fixed)) se <- sqrt(ifelse(is.finite(v) & v > 0, v, NA_real_))
  }
  if (anyNA(se)) notes <- c(notes, "Some fitted standard errors are unavailable.")
  result$notes <- notes
  result$parameters <- data.frame(parameter = colnames(scores$joint), estimate = fixed,
    bias = result$marginal$bias, se = se, bias_over_se = result$marginal$bias / se,
    at_bound = active, row.names = NULL)
  result
}

.laplace_scores <- function(obj, simulate, n) {
  mode <- obj$env$par
  random <- obj$env$lrandom()
  obs <- names(mode) == "observed"
  fixed <- !random & !obs
  blocks <- split(which(random | obs), names(mode)[random | obs])
  labels <- names(mode)[fixed]
  repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  index <- stats::ave(seq_along(labels), labels, FUN = seq_along)
  labels[repeated] <- sprintf("%s[%d]", labels[repeated], index[repeated])
  joint <- marginal <- matrix(NA_real_, n, length(labels), dimnames = list(NULL, labels))
  failed <- character(n)
  for (i in seq_len(n)) {
    error <- tryCatch({
      sim <- simulate()
      x <- mode
      for (name in names(blocks)) {
        if (length(sim[[name]]) != length(blocks[[name]])) {
          cli::cli_abort("Simulated block {.val {name}} has the wrong length.")
        }
        x[blocks[[name]]] <- sim[[name]]
      }
      if (any(!is.finite(x))) cli::cli_abort("Non-finite simulated observations or states.")
      # Reset the inner optimizer for each data set, starting at the drawn states.
      obj$env$last.par.best <- x
      obj$env$value.best <- Inf
      gj <- obj$env$f(x, order = 1)[fixed]
      gm <- obj$gr(x[!random])[!obs[!random]]
      if (any(!is.finite(gj))) cli::cli_abort("Non-finite joint gradient.")
      if (any(!is.finite(gm))) cli::cli_abort("Non-finite marginal gradient.")
      joint[i, ] <- gj
      marginal[i, ] <- gm
      NULL
    }, error = conditionMessage)
    if (!is.null(error)) failed[i] <- error
  }
  bad <- which(nzchar(failed))
  list(joint = joint, marginal = marginal,
    failures = data.frame(replicate = bad, reason = failed[bad]))
}

.laplace_test <- function(scores, use) {
  x <- scores[use, , drop = FALSE]
  p <- ncol(x)
  bias <- rep(NA_real_, p)
  p_value <- NA_real_
  if (nrow(x) > p) {
    mu <- colMeans(x)
    bias <- tryCatch(-drop(solve(stats::cov(x), mu)), error = function(e) bias)
    if (all(is.finite(bias))) {
      p_value <- stats::pchisq(-nrow(x) * sum(mu * bias), df = p, lower.tail = FALSE)
    }
  }
  list(p.value = p_value, bias = bias, scores = scores)
}

#' @rdname check_laplace
#' @param x A result from `check_laplace()`.
#' @export
print.tam_laplace_check <- function(x, ...) {
  cat("Laplace approximation check\n")
  if (!is.null(x$parameters)) {
    cat(sprintf("%d of %d usable simulations (seed %d)\n", x$n_used, x$n, x$seed))
    cat("Joint p-value     ", format.pval(x$joint$p.value, digits = 3), "\n")
    cat("Marginal p-value  ", format.pval(x$marginal$p.value, digits = 3), "\n")
    tab <- x$parameters
    print(tab[order(-abs(tab$bias_over_se)), ], row.names = FALSE, digits = 3)
  }
  for (note in x$notes) cli::cli_inform("{note}")
  invisible(x)
}

#' @rdname check_laplace
#' @export
print.tam_laplace_checks <- function(x, ...) {
  for (name in names(x)) {
    cli::cli_h1("{name}")
    print(x[[name]], ...)
  }
  invisible(x)
}
