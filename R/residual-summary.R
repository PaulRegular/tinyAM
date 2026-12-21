#' Check how observation diagnostics vary across conditional draws
#'
#' Calculate each statistic separately for every selected state. Retain the
#' median and central range across draws by fishery or survey, for each age
#' and for all ages together. The single residual draw in [vis_tam()] is
#' unchanged. The dashboard shows these summaries on an Across draws tab.
#'
#' @param fit The original historical model supplied to [sample_tam()].
#' @param draws Conditional Gaussian or Stan samples from that model.
#' @param n Maximum number of retained states to use, at least two. The
#'   default (`NULL`) uses all draws. Smaller values select evenly spaced
#'   states in iteration order within chains. For non-lognormal observations
#'   or random observation SDs the model is evaluated once per selected state.
#' @param interval Proportion of the draws in the central range.
#' @param residual_seed Seed for randomizing sampled zeros independently
#'   for each state. The caller's random-number stream is preserved.
#' @details
#' The mean, sample standard deviation and percentage outside minus two to
#' plus two use all eligible quantile residuals in the group. Lag-one
#' correlation uses pairs from consecutive years at the same age. The pooled
#' correlation combines all such pairs within the series. It requires at
#' least three pairs and variation in both years. Missing observations and
#' structural zeros are excluded. Gaps never create new pairs.
#'
#' Use these summaries to check whether a pattern persists across states.
#' The range describes variation conditional on the data and fitted fixed
#' parameters. It is not a confidence interval or a goodness-of-fit test.
#' Review Stan diagnostics before interpreting results.
#' @return A copy of `draws` with a `residual_summary` table. `age = NA`
#'   denotes all ages. `statistic` is `mean`, `sd`, `tail` (percent) or
#'   `lag1`. `est`, `lwr` and `upr` summarize the finite values. `n` is
#'   the number of observations or pairs and `n_draws` is the number of
#'   states evaluated. Undefined statistics have missing estimates.
#' @examples
#' \dontrun{
#' fit <- fit_tam(cod_obs, years = 1983:2025, ages = 2:14, silent = TRUE)
#' gaussian <- sample_tam(fit, method = "mle-mvn")
#' gaussian <- add_residual_summary(fit, gaussian)
#' subset(gaussian$residual_summary, is.na(age))
#' vis_tam(fit, gaussian)
#' }
#' @seealso [residuals.tam_fit()], [plot_residual_summary()]
#' @export
add_residual_summary <- function(fit, draws, n = NULL, interval = .95, residual_seed = 123456L) {
  .require_tam_fit(fit, "fit")
  .validate_sample_fit(fit, draws)
  .validate_interval(interval)
  seed <- .observation_residual_seed(residual_seed)
  states <- .sample_states(draws)
  available <- prod(dim(states)[1:2])
  if (is.null(n)) n <- available
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 2 || n != floor(n)) {
    cli::cli_abort("{.arg n} must be an integer of at least two.")
  }
  n <- min(available, n)
  keep <- floor((seq_len(n) - .5) * available / n) + 1L
  residuals <- .retained_quantiles(fit, draws, states, keep, seed)
  map <- fit$dat$obs_map
  groups <- list()
  for (type in c("catch", "index")) {
    rows <- which(map$type == type & map$is_observed)
    if (!length(rows)) next
    ids <- .observation_series(map, type)
    for (i in split(rows, ids[rows], drop = TRUE)) {
      ages <- sort(unique(map$age[i]))
      for (age in c(NA, ages)) {
        j <- if (is.na(age)) i else i[map$age[i] == age]
        stats <- .residual_statistics(residuals[j, , drop = FALSE], map[j, ], interval)
        groups[[length(groups) + 1L]] <- data.frame(type = type,
          fleet = if (type == "catch" && fit$dat$has_fleet) as.character(map$fleet[i[1L]]) else NA_character_,
          survey = if (type == "index") as.character(map$survey[i[1L]]) else NA_character_,
          age = age, stats, interval = interval, n_draws = n, method = draws$method,
          residual_seed = seed)
      }
    }
  }
  if (!length(groups)) cli::cli_abort("No observed catches or survey indices to summarize.")
  draws$residual_summary <- do.call(rbind, groups)
  draws
}

# For fixed lognormal SDs, the retained predictions already determine the
# residuals. Other distributions need the full observation report per state.
.retained_quantiles <- function(fit, draws, states, keep, seed) {
  dat <- fit$dat
  map <- dat$obs_map
  if (!.obs_has_non_lognormal(dat) && !length(dat$sd_catch_terms) && !length(dat$sd_index_terms)) {
    r <- matrix(NA_real_, nrow(map), length(keep))
    for (type in c("catch", "index")) {
      rows <- which(map$type == type)
      if (!length(rows)) next
      p <- draws$predictions[[type]]
      dim(p) <- c(prod(dim(p)[1:2]), length(rows))
      j <- rows[map$is_observed[rows]]
      r[j, ] <- (dat$log_obs[j] - log(t(p[keep, map$is_observed[rows], drop = FALSE]))) / fit$rep$sd_obs[j]
    }
    if (all(is.finite(r[map$is_observed, ]))) return(r)
  }

  dim(states) <- c(prod(dim(states)[1:2]), dim(states)[3L])
  zeros <- sum(map$is_observed & .is_zero_family(map$family) & dat$obs_values == 0)
  .with_diagnostic_seed(seed, vapply(keep, function(i) {
    d <- .state_observation_quantiles(fit, states[i, ], seed, stats::runif(zeros))
    r <- numeric(nrow(map))
    for (type in names(d)) r[map$type == type] <- d[[type]]$quantile_res
    r
  }, numeric(nrow(map))))
}

.residual_statistics <- function(r, keys, interval) {
  next_year <- match(paste(keys$age, keys$year + 1L), paste(keys$age, keys$year))
  i <- which(!is.na(next_year))
  lag1 <- rep(NA_real_, ncol(r))
  if (length(i) >= 3L) {
    center <- function(x) sweep(x, 2L, colMeans(x))
    a <- center(r[i, , drop = FALSE])
    b <- center(r[next_year[i], , drop = FALSE])
    lag1 <- colSums(a * b) / sqrt(colSums(a^2) * colSums(b^2))
  }
  values <- list(mean = colMeans(r), sd = apply(r, 2L, stats::sd),
    tail = 100 * colMeans(abs(r) > 2), lag1 = lag1)
  probs <- c(.5, (1 - interval) / 2, (1 + interval) / 2)
  q <- vapply(values, function(x) stats::quantile(x[is.finite(x)], probs,
    names = FALSE), numeric(3L))
  data.frame(statistic = names(values), est = q[1L, ], lwr = q[2L, ], upr = q[3L, ],
    n = c(rep(nrow(r), 3L), length(i)), row.names = NULL)
}
