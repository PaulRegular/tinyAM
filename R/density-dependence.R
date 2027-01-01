#' Relate catchability or natural mortality to population density
#'
#' Use `N` or `B` for abundance or biomass at the focal age. Use `N_total`
#' (or `abundance`) or `B_total` (or `biomass`) for totals across modeled
#' ages. Biomass uses stock weights. For a terminal plus group, age-specific
#' quantities include all fish in the group and totals include the group once.
#'
#' In `M_settings$mu_form`, use any of these quantities on January 1. A
#' positive annual covariate per unit of stock biomass can also be used,
#' as in `density_dependent(capelin / biomass)`. Register the numerator in
#' `covariate_settings` with `process_scale = "log"`.
#' Each effect has one signed coefficient \eqn{b_M} shared across ages.
#' The default power response adds \eqn{b_M \log X} to log mean mortality.
#' Doubling the predictor \eqn{X} multiplies mortality by \eqn{2^{b_M}},
#' holding other terms fixed. Keep units consistent when supplying baseline mortality.
#' Feedback starts in year one when the January predictor is available.
#' With exponential initialization, focal-age effects apply as each age is
#' initialized, but whole-stock totals and ratios start in year two.
#' If the initial split plus group has unequal stock weights, biomass terms
#' and ratios also start in year two because the initial shares depend on M.
#' These exceptions apply separately to each term. The start of random M
#' deviations is controlled independently by `M_settings$first_dev_year`.
#' When an M process is active,
#' `N` and `B` require separate mortality states for the ages in that process.
#'
#' `r lifecycle::badge("experimental")` Use `type = "saturating"` in the
#' mortality formula for a bounded response. Each term adds
#' \eqn{b_M X/(H_M + X)} to log mean mortality. For a ratio, \eqn{X} is
#' the entire ratio. The midpoint \eqn{H_M} is in the predictor's units.
#' At that midpoint the term multiplies baseline mortality by \eqn{\exp(b_M/2)}.
#' With biomass as the predictor, a negative coefficient gives higher mortality
#' at lower biomass. The multiplier approaches one as biomass falls to zero
#' and \eqn{\exp(b_M)} at high biomass. A supplied baseline is the level
#' before applying the multiplier. To estimate an intercept, set
#' `M_settings$mu_supplied = NULL`.
#'
#' The midpoint is unidentified at zero effect. Fix it for sensitivity
#' analyses when observations cover a limited range of predictor values.
#' A mortality response alone cannot establish a population recovery threshold.
#'
#' In `index_settings$q_form`, all four predictors use stock quantities at
#' the observation's sampling date. For a total, all ages are advanced to that
#' date before summing. `density_dependent(N)` is equivalent to
#' [q_power(N)][q_power], which estimates a positive index exponent.
#' The other predictors add a signed slope times their log to log catchability.
#' The index prediction still uses abundance at the observed age and its
#' effective catchability. These terms require the log q link.
#' Use one density term per survey observation. Surveys support only the
#' power response.
#'
#' @param x Model quantity described above, or a positive covariate divided by
#'   `B_total` or `biomass` in the natural mortality formula.
#' @param by Optional grouping column in the survey catchability formula.
#'   Missing labels leave the corresponding rows without a density effect.
#' @param type One of `"power"` (default) or `"saturating"` (experimental,
#'   natural mortality only).
#' @param x50 Midpoint of a saturating response. Supply one positive number
#'   to fix it or `NULL` to estimate it. Omit this argument for power terms.
#' @return A formula marker for [prepare_tam()] and [fit_tam()].
#' @examples
#' ~ q_block + density_dependent(N)
#' ~ q_block + density_dependent(abundance)
#' ~ 0 + density_dependent(N)  # mortality with a supplied baseline
#' ~ 1 + density_dependent(capelin / biomass)
#' ~ 0 + density_dependent(biomass, type = "saturating", x50 = 50000)
#' ~ 1 + density_dependent(capelin / biomass, type = "saturating")
#' @export
density_dependent <- function(x, by = NULL, type = "power", x50 = NULL) {
  cli::cli_abort("Use density_dependent() inside index_settings$q_form or M_settings$mu_form.")
}

#' Abundance-dependent catchability
#'
#' Use `q_power(N)` in `index_settings$q_form` to allow catchability to change
#' with abundance. Ordinary formula terms specify baseline catchability.
#' [density_dependent(N)][density_dependent] gives the same index model,
#' including when a grouping column is supplied via `by`.
#' `N` inside this marker is the model's abundance at survey time,
#' \eqn{D_i=N_{a_i,y_i}\exp(-\tau_i Z_{a_i,y_i})}, where \eqn{\tau_i}
#' is the fraction of the year elapsed at sampling. It is not an observation
#' column or the observed index.
#'
#' @details With baseline
#' \eqn{\log q_{0,i}=\mathbf X_{q,i}^{\mathsf T}\boldsymbol\beta_q+h_{q,i}}
#' (including other q effects),
#' \deqn{\log q_i=\log q_{0,i}+(p_i-1)\log D_i,\qquad
#' \widetilde I_i=q_{0,i}D_i^{p_i}.}
#' The selected [observation family][observation_families] describes variation
#' around \eqn{\widetilde I_i}; the default lognormal uses it as the median
#' of positive observations. The exponent is positive,
#' \eqn{p_i=\exp(\gamma_i)}; it starts at one.
#' At one, the index is proportional to abundance and q is constant;
#' above one q increases with abundance,
#' and below one q increases as abundance declines.
#' Abundance is not automatically centered or rescaled;
#' baseline q therefore depends on its units and on the exponent.
#'
#' One additive power term per observation is supported, with the log q link
#' only. Disjoint [for_survey()] scopes can each contain a power term. It can be
#' combined with ordinary q terms and existing catchability curves and Gaussian
#' effects. Its coefficients are fixed effects, with no additional process SD.
#' Do not place it in interactions or numeric transformations.
#'
#' Without `by`, one exponent is shared across all index observations. With
#' `by`, labels define separate exponents, even when labels are numeric. Missing
#' labels mean no adjustment (p = 1); these observations remain in the likelihood.
#' Use a separate grouping column to apply powers to selected survey ages.
#' Groups need observations included in the likelihood. Limited abundance variation and
#' flexible q effects can make exponents weakly identified; inspect uncertainty.
#'
#' Projections and simulations use their own current abundance, not terminal
#' effective q. [tidy_obs_pred()] reports effective `q`, `q_base` and `q_power`;
#' [tidy_par()] reports the exponent with log-scale SEs. For fixed-effect
#' coefficient tables, baseline q units depend on p; effective q retains the
#' index-unit/population-unit ratio.
#' Compare `q_base` with a source baseline-q table; baseline q alone is not an
#' effective-q reference when p differs from one.
#'
#' @param x Exactly `N`, the model's abundance adjusted to survey time.
#' @param by Optional index-table grouping column. Missing labels fix p to one.
#' @return A formula marker; direct calls raise an error.
#' @examples
#' ~ q_key + q_power(N, by = q_key)
#' ~ survey + q_power(N)
#' # Set q_power_group to NA for survey ages without an estimated power:
#' ~ q_key + q_power(N, by = q_power_group)
#' @seealso [prepare_tam()], [formula_effects], [catchability_curves]
#' @export
q_power <- function(x, by = NULL) {
  cli::cli_abort("q_power() is a formula marker; use q_power(N) in index_settings$q_form with q_link = 'log'.")
}

.contains_q_power <- function(x) {
  .formula_has_call(x, "q_power")
}

.make_q_power <- function(spec, data, marker = "q_power()") {
  group <- if (is.null(spec$by)) rep("all", nrow(data)) else data[[spec$by]]
  if (!is.atomic(group) || !is.null(dim(group)) ||
      (is.numeric(group) && any(!is.finite(group[!is.na(group)])))) {
    cli::cli_abort("{marker} by must contain categorical labels or missing values.")
  }
  group <- as.character(group)
  if (any(!is.na(group) & !nzchar(trimws(group)))) cli::cli_abort("{marker} group labels must be nonempty or NA.")
  levels <- .formula_groups(group, data)
  index <- match(group, levels, nomatch = 0L)
  active <- .q_observation_support(data)
  if ("is_proj" %in% names(data)) active <- active & !data$is_proj
  absent <- setdiff(levels, group[active])
  if (length(absent)) {
    cli::cli_abort("{marker} groups need fitted positive observations or sampled zeros from a delta or Tweedie family: {paste(absent, collapse = ', ')}.")
  }
  list(by = spec$by, levels = levels, index = index)
}

.q_power_values <- function(par, dat) {
  "[<-" <- RTMB::ADoverload("[<-")
  index <- dat$q_power$index
  values <- rep(1, length(index))
  active <- index > 0L
  if (any(active)) values[active] <- exp(par$log_q_power[index[active]])
  values
}

.q_power_starts <- function(values, before, after) {
  if (is.null(after$q_power)) return(NULL)
  old <- before$obs$index; new <- after$obs$index
  key <- function(d) paste(d$survey, d$year, d$age, sep = ":")
  rows <- match(key(new), key(old))
  shared <- !is.na(rows)
  # Zero indices need an explicit sentinel: indexing a vector with zero drops rows.
  previous <- c(NA_character_, before$q_power$levels)[before$q_power$index[rows[shared]] + 1L]
  current <- c(NA_character_, after$q_power$levels)[after$q_power$index[shared] + 1L]
  retained <- names(values)[vapply(names(values), function(g) {
    any(current == g, na.rm = TRUE) &&
      identical(!is.na(previous) & previous == g, !is.na(current) & current == g)
  }, logical(1))]
  values[retained]
}

.q_power_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  spec <- fit$dat$q_power
  if (is.null(spec)) return(out)
  d <- fit$dat$obs$index
  active <- fit$dat$is_observed[fit$dat$obs_map$type == "index"]
  ii <- fit$dat$obs_map$type == "index"
  abundance <- fit$rep$log_pred[ii] - fit$rep$log_q_obs
  for (i in seq_along(spec$levels)) {
    x <- abundance[active & spec$index == i]
    if (length(x) && all(is.finite(x)) && diff(range(x)) < log(1.1)) {
      out <- rbind(out, data.frame(issue = "q_power_support", detail = paste0(
        "Sampled abundance spans less than 10% in power group ", spec$levels[i],
        "; its exponent may be difficult to distinguish from baseline catchability.")))
    }
  }
  out
}
