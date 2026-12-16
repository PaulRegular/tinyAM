
#' Cut integer sequences into labeled blocks (ages or years)
#'
#' @description
#' `cut_int()` turns an integer vector into labeled
#' blocks using an increasing vector of break points.
#'
#' Labels are of the form `"start-end"` for multi-year/age blocks and
#' `"k"` for single blocks. The last label always ends at `max(x)`
#' (e.g. `"2003-2025"` or `"14"`).
#'
#' Convenience wrappers [cut_ages()] and [cut_years()] call `cut_int()`
#' with argument names that read naturally for common assessment inputs.
#'
#' @details
#' Breaks normally mark the first value in each block. The final break must
#' equal `max(x)`. If the gap between the last two breaks exceeds one, the final
#' break closes the preceding block rather than starting a singleton. For
#' example, `c(2, 5, 8)` gives `2-4` and `5-8`, whereas `c(2, 5, 7, 8)` gives
#' `2-4`, `5-6`, `7`, and `8`. This convention also defines M age blocks.
#'
#' **Input requirements (enforced):**
#'
#' - `x`, `ages`, `years` are numeric, integer-valued, and non-`NA`.
#' - `breaks` is numeric, increasing, and non-`NA`.
#' - `min(x) == breaks[1]` and `max(x) == tail(breaks, 1)`.
#'
#' @param x,ages,years Integer vector to be grouped.
#' @param breaks Integer vector of group starts (strictly increasing).
#'   Must start at `min(x)` and end at `max(x)`.
#' @param ordered Logical; should the returned factor be ordered?
#'   Default is `FALSE`.
#'
#' @return
#' A factor with the same length as `x`, whose levels enumerate
#' the blocks in increasing order.
#'
#' @examples
#' # Ages: single-year blocks
#' cut_ages(2:14, 2:14)
#'
#' # Ages: a wide block then singletons
#' cut_ages(2:14, c(2, 10, 11:14))
#'
#' # Ages: even-width blocks, last block closes at max age
#' cut_ages(2:14, seq(2, 14, by = 2))
#'
#' # Years: management-era blocks
#' cut_years(1983:2025, c(1983, 1992, 1997, 2003, 2025))
#'
#' # Direct use with ordered = TRUE (if useful for contrasts)
#' cut_int(2:10, c(2, 5, 8, 10), ordered = TRUE)
#'
#' @seealso
#' [base::findInterval()], [stats::model.matrix()]
#'
#' @importFrom utils tail
#'
#' @export
#' @rdname cut_int
cut_int <- function(x, breaks, ordered = FALSE) {
  nm <- deparse1(substitute(x))

  if (!is.numeric(x) || !is.numeric(breaks)) {
    cli::cli_abort("{.arg x} and {.arg breaks} must be numeric.")
  }
  if (anyNA(x)) {
    cli::cli_abort("{.arg {nm}} must be non-NA.")
  }
  if (any(x %% 1 != 0)) {
    cli::cli_abort("{.arg {nm}} must be integer-valued.")
  }
  if (anyNA(breaks) || any(diff(breaks) <= 0)) {
    cli::cli_abort("{.arg breaks} must be strictly increasing and non-NA.")
  }
  if (min(x) != breaks[1]) {
    cli::cli_abort(sprintf("The first break must equal min(%s).", nm))
  }
  if (max(x) != utils::tail(breaks, 1)) {
    cli::cli_abort(sprintf("The last break must equal max(%s).", nm))
  }

  k <- length(breaks)
  open_end <- k >= 2L && (breaks[k] - breaks[k - 1L] > 1L)
  starts <- if (open_end) breaks[-k] else breaks
  ends <- c(starts[-1L] - 1L, max(breaks))
  labs <- ifelse(starts == ends, starts, paste0(starts, "-", ends))
  idx <- findInterval(x, starts)

  out <- factor(labs[idx], levels = labs, ordered = ordered)
  names(out) <- x
  out
}

##' @export
##' @rdname cut_int
cut_ages <- function(ages, breaks) cut_int(ages, breaks, ordered = FALSE)

##' @export
##' @rdname cut_int
cut_years <- function(years, breaks) cut_int(years, breaks, ordered = FALSE)


#' Split cut labels into start/end columns
#'
#' @description
#' Helper for parsing labels produced by [cut_int()], which are either
#' `"start-end"` for multi-width blocks or `"k"` for singletons.
#'
#' @param x A character or factor vector of labels (e.g., from `cut_int()`).
#'
#' @return
#' A data frame with two **character** columns:
#' - `start`: the block start
#' - `end`: the block end
#'
#' @details
#' This function does no validation beyond splitting on `"-"`. Inputs not
#' produced by [cut_int()] may yield unexpected results.
#'
#' @examples
#' cuts <- cut_int(2:10, c(2, 5, 8, 10))
#' .split_cuts(cuts)
#'
#' singletons <- cut_int(2:10, 2:10)
#' .split_cuts(singletons)
#'
#' mix <- cut_int(2:10, c(2:5, 10))
#' .split_cuts(mix)
#'
#' @seealso [cut_int()]
#' @keywords internal
#' @noRd
.split_cuts <- function(x) {
  m <- do.call(rbind, strsplit(as.character(x), "-"))
  if (ncol(m) == 1) m <- cbind(m, m)
  colnames(m) <- c("start", "end")
  as.data.frame(m)
}


#' Append projection rows across core obs tables (internal)
#'
#' @description
#' Internal utility to append `n_proj` years to each of `catch`, `index`,
#' `weight`, and `maturity`.
#'
#' - For `weight` and `maturity`: `obs` in projection years are the
#'   mean over the last `n_mean` terminal years by `age`.
#' - For `catch` and `index`: `obs` in projection years are set to `NA`.
#' - All other columns are copied from the terminal year (by `age`).
#' - Adds a logical `is_proj` column (`FALSE` for historical rows; `TRUE` for projections).
#'
#' @param obs Named list with data.frames `catch`, `index`, `weight`, `maturity`.
#' @param n_proj Integer number of projection years to append (>=1).
#' @param n_mean Integer number of terminal years to average for `weight`/`maturity` (>=1).
#' @return Same `obs` structure with appended projection rows and `is_proj`.
#' @keywords internal
#'
#' @importFrom stats aggregate
#'
#' @noRd
.add_proj_rows <- function(obs, n_proj = 3, n_mean = 3) {
  max_year <- max(unlist(lapply(obs[c("catch", "index", "weight", "maturity")], `[[`, "year")))
  .add_one <- function(x, nm) {
    if (!nrow(x)) {
      x$is_proj <- logical()
      return(x)
    }
    proj_years <- seq.int(max_year + 1L, max_year + n_proj)
    mean_years <- seq.int(max_year - n_mean + 1L, max_year)
    template <- x[x$year == max(x$year), , drop = FALSE]
    if (nm %in% c("weight", "maturity")) {
      keys <- c("age", if (nm == "weight" && "type" %in% names(x)) "type",
        if (nm == "weight" && "fleet" %in% names(x)) "fleet")
      # aggregate() drops NA groups; stock and shared catch weights use NA fleet.
      x_mean <- x[x$year %in% mean_years, , drop = FALSE]
      if ("fleet" %in% keys) x_mean$fleet <- ifelse(is.na(x_mean$fleet), "<shared>", as.character(x_mean$fleet))
      mean_obs <- stats::aggregate(x_mean["obs"], x_mean[keys], FUN = mean)
      key <- function(d) do.call(paste, c(lapply(d[keys], function(z) ifelse(is.na(z), "<shared>", as.character(z))), sep = "\r"))
      template$obs <- mean_obs$obs[match(key(template), key(mean_obs))]
    } else if (nm != "pop_covariates") {
      template$obs <- NA_real_
    }
    proj_rows <- do.call(rbind, lapply(proj_years, function(year) {
      rows <- template
      rows$year <- year
      rows
    }))
    proj_rows$is_proj <- TRUE
    x$is_proj <- FALSE
    x_with_proj <- rbind(x, proj_rows)
    for (column in names(x)[vapply(x, is.factor, logical(1))]) {
      attr(x_with_proj[[column]], "contrasts") <- attr(x[[column]], "contrasts")
    }
    x_with_proj[order(x_with_proj$age, x_with_proj$year), ]
  }
  obs_with_proj <- lapply(names(obs), function(nm) .add_one(obs[[nm]], nm))
  attributes(obs_with_proj) <- attributes(obs)
  obs_with_proj$catch$obs[obs_with_proj$catch$is_proj] <- NA
  obs_with_proj$index$obs[obs_with_proj$index$is_proj] <- NA
  obs_with_proj
}


#' Aggregate data for plus group (internal)
#'
#' @description
#' This internal helper aggregates observations for ages greater than or equal to
#' a specified terminal (`plus_age`) into a single plus group. The `"obs"` column is
#' summed for `catch` and `index` data. Weight and maturity tables retain all
#' ages for abundance-based aggregation inside [nll_fun()]. Other catch/index
#' columns retain their values from the plus age or first available older age.
#' Native delta and Tweedie observations require a complete sampled bin.
#'
#' @param obs Named list with data.frames `catch`, `index`, `weight`, `maturity`.
#' @param plus_age Integer specifying the terminal age to be modeled.
#'   All ages greater than or equal to this value are combined into a plus group.
#' @param families Normalized observation families by catch fleet or survey.
#' @return A list with the same structure as `obs`, with catch/index observations
#'   aggregated into the specified plus group and biological tables unchanged.
#' @keywords internal
#'
#' @noRd
.plus_fun <- function(obs, plus_age, families = NULL) {
  .aggregate_one <- function(df, type, groups) {
    plus_df <- df[df$age >= plus_age, , drop = FALSE]
    if (!nrow(plus_df)) return(df)

    # Infer the input resolution across the supplied series once, including
    # years outside the fitting window. An already pooled series may retain NA
    # placeholders for every older age.
    zero_families <- names(Filter(function(spec) .is_zero_family(spec$name), families[[type]]))
    series <- .observation_series(plus_df, type)
    native_zero <- unique(series[series %in% zero_families & plus_df$age > plus_age & !is.na(plus_df$obs)])
    values <- plus_df["obs"]
    if (length(native_zero)) {
      keys <- c(groups, "age")
      if (anyDuplicated(plus_df[series %in% native_zero, keys, drop = FALSE])) {
        cli::cli_abort("Native zero-capable {.val {type}} plus groups require one row per year, age and series.")
      }
      values$n_sampled <- as.integer(!is.na(plus_df$obs))
    }
    plus_group <- stats::aggregate(values, plus_df[groups], FUN = function(x) {
      if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
    })
    if (length(native_zero)) {
      n_ages <- max(obs$weight$age) - plus_age + 1L
      incomplete <- .observation_series(plus_group, type) %in% native_zero &
        plus_group$n_sampled != n_ages
      plus_group$obs[incomplete] <- NA_real_
      plus_group$n_sampled <- NULL
    }

    # Retain metadata at the plus age, or the first available older age.
    template <- plus_df[order(plus_df$age), , drop = FALSE]
    template <- template[!duplicated(template[groups]), , drop = FALSE]
    template$age <- plus_age
    plus_rows <- merge(template[, setdiff(names(template), "obs"), drop = FALSE],
                       plus_group, by = groups)
    df_out <- rbind(df[df$age < plus_age, , drop = FALSE], plus_rows[, names(df), drop = FALSE])
    for (column in names(df)[vapply(df, is.factor, logical(1))]) {
      attr(df_out[[column]], "contrasts") <- attr(df[[column]], "contrasts")
    }
    df_out[order(df_out$age, df_out$year), ]
  }

  obs$catch <- .aggregate_one(obs$catch, "catch", c("year", if ("fleet" %in% names(obs$catch)) "fleet"))
  obs$index <- .aggregate_one(obs$index, "index", c("year", "survey"))
  obs
}


.is_arima <- function(settings) settings$process %in% c("arima", "cor_arima")

.is_integrated <- function(settings) {
  settings$process %in% c("rw", "cor_rw") ||
    (.is_arima(settings) && settings$order[2L] == 1L)
}

.validate_process_order <- function(settings, component) {
  order <- settings$order
  label <- paste0(component, "_settings$order")
  if (!.is_arima(settings)) {
    if (!is.null(order)) cli::cli_abort("{label} applies only to ARIMA processes.")
    return(NULL)
  }
  if (!is.numeric(order) || !is.null(dim(order)) || length(order) != 3L ||
      any(!is.finite(order) | order < 0 | order > .Machine$integer.max | order != trunc(order)) ||
      !order[2L] %in% 0:1) {
    cli::cli_abort("{label} must be c(p, d, q) with non-negative integer orders and d = 0 or 1.")
  }
  as.integer(order)
}

# Count annual process observations after differencing. Shared ages or fleets
# cannot add a missing lag, nor can years appended for projections.
.check_arima_support <- function(settings, n, component) {
  if (!.is_arima(settings)) return(invisible(NULL))
  lags <- sum(settings$order[c(1L, 3L)])
  if (!lags && (component != "R" || .is_integrated(settings))) return(invisible(NULL))
  minimum <- lags + if (component == "R" && !is.null(settings$sd)) 1 else 2
  if (n < minimum) {
    unit <- if (.is_integrated(settings)) "annual differences" else "process years"
    cli::cli_abort(c(
      "{component}_settings$order requires at least {minimum} historical {unit}.",
      "i" = "Only {n} available. Reduce the order or extend the historical period."
    ))
  }
}

#' Build a self-contained data list for TAM
#'
#' @description
#' Prepares catch, survey, weight, and maturity data for the chosen model years
#' and ages. Checks input coverage, combines older ages into a plus group when
#' needed, and sets up mortality, catchability, and observation-error formulas.
#' Optional projection settings append future years. [fit_tam()] calls this
#' function automatically; call it directly to inspect a model specification.
#'
#' @details
#' **Settings lists**
#'
#' Supply only the entries you want to change. Omitted entries use the defaults
#' shown in Usage. [update()] keeps omitted entries from the original fit.
#' Formulas and vectors replace whole entries. Set optional formulas, offsets
#' or age selections to `NULL` to clear them. In N, F and M settings,
#' `sd_form = NULL` restores `~ 1`. In `catch_settings` and `index_settings`,
#' use `sd_form = ~ 1` explicitly. Required entries cannot be `NULL`.
#'
#' **ARIMA processes**
#'
#' With `process = "arima"` or `"cor_arima"`, supply `order = c(p, d, q)`.
#' The order applies to annual deviations from the model prediction.
#' Use `d = 0` for stationary deviations or `d = 1` for stationary annual
#' changes. The model uses the previous `p` values and the previous `q`
#' innovations. For example, `R_settings = list(process = "arima", mu_form = ~ 1,
#' order = c(2, 0, 0))` fits two recruitment lags around a constant log mean.
#' There is no automatic drift. With `d = 1`, the same starting levels and
#' mean restrictions apply as for a random walk.
#'
#' Choose the order before fitting. With at least one AR or MA lag, allow
#' at least `p + q + 2` historical process years (annual differences for
#' `d = 1`), one fewer with a fixed recruitment SD. This minimum does not
#' ensure precise estimates. Moving-average terms can increase computation
#' time and memory use, especially with many ages and years. Start with
#' short orders and check [check_tam()] for weakly identified terms.
#' See [tinyAM-model] for the equations.
#'
#' **Inputs and preparation**
#'
#' See [as_tam_data()] for table keys, units, fleet-specific catch weights and
#' covariate routing, and [cod_obs] for example data. Catch and survey zeros and
#' missing values are excluded from the lognormal observation likelihood;
#' complete predictions are still calculated. With a zero-capable
#' [observation family][observation_families],
#' native catch and survey observations are pooled into a terminal observation
#' only when every biological age in that bin has an observation.
#'
#' Biological ages above the modeled plus age are retained in `W_plus_input`,
#' `W_catch_plus_input` and `P_plus_input`. The population calculation derives
#' effective plus-group weights and maturity from their hidden abundances;
#' prepared terminal biological values are placeholders. Formula covariates
#' use the supplied modeled-age rows, avoiding circular mortality calculations.
#' The equations and spawning-time definition are in [tinyAM-model].
#'
#' **Formula designs**
#'
#' Ordinary formula terms create design matrices. Structured [formula_effects],
#' [mono()] curves and [smooth_formulas] also store unique effect states and
#' their grouping metadata. [make_par()] constructs the associated parameters.
#' Supplied M and observation SDs act as offsets; their mean/SD formulas omit
#' an intercept to avoid estimating another baseline. The settings below define
#' available terms, restrictions and data sources.
#'
#' **Projections**
#'
#' Set `proj_settings$n_proj` to append future years. To change a default,
#' supply rows marked `is_proj = TRUE` as described in [make_tam_data()].
#' Each supplied value replaces the default at its own year, age and series.
#' The model uses historical data to fit transformations and smooths.
#' For example, `~ scale(temperature)` uses the historical mean and SD
#' in all years. Use a separate column for transformations that require
#' other summaries of the historical data.
#'
#' Keep covariates in their original tables. Changing a predictor of
#' historical F does not change projected selectivity. Changing maturity
#' in the biological table can change projected spawning stock biomass.
#' See [tinyAM-model] for equations and [fit_hindcast()] for forecasts
#' based on historical data alone.
#'
#' @param data A list of tidy observation data.frames: `catch`, `index`,
#'   `weight`, and `maturity`. See **Details**.
#' @param years Consecutive historical model years (at least two).
#'   Inferred from observed data (non-projection) if `NULL`.
#' @param ages Consecutive model ages (at least two).
#'   Inferred from observed data (non-projection) if `NULL`. If the ages in
#'   the data extend beyond `max(ages)`, the `"obs"` column is summed for `catch`
#'   and `index` data within each year and fleet or survey. Older-age
#'   weight and maturity are retained for abundance-based aggregation inside
#'   [nll_fun()], preserving biomass and mature biomass in the plus group.
#' @param N_settings A list with elements:
#' - `process`: `"off"` gives deterministic cohort survival. With `"iid"` (default),
#'   departures from predicted log abundance are independent each year.
#'   Use `"rw"` to accumulate annual changes or `"ar1"` for departures that
#'   persist but tend to return to zero. Each age has its own trajectory.
#'   Use `"arima"` for other annual patterns. Use `"cor_iid"`, `"cor_rw"`,
#'   `"cor_ar1"` or `"cor_arima"` to correlate annual innovations
#'   across neighbouring ages. For example, `"cor_iid"` can describe a shock
#'   that affects several ages in one year. See [tinyAM-model].
#' - `order`: ARIMA order across years, shared by all destination ages.
#' - `init`: `"exp"` (default), `"free"`, `"latent"`, `"mono"` or `"capped"`, independently of
#'   `process`. All use first-year recruitment `log_r0` as the starting
#'   anchor. `"exp"` uses deterministic survivorship; `"free"` estimates fixed
#'   older-age `log_n0` states; `"latent"` integrates them without an initial
#'   density. `"mono"` constrains abundance to decline from r0; `"capped"`
#'   bounds each older age by r0 without imposing age ordering. See **Details**.
#' - `mu_form`: formula for proportional cohort gains/losses,
#'   default `NULL`. Covariates come from `pop_covariates` at the destination
#'   year and older age, after survivors are combined (including the plus group).
#'   Recruitment and initialization are unaffected. These effects do not
#'   identify immigration separately from mortality or observation changes.
#'   RW and integrated ARIMA residuals require independent temporal mean contrasts. Constant
#'   directions cancel and are rejected. See [tinyAM-model].
#'   Univariate `s()` terms can describe observed numeric predictors from
#'   `pop_covariates` with no process or stationary residuals. See [smooth_formulas].
#' - `sd_form`: ordinary formula for log annual innovation SD at older ages,
#'   default `~ 1`. Use `~ factor(age)` or a supplied age-sharing column in
#'   `data$pop_covariates`. Its design must be constant across years. Recruitment
#'   SD is controlled separately by `R_settings`; initial abundance has no
#'   separate SD. Random-effect SD terms are not enabled.
#' @param R_settings A list controlling recruitment separately from cohort survival:
#' - `process`: `"off"` for recruitment exactly following its mean formula,
#'   or `"rw"` (default), `"iid"`, `"ar1"` or `"arima"` for annual log-recruitment
#'   residuals. Boundary recruitment states are controlled by `init`.
#' - `order`: annual ARIMA order. Recruitment has one trajectory.
#' - `init`: `"free"` (default) estimates first-year recruitment and additional
#'   pre-parent-SSB boundary states as fixed parameters; `"latent"` integrates
#'   them without an initial density or separate SD. Independent of `process`,
#'   including `"off"`, and of older-age `N_settings$init`. Simulations condition
#'   on these states; joint uncertainty draws can vary them. See [recruitment_formulas].
#' - `mu_form`: one-sided formula for expected log recruitment. RW and
#'   integrated ARIMA allow `NULL`. Other processes require a formula, such
#'   as `~ 1` for a constant mean. Use [bh()] or [ricker()] for a median
#'   stock-recruit curve. Ordinary covariates come from `data$pop_covariates`
#'   at the youngest modeled age. Stock-recruit curves and [smooths][smooth_formulas]
#'   require no process or stationary residuals. See [recruitment_formulas].
#' - `sd`: positive fixed recruitment SD, or `NULL` to estimate it. This is
#'   an innovation SD for RW, AR1 and ARIMA and a marginal SD for IID. Must be `NULL`
#'   when process is off.
#' - `phi`: fixed AR1 correlation in `[0, 1)`, or `NULL` to estimate it.
#'   Must be `NULL` for other processes. Estimated correlations are positive.
#' @param F_settings A list with elements:
#' - `process`: `"off"` makes historical F equal its mean. Use `"iid"`,
#'   `"rw"` (default), `"ar1"` or `"arima"` for independent age trajectories of
#'   departures from mean log F. The corresponding `"cor_iid"`, `"cor_rw"`,
#'   `"cor_ar1"` and `"cor_arima"` processes correlate annual innovations across age
#'   states within each fleet. See [dprocess()] and [rprocess()].
#' - `order`: annual ARIMA order, shared across ages and fleets.
#' - `sd_form`: ordinary age-based formula for log annual innovation SD,
#'   default `~ 1`, evaluated on `data$catch`. Fleets can share an SD
#'   without sharing states.
#' - `age_breaks`: optional increasing integer interval boundaries for shared
#'   actual F. Intervals include their lower boundary and exclude their upper
#'   boundary; the final boundary must be `max(ages) + 1`. For ages `1:6`,
#'   `c(1, 2, 3, 4, 5, 7)` shares F at ages 5 and 6. Ages below the first
#'   boundary have exactly zero F in all years, with no F state or process
#'   density. Positive catch observations at those ages are rejected. `NULL`
#'   retains separate F states at every modeled age. All mean components and
#'   process SDs must agree within a shared block; refine blocks for age-varying
#'   means. Process correlation uses ordered blocks, not replicated fish ages.
#'   With fleet labels, supply a common vector or a named list covering all
#'   fleets; `NULL` entries retain separate states by age within that fleet.
#' - `cor_form`: categorical correlation groups constant within each fleet.
#'   Default `~ 1` shares correlations; `~ fleet` estimates separate values.
#'   For `"cor_ar1"` and `"cor_arima"`, `list(age = ~ fleet, year = ~ 1)`
#'   shares all temporal coefficients but estimates a separate age correlation
#'   per fleet. A single formula applies to both dimensions. Sharing parameters
#'   never correlates innovations between fleets. Unused groups are omitted.
#' - `mu_form`: an optional formula for mean-\eqn{F} (coefficients estimated as
#'   **log-scale** parameters `log_mu_f`), evaluated on `data$catch`. Use `~ 1`
#'   for one estimated mean level or `~ factor(age)` for age-specific means.
#'   Only random walks and integrated ARIMA allow `NULL`. For these processes,
#'   constant mean columns cancel from annual changes. The model drops them with a warning. Remaining
#'   columns must be identifiable from historical year-to-year differences.
#'   Ordinary F mean designs use historical support only; projection rows carry
#'   the terminal historical design by age. No future-year coefficients are fitted.
#'   With independent `"iid"` residuals, [iid()], [rw()] and [ar1()] can add random mean effects,
#'   e.g. `~ factor(age) + rw(year)`. Temporal mean terms must have disjoint
#'   support, for example one per fleet; overlapping temporal mean terms and
#'   structured means with temporal residual processes are not enabled.
#'   [mono()] and [logistic()] can instead describe a rising mean age curve
#'   with no residual process or with stationary residuals, e.g. `~ logistic(age)`.
#'   Ordinary terms supply baseline F. Realized F can depart from the rising mean.
#'   See [catchability_curves].
#'   [normal()] supplies a symmetric two-parameter dome and [double_logistic()]
#'   supplies WHAM's four-parameter dome.
#'   Catch covariates must be available even where observations are missing.
#'   They must agree across biological ages pooled into a modeled plus group.
#'   The catch response `obs` cannot enter an F formula. With fleet labels,
#'   each fleet has its own F states; total F is their sum for survival and Z.
#'   [for_fleet()] gives one fleet its own formula, e.g.
#'   `~ 0 + for_fleet("Trawl", ~ factor(year) + logistic(age)) +
#'   for_fleet("Gillnet", ~ factor(year) + factor(age))`. Ordinary terms outside
#'   scopes share their coefficients. Each inner formula includes an intercept
#'   unless removed explicitly; avoid redundant global and scoped baselines.
#'   [smooth_formulas] adds penalized `s()` and age-year `t2()` relationships.
#'   Smooth means support `"off"` and stationary residuals (including age correlation). These
#'   combinations are experimental and require mean/process separation checks.
#' - `mean_ages`: optional vector of ages to include in population weighted
#'   average F (`F_bar`) calculations. All ages used if absent.
#' @param M_settings A list with elements:
#' - `process`: `"off"` (default) uses only the supplied or estimated mean M.
#'   Use `"iid"`, `"rw"`, `"ar1"` or `"arima"` for departures from mean log M in each
#'   age block. Use `"cor_iid"`, `"cor_rw"`, `"cor_ar1"` or `"cor_arima"` to correlate annual
#'   innovations across neighbouring blocks. Supply at least two active blocks
#'   with `age_breaks` for these options.
#' - `order`: annual ARIMA order, shared across M age blocks.
#' - `sd_form`: ordinary age-based formula for log annual innovation SD, default `~ 1`.
#'   Evaluated on `data$pop_covariates` and required to be constant within each fitted M
#'   age block and across years. Use finer age_breaks for distinct state SDs.
#' - `mu_form`: optional formula for mean-\eqn{M} (applied on the log scale) built
#'   on `data$pop_covariates`, yielding coefficients `mu_m`. These enter the log-\eqn{M}
#'   surface directly and may therefore be positive or negative; they intentionally
#'   avoid a `log_` prefix to prevent automatic back-transformation when tidied.
#'   If provided together with `mu_supplied`, the intercept in `mu_form` is
#'   dropped (warning) so supplied levels act as fixed offsets.
#'   [iid()], [rw()] and [ar1()] support random mean effects with independent `"iid"` residuals
#'   or the residual process off. Use `~ 0 + rw(year)` to vary supplied M through
#'   time. All mean components must be constant within fitted M age blocks.
#'   Univariate `s()` terms can describe observed numeric population covariates
#'   with no process or stationary residuals, subject to these same age-block requirements;
#'   see [smooth_formulas].
#'   [density_dependent()] can link mean M to January 1 abundance or biomass
#'   at age (`N`, `B`) or across the stock (`N_total`, `B_total`).
#'   It can also use a positive annual covariate per unit of stock biomass
#'   (`covariate / biomass`). Use single-age blocks for age-specific density
#'   effects if M is stochastic.
#'   With AR1 residuals, one age-defined IID random slope is also supported,
#'   e.g. `~ 0 + capelin + iid(M_age_group, by = capelin)`. The grouping column
#'   must be constant across years at each age and the `by` column numeric.
#'   This experimental combination retains shared actual M within blocks;
#'   see [formula_effects] for the model and statistical cautions.
#' - `mu_supplied`: optional one-sided formula giving supplied (non-estimated)
#'   \eqn{M}, e.g. `~ I(0.2)` or a column reference such as
#'   `~ M_assumption` stored in the `data$pop_covariates` data.frame.
#' - `age_breaks`: optional integer break points used by [cut_ages()] to
#'   define `age_blocks` sharing absolute latent M states across ages.
#'   Existing specifications retain their original interpretation. Alternatively,
#'   end at `max(ages) + 1` to use explicit half-open intervals as for F:
#'   with ages `1:6`, `c(2, 5, 7)` makes blocks 2--4 and 5--6. Ages outside
#'   M process blocks retain their existing mean M; they are not set to zero.
#'   When a narrower set of `age_breaks` than modeled `ages` is provided,
#'   process states are only estimated for ages within the specified range; ages
#'   outside this range are fixed to their mean or assumed levels. By default,
#'   blocks use `cut_ages(ages[-1], unique(range(ages[-1])))`, usually one block
#'   excluding the youngest age; two older ages form separate singleton blocks.
#'   This restricts
#'   how M can trade off against recruitment; it does not guarantee identifiability.
#' - `first_dev_year`: one historical modeled year at which M process states
#'   begin. Defaults to the second year if `NULL`. Earlier M stays at its mean
#'   or supplied value; earlier years are not coupled to the first latent state.
#'   Ignored when the M process is off.
#' - `mean_ages`: optional vector of ages to include in population weighted
#'   average M (`M_bar`) calculations. All ages used if absent.
#' @param catch_settings A list with elements:
#' - `family`: [Observation family][observation_families] for all catch data or
#'   a named list by fleet. The default lognormal fits positive observations.
#'   The delta families are experimental.
#' - `sd_form`: formula for log dispersion. The [observation family][observation_families]
#'   determines whether dispersion is a log-SD, coefficient of variation,
#'   Prentice scale, or square root of Tweedie dispersion. Supported families allow ordinary terms, Gaussian
#'   [formula_effects] such as `~ iid(age)`, and penalized
#'   [smooths][smooth_formulas] such as `~ s(age, k = 5)`.
#' - `sd_supplied`: optional one-sided formula giving positive values on the
#'   family's dispersion scale. Supplied values act as offsets, with the
#'   intercept removed from `sd_form`.
#' - `cor_str`: correlation of log observation errors among modeled ages
#'   in each fleet and year. The default is `"independent"`. Use `"ar1"` for
#'   positive correlation that decays with age distance in every fleet, or a
#'   named vector such as `c(Gillnet = "ar1")` to select fleets. Unlisted fleets
#'   stay independent. A catch table without fleet labels has one series named
#'   `"Fishery"`.
#' @param index_settings A list with elements:
#' - `family`: [Observation family][observation_families] for all index data or
#'   a named list by survey. The delta families are experimental.
#' - `sd_form`, `sd_supplied`: as for catch. For example, for lognormal series
#'   `~ survey + s(age, k = 5, by = survey)` gives each survey its own age curve.
#' - `cor_str`: as for catch, with names taken from the `survey` column.
#'   Each selected survey or fleet estimates its own correlation from
#'   years with at least two observed ages. If there are no such years, the
#'   series is fitted with independent errors and a warning.
#' - `q_form`: formula for catchability, evaluated on the index table. Ordinary
#'   `~ q_block` allows any pattern across blocks; `~ mono(q_block)` is non-decreasing across ordered
#'   blocks. See [mono()] for independent non-decreasing curves by survey.
#'   Structured effects such as `~ survey + ar1(year, by = survey)` allow shared
#'   annual changes across ages. `~ survey + logistic(age, by = survey)` fits rising
#'   selectivity curves. `~ q_key + q_power(N, by = q_power_group)` allows
#'   abundance-dependent catchability using internally calculated abundance at
#'   survey time. Missing power-group labels mean p = 1, not missing observations.
#'   Powers require the log q link. See [q_power()] and [formula_effects].
#'   With the log q link, [density_dependent()] also accepts biomass at age,
#'   total abundance, and total biomass evaluated at the survey date.
#'   [normal()] and [double_logistic()] give dome-shaped selectivity that
#'   multiplies baseline q after its inverse link.
#'   Penalized `s()` and `t2(age, year)` terms instead modify the selected q-link
#'   predictor. See [smooth_formulas] for supported bases, grouping and penalties.
#'   [for_survey()] applies a formula to one named survey, e.g.
#'   `~ 0 + for_survey("RV", ~ logistic(age)) +
#'   for_survey("Sentinel", ~ q_block)`. Effects are built on each survey's
#'   own reporting ages, then contribute zero to the predictor elsewhere.
#' - `q_link`: `"log"` (default) allows any positive catchability; `"logit"`
#'   restricts catchability to between zero and one. Use the logit link only
#'   when the survey index has an absolute abundance scale and this restriction
#'   is scientifically appropriate. Relative indices or surveys affected by
#'   herding may need the log link. The same formula and optional [mono()]
#'   terms work with either link. With `"logit"`, coefficients and `dq` act
#'   on logit-q rather than log-q; covariate effects are no longer constant
#'   multipliers of q. This is a restriction, not a prior favouring a value
#'   near one. q can approach a boundary with large coefficients and SEs.
#' @param covariate_settings Named list of annual covariates measured with
#'   error. Each entry specifies a `process` ("iid", "rw", or "ar1") and
#'   optionally `process_scale` ("identity" or "log"), innovation `sd`,
#'   stationary `mean` (IID/AR1), or AR1 `phi`. Omitted parameters are
#'   estimated. Supply the annual value and its positive observation SD
#'   (e.g. `temp` and `temp_sd`) on their original scale in the same input
#'   table. Copies across ages or fleets must agree. Missing years have a
#'   process state and contribute no measurement. On the log scale, the
#'   observed log value has approximate measurement SD `temp_sd / temp`
#'   (the delta method). The exponentiated state is the conditional median
#'   measurement on its original scale. Reported measurement SDs are fixed.
#'   Add a bare name or `log(name)` (log-scale processes) to N, R, F or M
#'   mean formulas or survey catchability. Each formula estimates its own
#'   slope for the same trajectory. Unused series retain their process and
#'   measurement likelihood. See [density_dependent()] for mortality feedback
#'   from the fitted population.
#'   Registered covariate states extend through projection years under their
#'   process. They are not held at the last observed measurement.
#' @param proj_settings Set `proj_settings = NULL` (the default) to disable
#'   projections. A random walk or integrated ARIMA for N, F or M needs at least one historical
#'   increment to estimate its innovation SD before projection.
#'   To project, supply a list with the following entries.
#' - `n_proj`: required number of years to project (a non-negative integer).
#' - `n_mean`: number of recent historical years (default `3`) used to average each weight type and
#'   maturity by age. Catch/index observations in projection years are missing.
#'   By default, other fixed inputs use the last available table year.
#'   Supply rows with `is_proj = TRUE` to change individual values, including
#'   weights, maturity and timing. Use `FALSE` for historical rows in the
#'   same table. See [make_tam_data()]. Latent covariates follow their process.
#'   Future covariates leave each fleet's terminal selectivity unchanged. Numeric-year
#'   recruitment trends continue and annual-factor recruitment uses the terminal
#'   fitted coefficient; see [recruitment_formulas].
#' - `F_mult`: multiplier of terminal historical F (default `1`, status quo).
#'   Each year uses the terminal year as its reference.
#' - `catch`: target catch biomass for each future year. tinyAM scales terminal
#'   fishing mortality to meet the target. Use catch-number times mean-weight
#'   units (e.g. tonnes for thousand fish and kg).
#'   Use `catch = "observed"` in [fit_hindcast()] to condition on held-out
#'   removals. See [tinyAM-model] for the catch solver and feasibility safeguards.
#'
#' **Shared and fleet-specific controls**
#'
#' Choose either `F_mult` or `catch` for the whole projection. Supply
#' non-negative values. One number applies to all years. A numeric vector
#' gives one value per projection year, in order or named by calendar year.
#' These inputs set one multiplier for all fleets or a total catch target.
#'
#' If `catch$fleet` identifies fleets, you can set a different value for
#' each fleet. Supply a named list with one entry per fleet. Each entry
#' takes the same scalar or annual vector as above. You can also supply a
#' numeric matrix with projection years as row names and fleets as column
#' names. Include each fleet and year exactly once. A zero in a fleet
#' control closes that fleet for that year. A shared `catch = 0` closes
#' all fleets. A shared `F_mult = 0` retains the approximation `1e-12`.
#'
#' For example, `list(n_proj = 2, F_mult = list(Trawl = c(0, 0.8), Gillnet = 1))`
#' closes the trawl fishery for one year. It reopens at 80% of its terminal
#' F in the second year. Gillnet F stays at its terminal level in both years.
#' Each fleet keeps its age pattern. The age pattern of total F can change.
#' For fleet catch targets, the model solves for the multipliers together
#' because all fleets remove fish from the same population.
#'
#' @return
#' A named list `dat` containing:
#'
#' - `years`, `ages` — modeled ranges (years includes `proj_years`, if used)
#' - `is_proj` — logical vector identifying whether year is projected
#' - `proj_years` — integer vector of projection years, if used
#' - `obs` — per-type tables restricted to `years` x `ages` (including `proj_years`, if used)
#' - `spawn_time`, `spawn_time_plus` — timing matrices on modeled ages and,
#'   when retained, biological plus ages
#' - `W`, `W_catch`, `P` — stock weight, catch weight and proportion mature
#'   matrices (`year x age`). Optional `weight$type` distinguishes complete
#'   stock and catch weights; stock alone supplies both uses.
#' - `plus_ages`, `W_plus_input`, `P_plus_input` — retained biological ages and
#'   inputs, present only when biological data extend above `max(ages)`. The last
#'   retained age represents a hidden plus group. Effective modeled W/P and hidden
#'   abundance `N_plus` can then be inspected in the likelihood report (`fit$rep`).
#' - `obs_map` — stack of `obs$catch` and `obs$index` mapping variables
#' - `obs_values`, `log_obs`, `is_observed` - raw observations, log observations
#'   and a logical vector identifying the stochastic likelihood rows. Sampled
#'   Delta and Tweedie zeros have log value `-Inf`. `observed` contains the compact lognormal
#'   likelihood observations.
#' - design matrices: `sd_catch_modmat`, `sd_index_modmat`, `q_modmat`, and optionally `F_modmat`, `M_modmat`
#' - mean-level placeholders: `log_mu_f` and/or `mu_m` (or `log_mu_supplied_m`)
#' - process settings: `N_settings`, `R_settings`, `F_settings`, `M_settings`, `catch_settings`, `index_settings`
#' - `proj_settings` — projection settings with annual vectors for shared
#'   controls or year-by-fleet matrices for fleet controls
#' - `projection_inputs` — user-supplied future rows, grouped by table
#' - Active age and year correlation groups for F
#'
#' @example inst/examples/example_dat_default.R
#' @examples
#' names(dat)
#'
#' ## With projection settings
#' dat <- prepare_tam(
#'   cod_obs,
#'   N_settings = list(process = "iid", init = "exp"),
#'   F_settings = list(process = "rw", mu_form = NULL),
#'   M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
#'   catch_settings = list(sd_form = ~1),
#'   index_settings = list(sd_form = ~1, q_form = ~q_block),
#'   proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1)
#' )
#'
#' # Change maturity at one age in the first projection year.
#' # The second year still uses the recent mean.
#' x <- cod_obs
#' x$maturity$is_proj <- FALSE
#' future <- subset(x$maturity, year == 2025 & age == 4)
#' x$maturity <- rbind(x$maturity,
#'   transform(future, year = 2026, obs = 0.6, is_proj = TRUE))
#' dat <- prepare_tam(x, years = 1983:2025, ages = 2:14,
#'   proj_settings = list(n_proj = 2, n_mean = 3))
#' dat$P[c("2026", "2027"), "4"]
#'
#' @importFrom stats model.frame model.matrix
#'
#' @seealso [fit_tam()], [tinyAM-model], [stats::model.matrix()], [cut_ages()]
#' @eval .settings_usage("prepare_tam")
#' @export
prepare_tam <- function(
    data,
    years = NULL,
    ages = NULL,
    N_settings = list(process = "iid", init = "exp", mu_form = NULL, sd_form = ~1, order = NULL),
    R_settings = list(process = "rw", init = "free", mu_form = NULL, sd = NULL, phi = NULL, order = NULL),
    F_settings = list(process = "rw", mu_form = NULL, sd_form = ~1, age_breaks = NULL, cor_form = ~1, mean_ages = NULL, order = NULL),
    M_settings = list(
      process = "off", mu_form = NULL, mu_supplied = ~ I(0.2), sd_form = ~1,
      age_breaks = NULL, first_dev_year = NULL, mean_ages = NULL, order = NULL
    ),
    catch_settings = list(sd_form = ~1, sd_supplied = NULL, cor_str = "independent", family = lognormal()),
    index_settings = list(sd_form = ~1, sd_supplied = NULL, cor_str = "independent", family = lognormal(),
                          q_form = ~q_block, q_link = "log"),
    proj_settings = NULL,
    covariate_settings = list()
) {
  settings <- .complete_settings(mget(.settings_names))
  list2env(settings, envir = environment())
  check_tam_data(data, quiet = TRUE)
  obs <- .historical_inputs(data)
  dat <- mget(setdiff(names(formals(prepare_tam)), "data"))
  dat$obs <- obs
  dat$projection_inputs <- .projection_inputs(data)

  for (component in c("N", "R", "F", "M")) {
    setting <- paste0(component, "_settings")
    process <- dat[[setting]]$process
    choices <- .model_feature_choices[[paste0(component, "_process")]]
    if (!is.character(process) || length(process) != 1L || !process %in% choices) {
      cli::cli_abort("{setting}$process must be one of {.val {choices}}.")
    }
    dat[[setting]]["order"] <- list(.validate_process_order(dat[[setting]], component))
  }

  if (!.is_integrated(dat$F_settings) && is.null(dat$F_settings$mu_form)) {
    cli::cli_abort(c(
      "F_settings$mu_form is required for {.val {dat$F_settings$process}} F processes.",
      "i" = "Use {.code ~ 1} for an estimated common mean or {.code ~ factor(age)} for age-specific means."
    ))
  }

  for (nm in c("years", "ages")) {
    x <- get(nm)
    if (!is.null(x) && (!is.numeric(x) || !length(x) ||
                        any(!is.finite(x)) || any(x != trunc(x)))) {
      cli::cli_abort("{.arg {nm}} must be a nonempty vector of integer values.")
    }
  }

  ## Subset obs
  all_obs_years <- sort(unique(unlist(lapply(obs[c("catch", "index", "weight", "maturity")], `[[`, "year"))))
  all_obs_ages <- sort(unique(unlist(lapply(obs[c("catch", "index", "weight", "maturity")], `[[`, "age"))))
  dat$years <- if (is.null(years)) seq(min(all_obs_years), max(all_obs_years)) else as.integer(years)
  dat$ages <- if (is.null(ages)) seq(min(all_obs_ages), max(all_obs_ages)) else as.integer(ages)
  if (min(dat$years) < min(all_obs_years) ||
      max(dat$years) > max(all_obs_years)) {
    cli::cli_abort(c(
      "{.arg years} must fall within the years available in {.arg data}.",
      "x" = "Requested years: {min(dat$years)}-{max(dat$years)}.",
      "i" = "Available years: {min(all_obs_years)}-{max(all_obs_years)}.",
      "i" = "Use {.arg proj_settings} for years beyond the terminal data year."
    ))
  }
  if (min(dat$ages) < min(all_obs_ages) ||
      max(dat$ages) > max(all_obs_ages)) {
    cli::cli_abort(c(
      "{.arg ages} must fall within the ages available in {.arg data}.",
      "x" = "Requested ages: {min(dat$ages)}-{max(dat$ages)}.",
      "i" = "Available ages: {min(all_obs_ages)}-{max(all_obs_ages)}."
    ))
  }
  if (any(diff(dat$years) != 1L)) {
    cli::cli_abort("{.arg years} must be consecutive years.")
  }
  if (any(diff(dat$ages) != 1L)) {
    cli::cli_abort("{.arg ages} must be consecutive ages.")
  }
  series <- lapply(c("catch", "index"), function(type) unique(.observation_series(obs[[type]], type)))
  names(series) <- c("catch", "index")
  families <- lapply(names(series), function(type) {
    setting <- paste0(type, "_settings$family")
    .obs_families(dat[[paste0(type, "_settings")]]$family, series[[type]], setting)
  })
  names(families) <- names(series)
  if (max(all_obs_ages) > max(dat$ages)) {
    .check_f_plus_covariates(dat$obs, max(dat$ages), dat$F_settings, dat$years, names(covariate_settings))
    dat$obs <- .plus_fun(dat$obs, max(dat$ages), families)
  }
  dat$obs <- stats::setNames(lapply(names(dat$obs), function(nm) {
    d <- dat$obs[[nm]]
    keep_age <- if (nm %in% c("weight", "maturity")) d$age >= min(dat$ages) else d$age %in% dat$ages
    d_sub <- d[d$year %in% dat$years & keep_age, ]
    d_sub[order(d_sub$age, d_sub$year), ] |>
      .drop_unused_levels()
  }), names(dat$obs))
  attributes(dat$obs) <- attributes(obs)
  dat$is_proj <- rep(FALSE, length(dat$years))
  if (length(dat$years) < 2L) {
    cli::cli_abort("At least two historical years are required for recruitment and cohort transitions.")
  }

  ## Add projection dat
  if (length(dat$projection_inputs) && (is.null(proj_settings) || !proj_settings$n_proj)) {
    cli::cli_abort("Supply a positive proj_settings$n_proj for rows marked is_proj = TRUE.")
  }
  if (!is.null(proj_settings) && proj_settings$n_proj > 0) {
    dat$obs <- .add_proj_rows(dat$obs, n_proj = proj_settings$n_proj, n_mean = proj_settings$n_mean)
    years_plus <- sort(unique(unlist(lapply(dat$obs, `[[`, "year"))))
    dat$proj_years <- setdiff(years_plus, dat$years)
    dat$is_proj <- years_plus %in% dat$proj_years
    dat$years <- years_plus # update years vec to include proj_years
  } else {
    dat$proj_settings <- list(n_proj = 0)
    for (nm in names(dat$obs)) {
      dat$obs[[nm]]$is_proj <- rep(FALSE, nrow(dat$obs[[nm]]))
    }
  }

  # F uses the terminal fishing pattern. Keep its grid separate from any
  # catch covariates supplied for the observation distribution.
  dat <- .prepare_fleets(dat)
  if (any(dat$is_proj)) {
    control <- if (is.null(proj_settings$catch)) "F_mult" else "catch"
    dat$proj_settings[[control]] <- .projection_control(dat, control)
  }
  if (length(dat$projection_inputs)) dat <- .apply_projection_inputs(dat)
  dat$pop_data <- if (is.null(dat$obs$pop_covariates)) {
    expand.grid(year = dat$years, age = dat$ages)
  } else {
    dat$obs$pop_covariates
  }
  dat <- .prepare_f_blocks(dat)
  dat <- .prepare_f_cor(dat)

  dat$N_settings$init <- match.arg(dat$N_settings$init, .model_feature_choices$N_init)
  if (length(dat$ages) < 2L) {
    cli::cli_abort("N0 initialization requires at least two modeled ages.")
  }
  if (!is.null(M_settings$age_breaks) &&
      isTRUE(utils::tail(M_settings$age_breaks, 1L) == max(dat$ages) + 1L)) {
    dat$M_settings$age_blocks <- .explicit_age_blocks(dat$ages, M_settings$age_breaks, "M")
  } else if (!is.null(M_settings$age_breaks)) {
    m_age_range <- range(dat$M_settings$age_breaks)
    age_range <- range(dat$ages)
    m_ages <- seq(max(age_range[1], m_age_range[1]), min(age_range[2], m_age_range[2]), by = 1)
    dat$M_settings$age_blocks <- cut_ages(m_ages, dat$M_settings$age_breaks)
  } else {
    dat$M_settings$age_blocks <- cut_ages(dat$ages[-1], unique(range(dat$ages[-1])))
  }
  if (is.null(M_settings$first_dev_year)) {
    dat$M_settings$first_dev_year <- dat$years[2]
  }
  if (dat$M_settings$process != "off") {
    start <- dat$M_settings$first_dev_year
    if (length(start) != 1L || !is.numeric(start) || !is.finite(start) ||
        start != as.integer(start) || !start %in% dat$years[!dat$is_proj]) {
      cli::cli_abort("M_settings$first_dev_year must be a single historical modeled year.")
    }
  }
  dat$M_settings$years <- dat$years[dat$years >= dat$M_settings$first_dev_year]
  dat$M_settings$age_block_start <- .split_cuts(levels(dat$M_settings$age_blocks))$start

  # Count distinct process states, not ages sharing a block or separate fleets.
  has_pairs <- c(N = length(dat$ages) > 2L, F = length(dat$F_cor$age$levels) > 0L,
                 M = length(dat$M_settings$age_block_start) > 1L)
  for (component in names(has_pairs)) {
    setting <- paste0(component, "_settings")
    spec <- dat[[setting]]
    process <- spec$process
    n <- .historical_process_rows(dat, component)
    .check_arima_support(spec, n - as.integer(.is_integrated(spec)), component)
    if (any(dat$is_proj) && .is_integrated(spec) && n < 2L) {
      cli::cli_abort(c(
        "Projecting {setting}$process = {.val {process}} requires at least one historical increment.",
        "i" = "Include at least two historical process years to estimate the innovation SD."
      ))
    }
    if (has_pairs[[component]] || !.process_cor(process)) next
    plain <- .process_type(process)
    cli::cli_abort(c(
      "{setting}$process = {.val {process}} needs at least two active age states within one process.",
      "i" = "Use {.val {plain}} for independent ages.",
      if (component != "N") c("i" = "Use {.arg age_breaks} to define separate age blocks.")
    ))
  }

  if (!"spawn_time" %in% names(dat$obs$maturity)) dat$obs$maturity$spawn_time <- 0
  empty_mat <- matrix(NA,
                      nrow = length(dat$years), ncol = length(dat$ages),
                      dimnames = list(year = dat$years, age = dat$ages)
  )
  prepared_weight <- dat$obs$weight
  if (max(dat$obs$weight$age) > max(dat$ages)) {
    dat$plus_ages <- seq.int(max(dat$ages), max(dat$obs$weight$age))
    plus_dimnames <- list(year = dat$years, age = dat$plus_ages)
    stock_weight <- .select_weights(dat$obs$weight)
    catch_weight <- .select_weights(dat$obs$weight, "catch", dat$fleets[1L])
    dat$W_plus_input <- matrix(stock_weight$obs[stock_weight$age %in% dat$plus_ages],
                               length(dat$years), length(dat$plus_ages),
                               dimnames = plus_dimnames
    )
    dat$W_catch_plus_input <- matrix(catch_weight$obs[catch_weight$age %in% dat$plus_ages],
      length(dat$years), length(dat$plus_ages), dimnames = plus_dimnames)
    dat$P_plus_input <- matrix(dat$obs$maturity$obs[dat$obs$maturity$age %in% dat$plus_ages],
                               length(dat$years), length(dat$plus_ages),
                               dimnames = plus_dimnames
    )
    dat$spawn_time_plus <- matrix(dat$obs$maturity$spawn_time[dat$obs$maturity$age %in% dat$plus_ages],
                                  length(dat$years), length(dat$plus_ages),
                                  dimnames = plus_dimnames
    )
    for (nm in c("weight", "maturity")) {
      dat$obs[[nm]] <- .drop_unused_levels(dat$obs[[nm]][dat$obs[[nm]]$age %in% dat$ages, ])
    }
  }
  dat$spawn_time <- empty_mat
  dat$spawn_time[] <- dat$obs$maturity$spawn_time
  dat$W <- dat$W_catch <- dat$P <- empty_mat
  dat$W[] <- .select_weights(dat$obs$weight)$obs
  dat$W_catch[] <- .select_weights(dat$obs$weight, "catch", dat$fleets[1L])$obs
  if (dat$has_fleet) {
    dat$W_catch_fleet <- .F_matrix(0, dat)
    if (!is.null(dat$plus_ages)) dat$W_catch_plus_fleet <- list()
    for (f in dat$fleets) {
      prepared <- .select_weights(prepared_weight, "catch", f)
      w <- prepared[prepared$year %in% dat$years & prepared$age %in% dat$ages, , drop = FALSE]
      w <- w[order(w$age, w$year), ]
      dat$W_catch_fleet[, dat$F_columns$fleet == f] <- matrix(w$obs, length(dat$years), length(dat$ages))
      if (!is.null(dat$plus_ages)) {
        w <- prepared[prepared$year %in% dat$years & prepared$age %in% dat$plus_ages, , drop = FALSE]
        dat$W_catch_plus_fleet[[f]] <- matrix(w$obs[order(w$age, w$year)], length(dat$years), length(dat$plus_ages))
      }
    }
  }
  dat$P[] <- dat$obs$maturity$obs

  catch <- dat$obs$catch
  index <- dat$obs$index
  for (nm in setdiff(names(index), names(catch))) catch[[nm]] <- rep(NA, nrow(catch))
  for (nm in setdiff(names(catch), names(index))) index[[nm]] <- rep(NA, nrow(index))
  catch$type <- rep("catch", nrow(catch))
  index$type <- rep("index", nrow(index))
  obs_fit <- rbind(catch, index)

  dat$catch_settings <- catch_settings
  dat$index_settings <- index_settings
  if (!is.character(dat$index_settings$q_link) ||
      length(dat$index_settings$q_link) != 1L ||
      is.na(dat$index_settings$q_link) ||
      !dat$index_settings$q_link %in% .model_feature_choices$q_link) {
    cli::cli_abort("index_settings$q_link must be either {.val log} or {.val logit}.")
  }

  dat <- .prepare_observation_rows(dat, obs_fit, families)
  dat$covariates <- .prepare_covariates(obs, dat$years, dat$is_proj, covariate_settings)
  dat <- .prepare_covariate_forms(dat)
  dat$obs_correlation <- .prepare_obs_correlation(dat, series$index)

  dat <- .prepare_observation_sd(dat, "catch")
  dat <- .prepare_observation_sd(dat, "index")
  for (type in c("catch", "index")) {
    dat <- .prepare_family_dispersion(dat, type)
    .check_sd_terms(dat, type)
  }
  q_data <- dat$obs$index
  attr(q_data, "observation_support") <- dat$is_observed[dat$obs_map$type == "index"]
  q_design <- if (nrow(q_data)) .parse_q_formula(dat$index_settings$q_form, q_data, scope = "survey") else
    list(q_modmat = matrix(numeric(), 0L, 0L), q_terms = list())
  dat[names(q_design)] <- q_design
  if (!is.null(dat$q_power) && dat$index_settings$q_link != "log") {
    cli::cli_abort("q_power() requires index_settings$q_link = 'log'.")
  }
  .check_q_terms(dat)
  mean_design <- .parse_mean_formula(dat$N_settings$mu_form, dat, "N")
  dat$N_modmat <- mean_design$matrix
  dat$N_terms <- mean_design$terms
  .check_mean_terms(dat, "N")
  dat$F_terms <- dat$M_terms <- list()
  if (!is.null(dat$F_settings$mu_form)) {
    mean_design <- .parse_mean_formula(dat$F_settings$mu_form, dat, "F")
    dat$F_modmat <- mean_design$matrix
    dat$F_terms <- mean_design$terms
    dat$F_mono_modmat <- mean_design$mono_matrix
    dat$F_mono_steps <- mean_design$mono_steps
    dat$F_scopes <- mean_design$scopes
    .check_mean_terms(dat, "F")
    .check_f_blocks(dat)
    if (nrow(dat$F_modmat) != nrow(dat$F_data) ||
        any(!is.finite(dat$F_modmat)) || (!ncol(dat$F_modmat) && !length(dat$covariate_terms$F))) {
      cli::cli_abort("F_settings$mu_form must produce a finite, non-empty design for every modeled year and age.")
    }
    rows <- !dat$F_data$is_proj & .f_state_rows(dat)
    historical <- dat$F_modmat[rows, , drop = FALSE]
    if (ncol(historical) && qr(historical)$rank < ncol(historical)) {
      cli::cli_abort("F_settings$mu_form has a rank-deficient historical design. Remove redundant terms.")
    }
    if (ncol(historical) && .is_integrated(dat$F_settings)) {
      increments <- .rw_mean_increments(historical, dat$F_data$year[rows])
      redundant <- colSums(abs(increments)) == 0
      if (any(redundant)) {
        dropped <- colnames(historical)[redundant]
        cli::cli_warn("Dropping time-invariant F mean columns: {paste(dropped, collapse = ', ')}. These cancel from all process increments.")
        dat$F_modmat <- dat$F_modmat[, !redundant, drop = FALSE]
        increments <- increments[, !redundant, drop = FALSE]
        if (!ncol(increments) && !length(dat$covariate_terms$F)) dat$F_settings$mu_form <- NULL
      }
      if (ncol(increments) && qr(increments)$rank < ncol(increments)) {
        process <- if (.is_arima(dat$F_settings)) "ARIMA" else "RW"
        cli::cli_abort("F_settings$mu_form is not identifiable from {process} increments. Remove redundant temporal mean terms.")
      }
    }
  }
  if (is.null(dat$F_settings$mu_form)) {
    dat$log_mu_f <- 0
    dat$F_modmat <- 0
  }

  if (!is.null(dat$M_settings$mu_form)) {
    mean_design <- .parse_mean_formula(dat$M_settings$mu_form, dat, "M")
    dat$M_modmat <- mean_design$matrix
    dat$M_terms <- mean_design$terms
    if ("(Intercept)" %in% colnames(dat$M_modmat) && !is.null(dat$M_settings$mu_supplied)) {
      # Remove the intercept after expanding '.'. With a pure ~ 1 design,
      # ~ 0 + . expands to ~ 0 + 1 and silently restores the intercept.
      if (any(vapply(dat$M_terms, function(term) term$type == "smooth", logical(1)))) {
        dat$M_modmat <- dat$M_modmat[, colnames(dat$M_modmat) != "(Intercept)", drop = FALSE]
      } else {
        dat$M_modmat <- .parse_mean_formula(update(dat$M_settings$mu_form, ~ . - 1), dat, "M")$matrix
      }
      cli::cli_warn("Dropping intercept term in M mu_form since supplied levels are provided. Set mu_supplied to NULL to estimate the intercept.")
    }
    .check_mean_terms(dat, "M")
  } else {
    dat$mu_m <- 0
    dat$M_modmat <- 0
  }
  if (!is.null(dat$M_settings$mu_supplied)) {
    m_data <- .population_data(dat, dat$M_settings$mu_supplied, "M_settings$mu_supplied")
    m_data$is_proj <- m_data$year %in% dat$proj_years
    dat$log_mu_supplied_m <- .log_supplied(dat$M_settings$mu_supplied, m_data, "M mu_supplied")
  } else {
    dat$log_mu_supplied_m <- 0
  }
  if (is.null(dat$M_settings$mu_form) && is.null(dat$M_settings$mu_supplied)) {
    cli::cli_abort("Please supply mu_supplied or mu_form for M.")
  }

  # model.matrix() can silently omit rows with missing covariates.
  design_tables <- c(
    sd_catch_modmat = "catch", sd_index_modmat = "index",
    q_modmat = "index", N_modmat = "population", F_modmat = "F_data", M_modmat = "population"
  )
  for (nm in names(design_tables)) {
    x <- dat[[nm]]
    if (is.matrix(x) && (nrow(x) != nrow(if (design_tables[[nm]] == "population") dat$pop_data else if (design_tables[[nm]] == "F_data") dat$F_data else dat$obs[[design_tables[[nm]]]]) ||
                         any(!is.finite(x)))) {
      cli::cli_abort("{nm} must have one finite row per observation. Check for missing or non-finite formula covariates.")
    }
  }

  .check_ages <- function(x, ages, label) {
    if (is.null(x)) {
      return(ages)
    }
    if (!all(x %in% ages)) {
      cli::cli_abort("{.strong {label}} must be a subset of ages: {paste(ages, collapse = ', ')}")
    }
    x
  }
  dat$F_settings$mean_ages <- .check_ages(dat$F_settings$mean_ages, dat$ages, "F_settings$mean_ages")
  dat$M_settings$mean_ages <- .check_ages(dat$M_settings$mean_ages, dat$ages, "M_settings$mean_ages")

  dat$process_sd <- stats::setNames(lapply(c("N", "F", "M"), function(component) {
    .parse_process_sd(dat, component)
  }), c("N", "F", "M"))
  for (component in c("N", "F", "M")) {
    if (is.null(dat[[paste0(component, "_settings")]]$sd_form)) {
      dat[[paste0(component, "_settings")]]$sd_form <- ~1
    }
  }

  .finish_covariate_forms(.parse_recruitment(dat))
}

.prepare_observation_sd <- function(dat, type) {
  settings <- paste0(type, "_settings")
  form <- dat[[settings]]$sd_form
  supplied <- dat[[settings]]$sd_supplied
  data <- dat$obs[[type]]
  offset <- numeric(nrow(data))

  # A catch-only fit must not evaluate unused survey formulas.
  if (type == "index" && !nrow(data)) {
    design <- list(matrix = matrix(numeric(), 0L, 0L), terms = list())
  } else {
    attr(data, "observation_support") <- .obs_dispersion_support(dat, type)
    design <- .parse_sd_formula(form, data, type)
    if (!is.null(supplied) && "(Intercept)" %in% colnames(design$matrix)) {
      form <- update(form, ~ 0 + .)
      dat[[settings]]$sd_form <- form
      design <- .parse_sd_formula(form, data, type)
      cli::cli_warn("Dropping intercept term in {type} sd_form since supplied SDs are provided. Set sd_supplied to NULL to estimate the intercept.")
    }
    if (!is.null(supplied)) {
      offset <- .log_supplied(supplied, dat$obs[[type]], paste(type, "sd_supplied"))
    }
  }

  dat[[paste0("log_sd_", type, "_supplied")]] <- offset
  dat[[paste0("sd_", type, "_modmat")]] <- design$matrix
  dat[[paste0("sd_", type, "_terms")]] <- design$terms
  dat
}

# Evaluate positive offsets without silently dropping missing observation rows.
.log_supplied <- function(formula, data, label) {
  projecting <- any(data$is_proj) && length(all.vars(formula)) > 0L
  if (projecting) {
    historical <- stats::model.frame(formula, data[!data$is_proj, , drop = FALSE],
      na.action = stats::na.pass)
    formula <- attr(historical, "terms")
  }
  x <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  if (ncol(x) != 1L || !is.numeric(x[[1L]]) ||
      !nrow(x) %in% c(1L, nrow(data)) || any(!is.finite(x[[1L]])) ||
      any(x[[1L]] <= 0)) {
    cli::cli_abort("{label} must supply one positive finite value, or one per observation row.")
  }
  if (projecting && nrow(x) > 1L && !isTRUE(all.equal(
    as.numeric(historical[[1L]]), as.numeric(x[[1L]][!data$is_proj])))) {
    cli::cli_abort("{label} changes historical values during projection. Calculate the predictor from historical data first.")
  }
  log(x[[1L]])
}
