#' Annual process deviations in recruitment, cohort survival and mortality
#'
#' @description
#' Use `dprocess()` to calculate the joint log density of process deviations.
#' Use `rprocess()` to simulate deviations with the same assumptions.
#' Rows represent years and columns represent ordered ages or age blocks.
#'
#' @param x Numeric matrix of log-scale process deviations.
#' @param ny,na Positive integers giving the number of years and age states.
#'   By default `rprocess()` simulates one time series.
#' @param sd Positive SD of the annual innovation at one age. Supply one
#'   value for all ages or one per column.
#' @param phi Annual autoregressive coefficients, in order from lag one.
#'   Use `0` for independent years (default). With no MA terms and `d = 0`,
#'   the single value `1` specifies a random walk. Otherwise the AR polynomial
#'   must be stationary.
#' @param theta Moving-average coefficients, in order from lag one. The MA
#'   polynomial must be invertible. Signs follow [stats::arima()].
#' @param d Use `0` for stationary deviations or `1` for stationary annual
#'   differences. With `d = 1`, the first row is the starting level.
#' @param rho Correlation between annual innovations in adjacent columns.
#'   Supply one value strictly between -1 and 1. The default `0` gives
#'   independent ages.
#'
#' @details
#' In [fit_tam()], these deviations describe departures from predicted
#' log recruitment (R), log abundance of surviving cohorts (N) or mean
#' log mortality (F or M). Recruitment has one state per year.
#' The settings `"iid"`, `"rw"`, `"ar1"` and `"arima"` specify how deviations
#' change across years. For N, F and M the `cor_` prefix allows correlation
#' across ages. The helpers accept signed coefficients.
#'
#' For IID, random walk and AR(1) deviations \eqn{\eta_{a,y}} at age
#' \eqn{a} in year \eqn{y}, the annual innovation is
#' \deqn{\epsilon_{a,y} = \eta_{a,y} - \phi\eta_{a,y-1}.}
#' Innovations are independent across years. Within each year they have
#' a multivariate Normal distribution with mean zero and covariance
#' \deqn{\Sigma_{a,a'}=\sigma_a\sigma_{a'}\rho^{|a-a'|}.}
#' Distances count steps between ordered columns.
#'
#' **First year.** For an AR(1) with \eqn{|\phi|<1}, the first row has mean zero and
#' covariance \eqn{\Sigma/(1-\phi^2)}. At a given age, \eqn{\phi} equals
#' the correlation between deviations in consecutive years.
#'
#' For a random walk (`phi = 1`), `dprocess()` conditions on the first row
#' and scores only the increments. A single row gives a log density of zero.
#' `rprocess()` sets the first row to zero and draws `ny - 1` increments.
#' To start elsewhere, add the desired starting value to each column.
#' [sim_tam()] retains the fitted starting states for random walks.
#'
#' **ARIMA.** For higher orders, the AR and MA terms apply to the deviations
#' or their first differences. The calculation uses the stationary covariance
#' to account for unknown shocks before the series starts. This changes the
#' prediction error SD in early years. The supplied `sd` still describes new
#' annual shocks. See [tinyAM-model] for the equations.
#'
#' **RTMB.** Pass a fixed numeric `phi = 1` to specify a random walk.
#' When estimating a single AR coefficient, keep it strictly between -1 and
#' 1, for example with `tanh()`. For higher orders the roots of the AR and
#' MA polynomials must lie outside the unit circle. [fit_tam()] enforces
#' these constraints during estimation.
#'
#' @return `dprocess()` returns a single log density and supports RTMB
#'   automatic differentiation. `rprocess()` returns a `ny` by `na` matrix.
#'
#' @examples
#' set.seed(1)
#' x <- rprocess(ny = 10, na = 3, sd = 0.2, phi = 0.6, rho = 0.4)
#' dprocess(x, sd = 0.2, phi = 0.6, rho = 0.4)
#'
#' # Stationary ARMA(2, 1) changes in a time series
#' x <- rprocess(ny = 20, phi = c(0.5, -0.2), theta = 0.3, d = 1)
#' dprocess(x, phi = c(0.5, -0.2), theta = 0.3, d = 1)
#'
#' # A random walk with correlated increments and a different SD at each age
#' s <- c(0.2, 0.3, 0.4)
#' walk <- rprocess(ny = 10, na = 3, sd = s, phi = 1, rho = 0.6)
#' dprocess(walk, sd = s, phi = 1, rho = 0.6)
#'
#' # Shift the starting level of each age without changing the increments
#' shifted <- sweep(walk, 2, c(-1, 0, 1), "+")
#' dprocess(shifted, sd = s, phi = 1, rho = 0.6)
#'
#' @seealso [prepare_tam()], [process_residuals()], [tinyAM-model]
#' @import RTMB
#' @rdname process_density
#' @export
dprocess <- function(x, sd = 1, phi = 0, rho = 0, theta = numeric(), d = 0L) {
  arima <- .process_order(phi, theta, d)
  process <- .process_from_args(x, sd, if (is.null(arima)) phi else 0, rho)
  .dprocess_scaled(x, sd, process, phi, rho, arima)
}

#' @rdname process_density
#' @export
rprocess <- function(ny, na = 1, sd = 1, phi = 0, rho = 0, theta = numeric(), d = 0L) {
  for (n in list(ny, na)) {
    if (length(n) != 1L || !is.numeric(n) || !is.finite(n) || n < 1L || n != floor(n)) {
      cli::cli_abort("{.arg ny} and {.arg na} must be positive integers.")
    }
  }
  x <- matrix(0, ny, na)
  arima <- .process_order(phi, theta, d)
  process <- .process_from_args(x, sd, if (is.null(arima)) phi else 0, rho)
  .rprocess_scaled(x, sd, process, phi, rho, arima)
}

.process_order <- function(phi, theta, d) {
  if (length(phi) == 1L && is.null(dim(phi)) && is.numeric(theta) && !length(theta) &&
      (identical(d, 0L) || identical(d, 0))) return(NULL)
  .direct_arima(phi, theta, d)
}

.process_from_args <- function(x, sd, phi, rho) {
  if (!is.matrix(x) || any(dim(x) < 1L) || !(is.numeric(x) || inherits(x, "advector"))) {
    cli::cli_abort("{.arg x} must be a nonempty numeric matrix with years in rows and ages in columns.")
  }
  if (!length(sd) %in% c(1L, ncol(x)) ||
      (!inherits(sd, "advector") && (!is.numeric(sd) || any(!is.finite(sd) | sd <= 0)))) {
    cli::cli_abort("Supply one positive {.arg sd} for all ages or one per column.")
  }
  # A taped coefficient can change during optimization, even if it starts
  # at zero. Only fixed values can select a walk or remove an axis.
  fixed_phi <- !inherits(phi, "advector")
  fixed_rho <- !inherits(rho, "advector")
  if (length(phi) != 1L || (fixed_phi && (!is.numeric(phi) || !is.finite(phi) || phi <= -1 || phi > 1))) {
    cli::cli_abort("{.arg phi} must be a single value greater than -1 and at most 1.")
  }
  if (length(rho) != 1L || (fixed_rho && (!is.numeric(rho) || !is.finite(rho) || abs(rho) >= 1))) {
    cli::cli_abort("{.arg rho} must be a single correlation strictly between -1 and 1.")
  }
  type <- if (fixed_phi && phi == 1) "rw" else if (fixed_phi && phi == 0) "iid" else "ar1"
  if (fixed_rho && rho == 0) type else paste0("cor_", type)
}

.age_correlation_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  sdr <- fit[["sdrep"]]
  if (!is.list(sdr)) return(out)
  # RTMB repeats the parameter name in the order of the active groups.
  for (component in c("N", "F", "M")) {
    process <- fit$dat[[paste0(component, "_settings")]]$process
    if (!length(process) || !.process_cor(process)) next
    walk <- .is_integrated(fit$dat[[paste0(component, "_settings")]])
    signed <- process %in% c("cor_rw", "cor_arima")
    name <- paste0(if (signed) "atanh_rho_" else "logit_rho_", tolower(component))
    transform <- if (signed) tanh else stats::plogis
    indices <- which(names(sdr$par.fixed) == name)
    groups <- if (component == "F") fit$dat$F_cor$age$levels
    prefix <- paste0(component, if (walk) "_increment" else "_innovation", "_correlation_")
    for (j in seq_along(indices)) {
      i <- indices[j]
      group <- if (length(groups) && !identical(groups, "shared")) paste0(" for group ", groups[j]) else ""
      label <- paste0(component, " age correlation", group)
      rho <- transform(sdr$par.fixed[i])
      if (is.finite(rho) && abs(rho) > .95) {
        out <- rbind(out, data.frame(issue = paste0(prefix, "boundary"),
          detail = paste0(label, " is close to ", sign(rho), ". Examine uncertainty and compare independent ages.")))
      }
      variance <- if (is.matrix(sdr$cov.fixed)) sdr$cov.fixed[i, i] else NA_real_
      if (is.finite(variance) && variance >= 0 && is.finite(rho) &&
          diff(transform(sdr$par.fixed[i] + c(-1, 1) * stats::qnorm(.975) * sqrt(variance))) > .8) {
        out <- rbind(out, data.frame(issue = paste0(prefix, "uncertainty"),
          detail = paste0("The 95% interval for ", label, " spans more than 0.8. Compare independent ages.")))
      }
    }
  }
  out
}

.parse_process_sd <- function(dat, component) {
  settings <- dat[[paste0(component, "_settings")]]
  formula <- settings$sd_form
  if (is.null(formula)) formula <- ~1
  label <- paste0(component, "_settings$sd_form")
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    cli::cli_abort("{label} must be a one-sided formula.")
  }
  default <- identical(formula[[2L]], 1) || identical(formula[[2L]], 1L)
  if (settings$process == "off") {
    if (!default) cli::cli_abort("{label} has no process to describe when process = 'off'.")
    return(NULL)
  }
  walk <- function(x) {
    if (!is.call(x)) {
      return(FALSE)
    }
    .formula_call_name(x) %in% c("iid", "rw", "ar1", "mono", "logistic", "normal", "double_logistic", "bh", "ricker", "|") ||
      any(vapply(as.list(x)[-1L], walk, logical(1)))
  }
  if (walk(formula[[2L]]) || "year" %in% all.vars(formula)) {
    cli::cli_abort("{label} supports ordinary age-based formulas, not temporal or random-effect SD terms.")
  }
  if (component == "F" && dat$has_fleet) return(.parse_fleet_sd(dat, formula, default))
  d <- if (component == "F") .f_data(dat, formula, label) else .population_data(dat, formula, label)
  d$is_proj <- dat$is_proj[match(d$year, dat$years)]
  active <- if (component == "N") {
    dat$ages[-1L]
  } else if (component %in% c("M", "F")) {
    as.numeric(names(settings$age_blocks))
  } else {
    dat$ages
  }
  d <- d[d$age %in% active & !d$is_proj, , drop = FALSE]
  frame <- stats::model.frame(formula, d, na.action = stats::na.pass)
  if (anyNA(frame)) cli::cli_abort("{label} needs complete covariates at every active age and historical year.")
  design <- stats::model.matrix(formula, frame)
  if (!ncol(design) || any(!is.finite(design))) cli::cli_abort("{label} must produce a nonempty finite design.")
  for (a in active) {
    rows <- design[d$age == a, , drop = FALSE]
    if (any(rows != rep(rows[1L, ], each = nrow(rows)))) {
      cli::cli_abort("{label} varies across years at age {a}. Temporal process SDs are not enabled.")
    }
  }
  design <- design[match(active, d$age), , drop = FALSE]
  rownames(design) <- as.character(active)
  if (component %in% c("M", "F")) {
    for (block in levels(settings$age_blocks)) {
      rows <- design[settings$age_blocks == block, , drop = FALSE]
      if (any(rows != rep(rows[1L, ], each = nrow(rows)))) {
        cli::cli_abort("{label} varies within an {component} age block {block} (ages {paste(names(settings$age_blocks)[settings$age_blocks == block], collapse = ', ')}). Use finer age_breaks or share the SD within each block.")
      }
    }
    design <- design[as.character(settings$age_block_start), , drop = FALSE]
  }
  if (qr(design)$rank < ncol(design)) cli::cli_abort("{label} is rank deficient on the active process states. Remove redundant terms.")
  list(
    matrix = design, default = default,
    parameter = if (default) paste0("log_sd_", tolower(component)) else paste0("sd_beta_", tolower(component))
  )
}

.process_sd <- function(par, dat, component) {
  design <- dat$process_sd[[component]]
  if (design$default) {
    return(exp(par[[design$parameter]]))
  }
  exp(drop(design$matrix %*% par[[design$parameter]]))
}

.process_sd_surface <- function(par, dat, component) {
  design <- dat$process_sd[[component]]
  if (component == "F" && .f_blocked(dat)) {
    "[<-" <- RTMB::ADoverload("[<-")
    sd <- .process_sd(par, dat, component)
    index <- dat$F_settings$state_index
    values <- numeric(length(index)); active <- index > 0L
    values[active] <- if (length(sd) == 1L) rep(sd, sum(active)) else sd[index[active]]
    return(.F_matrix(rep(values, each = length(dat$years)), dat))
  }
  matrix(rep(.process_sd(par, dat, component), each = length(dat$years)),
    length(dat$years), nrow(design$matrix),
    dimnames = list(year = dat$years, age = rownames(design$matrix))
  )
}

.process_type <- function(process) sub("^cor_", "", process)
.process_cor <- function(process) startsWith(process, "cor_")

# Recover independent standard Normal innovations for the likelihood and
# diagnostics. Remove persistence across years, scale by SD, then remove
# the correlation between adjacent ages or blocks.
.standardized_innovations <- function(x, sd, process, phi = 0, rho = 0, arima = NULL) {
  "[<-" <- RTMB::ADoverload("[<-")
  if (!is.null(arima)) {
    filter <- .arima_filter(arima, nrow(x) - arima$d)
    x <- .arima_errors(x, filter, arima$d)
  }
  type <- .process_type(process)
  if (type == "rw") x <- x[-1L, , drop = FALSE] - x[-nrow(x), , drop = FALSE]
  if (type == "ar1") {
    if (nrow(x) > 1L) x[-1L, ] <- x[-1L, , drop = FALSE] - phi * x[-nrow(x), , drop = FALSE]
    x[1L, ] <- x[1L, ] * sqrt(1 - phi^2)
  }
  z <- if (length(sd) == 1L) x / sd else sweep(x, 2L, sd, "/")
  if (.process_cor(process) && ncol(z) > 1L) {
    z[, -1L] <- (z[, -1L, drop = FALSE] - rho * z[, -ncol(z), drop = FALSE]) / sqrt(1 - rho^2)
  }
  z
}

.dprocess_scaled <- function(x, sd, process, phi = 0, rho = 0, arima = NULL) {
  type <- .process_type(process)
  if (!nrow(x) || (type == "rw" && nrow(x) == 1L)) return(0)
  if (!is.null(arima)) {
    if (nrow(x) == arima$d) return(0)
    filter <- .arima_filter(arima, nrow(x) - arima$d)
    errors <- .arima_errors(x, filter, arima$d)
    annual <- if (.process_cor(process)) "cor_iid" else "iid"
    return(.dprocess_scaled(errors, sd, annual, rho = rho) - ncol(x) * sum(log(filter$scale)))
  }
  # For one series, let dnorm apply the SD to each innovation. This keeps
  # the original recruitment summation order near variance boundaries.
  if (ncol(x) == 1L) {
    z <- .standardized_innovations(x, 1, process, phi)
    density_sd <- sd
    log_jac <- 0
  } else {
    z <- .standardized_innovations(x, sd, process, phi, rho)
    density_sd <- 1
    log_jac <- -nrow(z) * sum(log(rep(sd, length.out = ncol(z))))
  }
  if (type == "ar1") log_jac <- log_jac + ncol(z) * log1p(-phi^2) / 2
  if (.process_cor(process) && ncol(z) > 1L) {
    log_jac <- log_jac - nrow(z) * (ncol(z) - 1L) * log1p(-rho^2) / 2
  }
  sum(RTMB::dnorm(z, 0, density_sd, log = TRUE)) + log_jac
}

.rprocess_scaled <- function(x, sd, process, phi = 0, rho = 0, arima = NULL) {
  type <- .process_type(process)
  walk <- type == "rw" || isTRUE(arima$d == 1L)
  ny <- nrow(x) - as.integer(walk)
  if (ny < 1L) return(x)
  # Draw innovations within each year before accumulating them over time.
  z <- matrix(stats::rnorm(ny * ncol(x)), ny, ncol(x), byrow = walk)
  if (.process_cor(process) && ncol(x) > 1L) {
    scale <- sqrt(1 - rho^2)
    for (a in 2:ncol(x)) z[, a] <- rho * z[, a - 1L] + scale * z[, a]
  }
  eta <- if (length(sd) == 1L) sd * z else sweep(z, 2L, sd, "*")
  if (!is.null(arima)) {
    filter <- .arima_filter(arima, ny)
    for (i in seq_len(ny)) {
      y <- i + arima$d
      x[y, ] <- .arima_predict(filter, i, x, y) + filter$scale[i] * eta[i, ]
    }
    return(x)
  }
  if (walk) {
    for (y in 2:nrow(x)) x[y, ] <- x[y - 1L, ] + eta[y - 1L, ]
    return(x)
  }
  if (type == "ar1") {
    eta[1L, ] <- eta[1L, ] / sqrt(1 - phi^2)
    if (ny > 1L) for (y in 2:ny) eta[y, ] <- phi * eta[y - 1L, ] + eta[y, ]
  }
  dimnames(eta) <- dimnames(x)
  eta
}

.process_sd_advisories <- function(dat) {
  out <- data.frame(issue = character(), detail = character())
  for (component in names(dat$process_sd)) {
    design <- dat$process_sd[[component]]
    if (is.null(design) || design$default) next
    settings <- dat[[paste0(component, "_settings")]]
    rows <- .historical_process_rows(dat, component)
    if (.is_integrated(settings)) rows <- rows - 1L
    support <- colSums(design$matrix != 0) * rows
    if (any(support < 5L)) {
      out <- rbind(out, data.frame(
        issue = "process_SD_support",
        detail = paste0(component, " SD design has fewer than five historical process contributions supporting some coefficients. Share more ages or examine simulation recovery and uncertainty.")
      ))
    }
  }
  out
}

.process_sd_fit_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  for (component in names(fit$dat$process_sd)) {
    d <- fit$pop[[paste0("sd_", component)]]
    if (is.null(d)) next
    if (any(is.finite(d$lwr) & is.finite(d$upr) & d$lwr > 0 & d$upr / d$lwr > 10)) {
      out <- rbind(out, data.frame(
        issue = "process_SD_uncertainty",
        detail = paste0(component, " process SD intervals span more than tenfold at some ages. Examine simpler sharing groups before interpreting age differences.")
      ))
    }
  }
  out
}
