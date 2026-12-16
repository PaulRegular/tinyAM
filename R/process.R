#' Annual process deviations in cohort survival and mortality
#'
#' @description
#' Calculate a log density or simulate a year-by-age matrix of process
#' deviations. The process name describes how deviations change over time.
#' The `cor_` prefix adds correlation between annual innovations at neighbouring
#' ages or age blocks. Each innovation is the unexpected part of the deviation
#' given previous years.
#'
#' - Use `cor_iid` for a new pattern of deviations each year. For
#'   independent years and ages, use [stats::dnorm()] and [stats::rnorm()].
#' - Use `rw` or `cor_rw` for a random walk. Each year's deviation
#'   starts at the previous year's value.
#' - Use `ar1` or `cor_ar1` for deviations that tend to return to
#'   zero. The annual correlation controls how long a deviation persists.
#'
#' @param x Numeric matrix of log-scale process deviations with years in rows
#'   and ordered ages or age blocks in columns. For random-walk simulation,
#'   only the first row supplies starting values.
#' @param ny,na Positive integer numbers of years and age states.
#' @param sd Positive SD of the annual innovation at one age. Supply one
#'   value for all ages or one per column.
#' @param phi Autoregressive coefficient for a stationary AR(1) process.
#'   Supply a single value strictly between -1 and 1.
#' @param rho Scalar correlation between innovations in neighbouring columns
#'   in the same year, strictly between -1 and 1.
#'
#' @details
#' In [fit_tam()], these deviations describe departures from the predicted
#' log abundance of surviving cohorts (N) or the mean log mortality (F or M).
#' Fitted population processes use nonnegative correlations except for the
#' signed age correlation in `cor_rw`. These low-level functions also
#' accept negative correlations for direct calculations.
#'
#' Write \eqn{\eta_{a,y}} for the deviation at age \eqn{a} in year \eqn{y}.
#' The annual innovation is
#' \deqn{\epsilon_{a,y} = \eta_{a,y} - \phi\eta_{a,y-1},}
#' where the autoregressive coefficient \eqn{\phi} is fixed at zero for
#' independent years and at one for random walks. For a stationary AR(1)
#' process, \eqn{\phi} equals the correlation between deviations at the
#' same age in consecutive years. Annual innovation vectors are independent across
#' years, with a multivariate Normal distribution, mean zero and covariance
#' \deqn{\Sigma_{a,a'}=\sigma_a\sigma_{a'}\rho^{|a-a'|}.}
#' Distances count steps between ordered columns. Without the `cor_`
#' prefix, the covariance between distinct ages is zero.
#'
#' The first row of a random walk has no density contribution. Simulations
#' retain this row. An AR(1) process starts in its stationary distribution
#' with covariance \eqn{\Sigma/(1-\phi^2)}. The age correlation does not
#' change the variance at an individual age.
#'
#' @return The `dprocess_*` functions return a single log density
#' and support RTMB automatic differentiation. The `rprocess_*`
#' functions return a simulated matrix. Random walks keep the dimensions
#' and names of `x`.
#'
#' @examples
#' set.seed(1)
#' x <- rprocess_cor_ar1(ny = 10, na = 3, phi = 0.6, sd = 0.2, rho = 0.4)
#' dprocess_cor_ar1(x, phi = 0.6, sd = 0.2, rho = 0.4)
#' dprocess_ar1(x, phi = 0.6, sd = 0.2)
#'
#' start <- matrix(0, 10, 3)
#' draw <- rprocess_cor_rw(start, sd = c(0.2, 0.3, 0.4), rho = 0.6)
#' dprocess_cor_rw(draw, sd = c(0.2, 0.3, 0.4), rho = 0.6)
#'
#' @seealso [prepare_tam()], [process_residuals()], [tinyAM-model]
#' @import RTMB
#' @rdname process_density
#' @export
dprocess_cor_iid <- function(x, sd = 1, rho = 0) {
  .check_process_args(x, sd, rho = rho)
  .dprocess_scaled(x, sd, "cor_iid", rho = rho)
}

#' @rdname process_density
#' @export
rprocess_cor_iid <- function(ny, na, sd = 1, rho = 0) {
  x <- .process_matrix(ny, na)
  .check_process_args(x, sd, rho = rho)
  .rprocess_scaled(x, sd, "cor_iid", rho = rho)
}

#' @rdname process_density
#' @export
dprocess_rw <- function(x, sd = 1) {
  .check_process_args(x, sd)
  .dprocess_scaled(x, sd, "rw")
}

#' @rdname process_density
#' @export
rprocess_rw <- function(x, sd = 1) {
  .check_process_args(x, sd)
  .rprocess_scaled(x, sd, "rw")
}

#' @rdname process_density
#' @export
dprocess_cor_rw <- function(x, sd = 1, rho = 0) {
  .check_process_args(x, sd, rho = rho)
  .dprocess_scaled(x, sd, "cor_rw", rho = rho)
}

#' @rdname process_density
#' @export
rprocess_cor_rw <- function(x, sd = 1, rho = 0) {
  .check_process_args(x, sd, rho = rho)
  .rprocess_scaled(x, sd, "cor_rw", rho = rho)
}

#' @rdname process_density
#' @export
dprocess_ar1 <- function(x, phi = 0, sd = 1) {
  .check_process_args(x, sd, phi)
  .dprocess_scaled(x, sd, "ar1", phi)
}

#' @rdname process_density
#' @export
rprocess_ar1 <- function(ny, na, phi = 0, sd = 1) {
  x <- .process_matrix(ny, na)
  .check_process_args(x, sd, phi)
  .rprocess_scaled(x, sd, "ar1", phi)
}

#' @rdname process_density
#' @export
dprocess_cor_ar1 <- function(x, phi = 0, sd = 1, rho = 0) {
  .check_process_args(x, sd, phi, rho)
  .dprocess_scaled(x, sd, "cor_ar1", phi, rho)
}

#' @rdname process_density
#' @export
rprocess_cor_ar1 <- function(ny, na, phi = 0, sd = 1, rho = 0) {
  x <- .process_matrix(ny, na)
  .check_process_args(x, sd, phi, rho)
  .rprocess_scaled(x, sd, "cor_ar1", phi, rho)
}

.process_matrix <- function(ny, na) {
  for (n in list(ny, na)) {
    if (length(n) != 1L || !is.numeric(n) || !is.finite(n) || n < 1L || n != floor(n)) {
      cli::cli_abort("{.arg ny} and {.arg na} must be positive integers.")
    }
  }
  matrix(0, ny, na)
}

.check_process_args <- function(x, sd, phi = 0, rho = 0) {
  if (!is.matrix(x) || any(dim(x) < 1L) || !(is.numeric(x) || inherits(x, "advector"))) {
    cli::cli_abort("{.arg x} must be a nonempty numeric matrix with years in rows and ages in columns.")
  }
  if (!length(sd) %in% c(1L, ncol(x)) ||
      (!inherits(sd, "advector") && (!is.numeric(sd) || any(!is.finite(sd) | sd <= 0)))) {
    cli::cli_abort("Supply one positive {.arg sd} for all ages or one per column.")
  }
  for (name in c("phi", "rho")) {
    value <- if (name == "phi") phi else rho
    if (length(value) != 1L ||
        (!inherits(value, "advector") && (!is.numeric(value) || !is.finite(value) || abs(value) >= 1))) {
      cli::cli_abort("{.arg {name}} must be a single correlation strictly between -1 and 1.")
    }
  }
}

.age_correlation_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  sdr <- fit[["sdrep"]]
  if (!is.list(sdr)) return(out)
  # RTMB repeats the parameter name in the order of the active groups.
  for (component in c("N", "F", "M")) {
    process <- fit$dat[[paste0(component, "_settings")]]$process
    if (!length(process) || !.process_cor(process)) next
    walk <- process == "cor_rw"
    name <- paste0(if (walk) "atanh_rho_" else "logit_rho_", tolower(component))
    transform <- if (walk) tanh else stats::plogis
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

# Both the process likelihood and residuals use this triangular transformation.
.process_whiten <- function(x, sd, process, phi = 0, rho = 0) {
  "[<-" <- RTMB::ADoverload("[<-")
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

.dprocess_scaled <- function(x, sd, process, phi = 0, rho = 0) {
  type <- .process_type(process)
  if (!nrow(x) || (type == "rw" && nrow(x) == 1L)) return(0)
  z <- .process_whiten(x, sd, process, phi, rho)
  # Each innovation contributes a scale factor. Only the first AR row and
  # the columns after the first have additional non-unit diagonal factors.
  log_jac <- -nrow(z) * sum(log(rep(sd, length.out = ncol(z))))
  if (type == "ar1") log_jac <- log_jac + ncol(z) * log1p(-phi^2) / 2
  if (.process_cor(process) && ncol(z) > 1L) {
    log_jac <- log_jac - nrow(z) * (ncol(z) - 1L) * log1p(-rho^2) / 2
  }
  sum(RTMB::dnorm(z, 0, 1, log = TRUE)) + log_jac
}

.rprocess_scaled <- function(x, sd, process, phi = 0, rho = 0) {
  type <- .process_type(process)
  walk <- type == "rw"
  ny <- nrow(x) - as.integer(walk)
  if (ny < 1L) return(x)
  # Draw innovations within each year before accumulating them over time.
  z <- matrix(stats::rnorm(ny * ncol(x)), ny, ncol(x), byrow = walk)
  if (.process_cor(process) && ncol(x) > 1L) {
    scale <- sqrt(1 - rho^2)
    for (a in 2:ncol(x)) z[, a] <- rho * z[, a - 1L] + scale * z[, a]
  }
  eta <- if (length(sd) == 1L) sd * z else sweep(z, 2L, sd, "*")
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
    if (settings$process %in% c("rw", "cor_rw")) rows <- rows - 1L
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
