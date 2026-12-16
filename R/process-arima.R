# Reflection coefficients specify a stationary AR polynomial. For MA,
# reverse the sign to match the plus convention of stats::arima().
.arima_coefficients <- function(raw, ma = FALSE) {
  if (!length(raw)) return(numeric())
  k <- .arima_partial(raw)
  b <- k[1L]
  combine <- RTMB::ADoverload("c")
  for (j in seq_along(k)[-1L]) b <- combine(b - k[j] * rev(b), k[j])
  if (ma) -b else b
}

# Time coefficients can be shared across fleets. The component order is
# common, even when different groups of fleets estimate their own vectors.
.arima_parameters <- function(par, dat, component, group = 1L) {
  settings <- dat[[paste0(component, "_settings")]]
  if (!.is_arima(settings)) return(NULL)
  raw <- function(term, order) {
    if (!order) return(numeric())
    x <- par[[paste0("raw_", term, "_", tolower(component))]]
    x[(group - 1L) * order + seq_len(order)]
  }
  ar <- raw("ar", settings$order[1L])
  ma <- raw("ma", settings$order[3L])
  list(phi = .arima_coefficients(ar), partial = .arima_partial(ar),
       d = settings$order[2L], theta = .arima_coefficients(ma, ma = TRUE))
}

# Report transformed coefficients so their SEs include covariance between
# the fitted reflection coefficients. Keep the same order in tidy_par().
.arima_terms <- function(par) sort(grep("^raw_(ar|ma)_[rnfm]$", names(par), value = TRUE))

.arima_report <- function(par, dat) {
  combine <- RTMB::ADoverload("c")
  out <- numeric()
  for (nm in .arima_terms(par)) {
    component <- toupper(sub(".*_", "", nm))
    ma <- startsWith(nm, "raw_ma")
    k <- dat[[paste0(component, "_settings")]]$order[if (ma) 3L else 1L]
    raw <- par[[nm]]
    for (first in seq.int(1L, length(raw), by = k)) {
      out <- combine(out, .arima_coefficients(raw[first + seq_len(k) - 1L], ma))
    }
  }
  out
}

# A floating-point tanh can round to +/-1 for large optimizer steps.
.arima_partial <- function(raw) tanh(raw) * (1 - .Machine$double.eps)

# For direct density/simulation calls the user gives AR coefficients, not
# partial correlations. Reverse the Durbin-Levinson recursion to recover them.
.ar_partial <- function(phi) {
  "[<-" <- RTMB::ADoverload("[<-")
  k <- phi
  for (j in rev(seq_along(phi)[-1L])) {
    b <- k[seq_len(j - 1L)]
    k[seq_len(j - 1L)] <- (b + k[j] * rev(b)) / (1 - k[j]^2)
  }
  k
}

# Short-history predictors and error SDs for a stationary AR series with
# unit annual innovation variance. Use partial correlations directly so
# a persistent process never requires a nearly singular covariance solve.
.ar_start <- function(arima, n) {
  "[<-" <- RTMB::ADoverload("[<-")
  combine <- RTMB::ADoverload("c")
  k <- arima$partial
  if (is.null(k)) k <- .ar_partial(arima$phi)
  weights <- rep(list(arima$phi), n)
  scale <- rep(1, n)
  b <- numeric()
  for (i in seq_len(min(length(k), n))) {
    weights[[i]] <- b
    b <- if (i == 1L) k[i] else combine(b - k[i] * rev(b), k[i])
  }
  s <- 1
  for (i in rev(seq_along(k))) {
    s <- s / sqrt(1 - k[i]^2)
    if (i <= n) scale[i] <- s
  }
  list(weights = weights, scale = scale)
}

# Write w[t] = v[t] + sum(theta[j] v[t-j]), where v follows the AR part.
# Integrate out the q unobserved values before year one. Each row of V
# represents a past v as a linear combination of q independent standard
# Normals and the observed history of w. Updating this square root of the
# conditional covariance avoids subtracting nearly equal large variances.
.arma_filter <- function(ar, theta, n) {
  "[<-" <- RTMB::ADoverload("[<-")
  q <- length(theta)
  unknown <- seq_len(q)
  states <- max(q, max(lengths(ar$weights)))
  V <- matrix(0, states, q + n)
  previous <- seq_len(states - 1L)
  weights <- vector("list", n)
  scale <- numeric(n)
  for (year in seq_len(q + n)) {
    b <- ar$weights[[year]]
    s <- ar$scale[year]
    pred <- if (length(b)) drop(b %*% V[seq_along(b), , drop = FALSE]) else numeric(q + n)
    if (year <= q) {
      current <- pred
      current[year] <- s
    } else {
      i <- year - q
      history <- q + seq_len(i - 1L)
      pred <- pred + drop(theta %*% V[unknown, , drop = FALSE])
      weights[[i]] <- rev(pred[history])
      h <- pred[unknown]
      r <- sqrt(s^2 + sum(h^2))
      scale[i] <- r
      # Condition v on the new observation. The standardized prediction
      # error has loading h/r on the q unknowns and s/r on the new shock.
      gain <- V[, unknown, drop = FALSE] %*% (h / r)
      V[, unknown] <- V[, unknown, drop = FALSE] - gain %*% t(h / (s + r))
      pred[unknown] <- 0
      pred[year] <- -1
      V <- V - gain %*% t(pred / r)
      current <- -drop(theta %*% V[unknown, , drop = FALSE])
      current[year] <- current[year] + 1
    }
    if (states > 1L) V[previous + 1L, ] <- V[previous, , drop = FALSE]
    V[1L, ] <- current
  }
  list(weights = weights, scale = scale)
}

.arima_filter <- function(arima, n) {
  q <- length(arima$theta)
  filter <- .ar_start(arima, n + q)
  if (q) filter <- .arma_filter(filter, arima$theta, n)
  # Express the predictor for differences in terms of past levels.
  if (arima$d) {
    combine <- RTMB::ADoverload("c")
    filter$weights <- lapply(filter$weights, function(b) combine(1, -b) + combine(b, 0))
  }
  filter
}

.arima_predict <- function(filter, i, x, row) {
  b <- filter$weights[[i]]
  if (!length(b)) return(0)
  lag <- row - seq_along(b)
  if (is.matrix(x)) drop(b %*% x[lag, , drop = FALSE]) else sum(b * x[lag])
}

.arima_errors <- function(x, filter, d) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- if (d) x[-1L, , drop = FALSE] else x
  for (i in seq_len(nrow(out))) {
    out[i, ] <- (x[i + d, ] - .arima_predict(filter, i, x, i + d)) / filter$scale[i]
  }
  out
}

# Fixed numeric coefficients can be checked directly. During fitting the
# transformation above enforces stationarity and invertibility on the tape.
.direct_arima <- function(phi, theta, d) {
  if (length(d) != 1L || !is.numeric(d) || !d %in% 0:1)
    cli::cli_abort("{.arg d} must be 0 or 1.")
  valid <- function(x, sign) {
    if (inherits(x, "advector")) return(TRUE)
    is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) &&
      (!any(x != 0) || all(Mod(polyroot(c(1, sign * x))) > 1))
  }
  if (!valid(phi, -1)) cli::cli_abort("{.arg phi} must define a stationary AR process.")
  if (!valid(theta, 1)) cli::cli_abort("{.arg theta} must define an invertible MA process.")
  if (!inherits(phi, "advector") && !any(phi != 0)) phi <- numeric()
  list(phi = phi, theta = theta, d = as.integer(d))
}

# Check roots on the usual AR and MA polynomial scales. Nearby roots
# can cancel, leaving individual coefficients weakly identified.
.arima_advisories <- function(fit) {
  out <- data.frame(issue = character(), detail = character())
  if (!length(fit$rep$arima_coef)) return(out)
  terms <- fit$fixed_par
  for (component in c("R", "N", "F", "M")) {
    settings <- fit$dat[[paste0(component, "_settings")]]
    if (!.is_arima(settings)) next
    suffix <- tolower(component)
    groups <- if (component == "F") names(.f_cor_parameters(fit$dat, "year")) else "year"
    for (group in groups) {
      label <- paste0(component, if (group != "year") paste0(" (", group, ")"))
      rows <- terms[terms$par %in% paste0(c("phi_", "theta_"), suffix) &
                      startsWith(terms$coef, paste0(group, " lag ")), , drop = FALSE]
      if (!nrow(rows) || !all(is.finite(rows$est))) next
      ar <- polyroot(c(1, -rows$est[startsWith(rows$par, "phi_")]))
      ma <- polyroot(c(1, rows$est[startsWith(rows$par, "theta_")]))
      if (any(Mod(c(ar, ma)) < 1.02)) {
        out <- rbind(out, data.frame(issue = "arima_boundary",
          detail = paste0(label, " has an AR or MA root close to the unit circle. Check forecast uncertainty.")))
      }
      if (length(ar) && length(ma) && any(Mod(outer(ar, ma, "-")) < 0.1)) {
        out <- rbind(out, data.frame(issue = "arima_cancellation",
          detail = paste0(label, " has nearly cancelling AR and MA roots. Try a lower order.")))
      }
      if (any(rows$se > 0.5, na.rm = TRUE)) {
        out <- rbind(out, data.frame(issue = "arima_uncertainty",
          detail = paste0(label, " has an AR or MA coefficient with SE above 0.5. Compare simpler processes.")))
      }
    }
  }
  out
}
