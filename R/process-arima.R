# Reflection coefficients specify a stationary AR polynomial. For MA,
# reverse the sign to match the plus convention of stats::arima().
.arima_coefficients <- function(raw, ma = FALSE) {
  if (!length(raw)) return(numeric())
  k <- tanh(raw)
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
  coefficient <- function(term, order) {
    if (!order) return(numeric())
    raw <- par[[paste0("raw_", term, "_", tolower(component))]]
    .arima_coefficients(raw[(group - 1L) * order + seq_len(order)], term == "ma")
  }
  list(phi = coefficient("ar", settings$order[1L]), d = settings$order[2L],
       theta = coefficient("ma", settings$order[3L]))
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

# Stationary autocovariances at unit innovation variance. For lags 0,...,p
# solve the Yule-Walker equations. Their right side is the covariance of
# the current MA term with the process at each lag. Later lags recurse.
.arma_covariance <- function(phi, theta, n) {
  "[<-" <- RTMB::ADoverload("[<-")
  p <- length(phi)
  q <- length(theta)
  psi <- numeric(q + 1L)
  psi[1L] <- 1
  for (k in seq_len(q)) {
    j <- seq_len(min(k, p))
    psi[k + 1L] <- theta[k] + if (p) sum(phi[j] * psi[k + 1L - j]) else 0
  }
  ma <- RTMB::ADoverload("c")(1, theta)
  rhs <- numeric(max(n, p + 1L))
  for (k in 0:min(q, length(rhs) - 1L)) {
    j <- seq_len(q + 1L - k)
    rhs[k + 1L] <- sum(ma[k + j] * psi[j])
  }
  if (!p) return(rhs)
  lhs <- diag(p + 1L)
  rows <- seq_len(p + 1L)
  for (k in seq_len(p)) {
    cells <- cbind(rows, abs(rows - 1L - k) + 1L)
    lhs[cells] <- lhs[cells] - phi[k]
  }
  gamma <- rhs
  gamma[rows] <- drop(RTMB::solve(lhs, rhs[rows]))
  for (i in seq_len(max(0L, n - p - 1L)) + p + 1L) {
    gamma[i] <- rhs[i] + sum(phi * gamma[i - seq_len(p)])
  }
  gamma
}

# Durbin-Levinson recursion. Each row gives the exact prediction given
# the available past and its error SD in units of the innovation SD.
# Pure AR models only need a startup calculation for the first p rows.
.arima_filter <- function(arima, n) {
  "[<-" <- RTMB::ADoverload("[<-")
  combine <- RTMB::ADoverload("c")
  phi <- arima$phi
  p <- length(phi)
  startup <- if (length(arima$theta)) n else min(p, n)
  weights <- rep(list(phi), n)
  scale <- rep(1, n)
  if (startup) {
    gamma <- .arma_covariance(phi, arima$theta, startup)
    variance <- gamma[1L]
    b <- numeric()
    for (i in seq_len(startup)) {
      if (i > 1L) {
        cross <- gamma[i]
        if (i > 2L) cross <- cross - sum(b * gamma[(i - 1L):2L])
        k <- cross / variance
        b <- if (i == 2L) k else combine(b - k * rev(b), k)
        variance <- variance * (1 - k^2)
      }
      weights[[i]] <- b
      scale[i] <- sqrt(variance)
    }
  }
  # Express the predictor for differences in terms of past levels.
  if (arima$d) {
    weights <- lapply(weights, function(b) combine(1, -b) + combine(b, 0))
  }
  list(weights = weights, scale = scale)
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
