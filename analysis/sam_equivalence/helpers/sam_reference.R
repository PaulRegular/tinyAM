# Saved comparisons use the independently optimized tinyAM fit in both dashboards.
read_sam_comparison <- function(folder, script) {
  path <- file.path(folder, "comparison.rds")
  if (!file.exists(path)) {
    cli::cli_abort(c("Missing {.file {path}}.", i = "Run {.file {script}} for this model first."))
  }
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(x) || !inherits(x$fit, "tam_fit") || !inherits(x$native, "sam") ||
      !isTRUE(x$fit$is_converged) || !is.null(x$fit$refit_args$start_par)) {
    cli::cli_abort(c("Cannot use {.file {path}} for the comparison.",
      i = "Rerun {.file {script}} to save a converged fit from tinyAM defaults."))
  }
  x
}

# Match the reader's survey labels to SAM fleets in their original order.
# Use the observation keys and measurements from tinyAM and predictions from SAM.
sam_observations <- function(fit, sam, surveys, N, Z) {
  cf <- sam$conf
  aux <- as.data.frame(sam$data$aux)
  names(aux)[1:3] <- c("year", "fleet", "age")
  keys <- paste(aux$year, aux$fleet, aux$age)
  obs <- fit$dat$obs[c("catch", "index")]
  for (type in names(obs)) {
    d <- obs[[type]]
    fleet <- if (type == "catch") 1L else match(d$survey, surveys) + 1L
    age <- d$age - cf$minAge + 1L
    cell <- cbind(fleet, age)
    i <- match(paste(d$year, fleet, d$age), keys)
    stopifnot(!anyNA(fleet), all(!is.na(i) | is.na(d$obs)))
    d$pred <- exp(sam$rep$predObs[i])
    d$sd <- exp(sam$pl$logSdLogObs[cf$keyVarObs[cell] + 1L])
    weight <- sam$data$weight[i]
    d$sd <- d$sd / sqrt(ifelse(is.finite(weight), weight, 1))
    if (type == "catch") {
      d$pred[cf$keyLogFsta[1L, age] < 0] <- 0
      extra <- cf$keyXtraSd
      if (nrow(extra)) {
        j <- match(paste(d$year, d$age), paste(extra[, 2L], extra[, 3L]))
        k <- extra[j[!is.na(j)], 4L] + 1L
        d$sd[!is.na(j)] <- d$sd[!is.na(j)] * exp(sam$pl$logXtraSd[k])
      }
    } else {
      q_key <- cf$keyLogFpar[cell] + 1L
      q <- exp(sam$pl$logFpar[q_key])
      se <- sam$plsd$logFpar[q_key]
      d$q_unit <- NA_character_
      if (length(sam$pl$logQpow)) {
        # Haddock has uncertainty for baseline q only. Effective q varies with abundance.
        coord <- cbind(match(d$year, sam$data$years), age)
        A <- N[coord] * exp(-d$samp_time * Z[coord])
        power_key <- cf$keyQpow[cell] + 1L
        d$q_power <- 1
        d$q_power[power_key > 0L] <- exp(sam$pl$logQpow[power_key[power_key > 0L]])
        d$q <- d$pred / A
        stopifnot(max(abs(log(d$pred) - log(q) - d$q_power * log(A))) < 1e-8)
        d$q_se <- d$q_lwr <- d$q_upr <- NA_real_
        d$q_se_scale <- d$q_base_unit <- NA_character_
        d$q_base <- q
        d$q_base_se <- se
        d$q_base_se_scale <- "log"
        d$q_base_lwr <- q * exp(-qnorm(.975) * se)
        d$q_base_upr <- q * exp(qnorm(.975) * se)
      } else {
        d$q <- q
        d$q_se <- se
        d$q_se_scale <- "log"
        d$q_lwr <- q * exp(-qnorm(.975) * se)
        d$q_upr <- q * exp(qnorm(.975) * se)
      }
    }
    d$std_res <- ifelse(is.finite(d$obs) & d$obs > 0, (log(d$obs) - log(d$pred)) / d$sd, NA_real_)
    d$osa_res <- NA_real_
    obs[[type]] <- d
  }
  obs
}

# All six comparisons have one fishery and start-of-year spawning.
sam_reference <- function(fit, sam, surveys) {
  src <- sam$data
  years <- as.integer(src$years)
  ages <- sam$conf$minAge:sam$conf$maxAge
  grid <- expand.grid(year = years, age = ages)
  N <- t(exp(sam$pl$logN))
  M <- src$natMor
  W <- src$stockMeanWeight
  stopifnot(identical(dim(N), dim(M)), all(src$propF == 0), all(src$propM == 0),
    all(range(fit$dat$F_settings$mean_ages) == sam$conf$fbarRange))

  # SAM shares some F states between ages and marks unfished ages with -1.
  key <- sam$conf$keyLogFsta[1L, ] + 1L
  F <- Fse <- matrix(0, length(years), length(ages))
  F[, key > 0L] <- t(exp(sam$pl$logF[key[key > 0L], , drop = FALSE]))
  Fse[, key > 0L] <- t(sam$plsd$logF[key[key > 0L], , drop = FALSE])
  Z <- F + M
  S <- N * W * src$propMat
  # Leave catch weights missing in survey-only years.
  WC <- src$catchMeanWeight[, , 1L]
  if (nrow(WC) < length(years)) WC <- rbind(WC, rep(NA_real_, length(ages)))
  obs <- sam_observations(fit, sam, surveys, N, Z)
  catch <- obs$catch
  catch_w <- WC[cbind(match(catch$year, years), match(catch$age, ages))]
  sum_catch <- function(values) vapply(years, function(y) sum(values[catch$year == y]), numeric(1))
  mean_rate <- function(rate, selected) {
    j <- match(selected, ages)
    rowSums(rate[, j, drop = FALSE] * N[, j, drop = FALSE]) / rowSums(N[, j, drop = FALSE])
  }

  estimates <- function(value, unit, se = NULL) {
    d <- if (is.matrix(value)) grid else data.frame(year = years)
    d$est <- as.vector(value)
    d$unit <- unit
    d$is_proj <- FALSE
    if (!is.null(se)) {
      d$se <- as.vector(se)
      d$se_scale <- ifelse(d$est == 0, "reported", "log")
      d$lwr <- d$est * exp(-qnorm(.975) * d$se)
      d$upr <- d$est * exp(qnorm(.975) * d$se)
    }
    d
  }
  report <- summary(sam$sdrep, "report")
  reported <- function(name, unit) {
    a <- report[rownames(report) == name, , drop = FALSE]
    stopifnot(nrow(a) > 0L, nrow(a) <= length(years))
    value <- se <- rep(NA_real_, length(years))
    value[seq_len(nrow(a))] <- exp(a[, 1L])
    se[seq_len(nrow(a))] <- a[, 2L]
    estimates(value, unit, se)
  }
  pop <- list(
    N = estimates(N, "thousand fish", t(sam$plsd$logN)),
    F = estimates(F, "per year", Fse), M = estimates(M, "per year"), Z = estimates(Z, "per year"),
    W = estimates(W, "kg"), W_catch = estimates(WC, "kg"),
    B = estimates(N * W, "tonnes"), S = estimates(S, "tonnes"),
    abundance = estimates(rowSums(N), "thousand fish"),
    biomass = reported("logtsb", "tonnes"), ssb = reported("logssb", "tonnes"),
    recruitment = reported("logR", "thousand fish"),
    F_bar = estimates(mean_rate(F, fit$dat$F_settings$mean_ages), "per year"),
    M_bar = estimates(mean_rate(M, fit$dat$M_settings$mean_ages), "per year"),
    total_catch_pred = estimates(sum_catch(catch$pred), "thousand fish"),
    total_catch = estimates(sum_catch(catch$obs), "thousand fish"),
    total_yield_pred = reported("logCatch", "tonnes"),
    total_yield = estimates(sum_catch(catch$obs * catch_w), "tonnes")
  )
  pop$ssb$definition <- "Start-of-year mature biomass"
  pop$F_bar$definition <- paste("Abundance-weighted F over ages", paste(sam$conf$fbarRange, collapse = "\u2013"))
  pop$M_bar$definition <- "Abundance-weighted M over the tinyAM selected mean ages."
  stopifnot(max(abs(pop$ssb$est - rowSums(S))) < 1e-6,
    max(abs(pop$recruitment$est - N[, 1L])) < 1e-5)
  structure(list(dat = list(obs = fit$dat$obs, years = years, ages = ages, is_proj = rep(FALSE, length(years))),
    pop = pop, obs_pred = obs, fixed_par = fit$fixed_par[FALSE, ], random_par = list()),
    class = c("tam_ref", "list"))
}
