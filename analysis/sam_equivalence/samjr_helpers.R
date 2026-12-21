# Analysis-only conversion and checks. Never used by package likelihood code.
samjr_setup <- function(sam_library = Sys.getenv("SAM_LIBRARY")) {
  if (nzchar(sam_library)) .libPaths(c(normalizePath(sam_library, mustWork = TRUE), .libPaths()))
  library(stockassessment)
  # Some installations omit the Git revision. Compare the models in either case.
  sam <- utils::packageDescription("stockassessment")
  revision <- if (is.null(sam$RemoteSha)) "unknown" else sam$RemoteSha
  message("Using stockassessment ", sam$Version, " (revision ", substr(revision, 1, 8), ")")
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
  invisible(revision)
}

samjr_fixture_hash <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  while (length(lines) && !nzchar(tail(lines, 1L))) lines <- head(lines, -1L)
  path <- tempfile(); on.exit(unlink(path))
  writeBin(charToRaw(enc2utf8(paste0(paste(lines, collapse = "\n"), "\n"))), path)
  unname(tools::md5sum(path))
}

samjr_fixture <- function(case, folder) {
  pin <- "0384774a3f2f8ec3dc3330375998bd73ef6bbe7c"
  files <- c("cn.dat", "cw.dat", "dw.dat", "lf.dat", "lw.dat", "mo.dat", "nm.dat", "pf.dat", "pm.dat", "sw.dat", "survey.dat", "script.R")
  if (case %in% c("nscodXtraSd", "codIN3Ben")) files <- c(files, "model.cfg")
  if (case == "nscodXtraSd") files <- c(files, "model2.cfg")
  if (case %in% c("nscodXtraSd", "codIN3Ben", "nscodcovar")) files <- c(files, "res.EXP")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  urls <- paste0("https://raw.githubusercontent.com/fishfollower/samjr/", pin, "/testmore/", case, "/", files)
  for (i in seq_along(files)) if (!file.exists(file.path(folder, files[i]))) {
    utils::download.file(urls[i], file.path(folder, files[i]), mode = "wb", quiet = TRUE)
  }
  manifest <- read.csv("analysis/sam_equivalence/fixtures.csv", stringsAsFactors = FALSE)
  expected <- manifest$canonical_md5[match(paste(case, files, sep = "/"), manifest$path)]
  actual <- vapply(file.path(folder, files), samjr_fixture_hash, character(1))
  stopifnot(!anyNA(expected), identical(unname(actual), expected))
  write.csv(data.frame(file = files, url = urls,
    md5 = unname(tools::md5sum(file.path(folder, files)))), file.path(folder, "provenance.csv"), row.names = FALSE)
}

samjr_inputs <- function(native) {
  src <- native$data; cf <- native$conf
  cor_type <- as.character(cf$obsCorStruct)
  stopifnot(cf$stockRecruitmentModelCode == 0, cf$noScaledYears == 0,
    cf$initState == 0, all(cf$logNMeanAssumption == 0),
    all(cor_type %in% c("ID", "AR")), all(is.na(src$idxCor)),
    all(as.vector(src$propF) == as.vector(src$propM)),
    cf$stockWeightModel == 0, cf$catchWeightModel == 0, cf$matureModel == 0,
    cf$mortalityModel == 0, all(cf$fracMixN == 0), cf$fracMixF == 0,
    all(cf$fracMixObs == 0), all(is.finite(src$logobs) | is.na(src$logobs)))
  years <- as.integer(src$years); ages <- cf$minAge:cf$maxAge
  grid <- expand.grid(year = years, age = ages)
  aux <- as.data.frame(src$aux); names(aux)[1:3] <- c("year", "fleet", "age")
  key <- function(v) factor(ifelse(v < 0, NA, paste0("K", v)))
  catches <- aux$fleet == 1L
  j <- match(paste(grid$year, grid$age), paste(aux$year[catches], aux$age[catches]))
  catch <- transform(grid, obs = exp(src$logobs[catches])[j], unit = "thousand fish")
  catch$sd_key <- key(cf$keyVarObs[1L, match(catch$age, ages)])
  catch$extra <- 0
  if (nrow(cf$keyXtraSd)) {
    extra <- cf$keyXtraSd
    stopifnot(all(extra[, 1L] == 1), length(unique(extra[, 4L])) == 1L)
    catch$extra <- as.integer(paste(catch$year, catch$age) %in% paste(extra[, 2L], extra[, 3L]))
  }
  i <- which(!catches); ia <- match(aux$age[i], ages)
  index <- data.frame(year = aux$year[i], age = aux$age[i],
    survey = paste0("Survey ", aux$fleet[i] - 1L), obs = exp(src$logobs[i]),
    samp_time = src$sampleTimes[aux$fleet[i]])
  cells <- cbind(aux$fleet[i], ia)
  index$q_key <- key(cf$keyLogFpar[cells]); index$sd_key <- key(cf$keyVarObs[cells])
  stopifnot(all(cf$keyQpow[cells] < 0), all(cf$predVarObsLink[!is.na(cf$predVarObsLink)] < 0))
  index$relative_sd <- ifelse(is.finite(src$weight[i]), 1 / sqrt(src$weight[i]), 1)
  weights <- matrix(src$catchMeanWeight, nrow = dim(src$catchMeanWeight)[1L])
  if (nrow(weights) == length(years) - 1L) {
    stopifnot(!any(aux$year[catches] == max(years)))
    # Survey-only final year: padding is unused by fitting; never compare its yield.
    weights <- rbind(weights, weights[nrow(weights), ])
  }
  stopifnot(identical(dim(weights), dim(src$stockMeanWeight)))
  weight <- rbind(transform(grid, obs = as.vector(src$stockMeanWeight), unit = "kg", type = "stock"),
    transform(grid, obs = as.vector(weights), unit = "kg", type = "catch"))
  maturity <- transform(grid, obs = as.vector(src$propMat), spawn_time = as.vector(src$propF))
  n_keys <- cf$keyVarLogN; n_keys[1L] <- n_keys[2L]
  f_keys <- cf$keyVarF[1L, ]; f_states <- cf$keyLogFsta[1L, ]
  active <- which(f_states >= 0)
  stopifnot(identical(as.integer(active), seq.int(min(active), length(ages))))
  blocks <- rle(f_states[active])
  stopifnot(!anyDuplicated(blocks$values))
  starts <- ages[active[c(1L, head(cumsum(blocks$lengths), -1L) + 1L)]]
  breaks <- if (identical(as.numeric(f_states), seq_along(ages) - 1 + 0)) NULL else c(starts, max(ages) + 1L)
  pop <- transform(grid, M = as.vector(src$natMor), N_sd_key = key(n_keys[match(age, ages)]))
  catch$F_sd_key <- key(f_keys[match(catch$age, ages)])
  obs <- list(catch = catch, index = index, weight = weight, maturity = maturity, pop_covariates = pop)
  catch_form <- if (length(unique(stats::na.omit(catch$sd_key))) == 1L) ~1 else ~0 + sd_key
  if (any(catch$extra != 0)) catch_form <- update(catch_form, ~. + extra)
  settings <- list(N_settings = list(process = "iid", init = "latent",
      sd_form = if (length(unique(n_keys[-1L])) == 1L) ~1 else ~0 + N_sd_key),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = c(list(process = if (cf$corFlag == 0) "rw" else "cor_rw",
      mu_form = NULL, sd_form = if (length(unique(f_keys[active])) == 1L) ~1 else ~0 + F_sd_key,
      mean_ages = seq(cf$fbarRange[1], cf$fbarRange[2])),
      if (!is.null(breaks)) list(age_breaks = breaks)),
    M_settings = list(process = "off", mu_supplied = ~M),
    catch_settings = list(sd_form = catch_form),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + sd_key, sd_supplied = ~relative_sd))
  ar <- which(cor_type == "AR")
  if (length(ar)) {
    # The pinned covariance case has one survey with a common adjacent-age key.
    # Stop before translating irregular lattices, supplied matrices or other AR layouts.
    stopifnot(length(ar) == 1L, ar > 1L, length(native$pl$transfIRARdist) == 1L)
    survey_ages <- sort(unique(aux$age[aux$fleet == ar]))
    stopifnot(length(survey_ages) >= 3L, all(diff(survey_ages) == 1L),
      all(cf$keyCorObs[ar, match(head(survey_ages, -1L), ages)] == 0L))
    settings$index_settings$cor_str <- setNames("ar1", paste0("Survey ", ar - 1L))
  }
  list(obs = obs, settings = settings, years = years, ages = ages, aux = aux)
}

samjr_parameters <- function(native, dat) {
  par <- make_par(dat); cf <- native$conf
  key <- function(x) as.integer(sub(".*K", "", x)) + 1L
  par$log_r0 <- native$pl$logN[1L, 1L]; par$log_n0[] <- native$pl$logN[-1L, 1L]
  par$log_r[] <- native$pl$logN[1L, -1L]; par$log_n[] <- t(native$pl$logN[-1L, -1L])
  par$log_f[] <- t(native$pl$logF)
  par$log_sd_r <- native$pl$logSdLogN[1L]
  for (component in c("N", "F")) {
    name <- dat$process_sd[[component]]$parameter
    source <- if (component == "N") "logSdLogN" else "logSdLogFsta"
    indices <- if (dat$process_sd[[component]]$default) {
      if (component == "N") cf$keyVarLogN[2L] + 1L else cf$keyVarF[1L, which(cf$keyLogFsta[1L, ] >= 0)[1L]] + 1L
    } else key(names(par[[name]]))
    par[[name]][] <- native$pl[[source]][indices]
  }
  if (cf$corFlag == 2) par$atanh_rho_f <- native$pl$itrans_rho[1L]
  if (length(par$logit_rho_obs)) {
    par$logit_rho_obs[] <- qlogis(0.5^exp(native$pl$transfIRARdist))
  }
  par$log_q[] <- native$pl$logFpar[key(names(par$log_q))]
  for (name in c("log_sd_catch", "log_sd_index")) {
    grouped <- grepl("K", names(par[[name]]))
    par[[name]][grouped] <- native$pl$logSdLogObs[key(names(par[[name]])[grouped])]
    intercept <- names(par[[name]]) == "(Intercept)"
    if (any(intercept)) par[[name]][intercept] <- native$pl$logSdLogObs[cf$keyVarObs[1L, 1L] + 1L]
    extra <- names(par[[name]]) == "extra"
    if (any(extra)) par[[name]][extra] <- native$pl$logXtraSd
  }
  par
}

# SAM uses log lattice distance; tinyAM uses logit adjacent-age correlation.
samjr_rho_distance <- function(logit) log(-log(plogis(logit)) / log(2))

samjr_rho_distance_derivatives <- function(logit) {
  rho <- as.numeric(plogis(logit))
  ratio <- (1 - rho) / -log(rho)
  c(first = -ratio, second = rho * ratio - ratio^2)
}

samjr_dense_observation_nll <- function(dat, report, correlation, survey) {
  # Independent reference for tinyAM's Markov likelihood, including age gaps.
  obs <- dat$obs_map[dat$is_observed, ]
  error <- dat$observed - report$log_pred[dat$is_observed]
  sd <- report$sd_obs[dat$is_observed]
  blocks <- split(seq_len(nrow(obs)), paste(obs$type, obs$survey, obs$year))
  sum(vapply(blocks, function(i) {
    R <- if (obs$type[i[1L]] == "index" && obs$survey[i[1L]] == survey) {
      correlation^abs(outer(obs$age[i], obs$age[i], `-`))
    } else diag(length(i))
    upper <- chol(R * tcrossprod(sd[i]))
    z <- forwardsolve(t(upper), error[i])
    sum(log(diag(upper))) + (sum(z^2) + length(i) * log(2 * pi)) / 2
  }, numeric(1)))
}

# SAM stores ages in rows. Match both axes before pairing the estimates.
samjr_abundance <- function(native, fit, label, test, terminal) {
  years <- as.integer(native$data$years)
  ages <- native$conf$minAge:native$conf$maxAge
  sam_N <- exp(t(native$pl$logN))
  tiny_N <- fit$rep$N
  stopifnot(max(years) == terminal, identical(dim(sam_N), dim(tiny_N)),
    identical(years, as.integer(rownames(tiny_N))),
    identical(ages, as.integer(colnames(tiny_N))))
  data.frame(expand.grid(year = years, age = ages, KEEP.OUT.ATTRS = FALSE),
    case = label, test = test, SAM = as.vector(sam_N), tinyAM = as.vector(tiny_N))
}

# Keep warnings and errors beside the fits so the batch can finish other cases.
samjr_attempt <- function(expr, folder, failure = "failure.txt", append = FALSE) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  warnings <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
  }), error = identity)
  log <- file.path(folder, "warnings.txt")
  if (append && file.exists(log)) warnings <- c(readLines(log), warnings)
  writeLines(unique(warnings), log)
  path <- file.path(folder, failure)
  if (inherits(value, "error")) {
    writeLines(conditionMessage(value), path)
    message(path, ": ", conditionMessage(value))
  } else unlink(path)
  value
}

# Run the same RStudio sections in a fresh function environment for each fit.
samjr_compare <- function(native, label) {
  samjr_batch <- TRUE
  source("analysis/sam_equivalence/check_samjr.R", local = TRUE)
  result
}
