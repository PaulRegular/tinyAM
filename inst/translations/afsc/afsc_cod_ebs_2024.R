# Eastern Bering Sea Pacific cod, AFSC 2024, Model 24.1.
translate <- function(source) {
  years <- 2000:2023
  ages <- 1:12
  inputs <- source$inputs

  key <- .ebs_cod_age_key(inputs)
  lengths <- as.numeric(rownames(key))

  # Convert annual catch-at-length to numbers-at-age using the pooled key.
  length_obs <- inputs[
    inputs$type == "catch" & inputs$measure == "proportion_at_length" &
      inputs$year %in% years, , drop = FALSE
  ]
  catch <- lapply(split(length_obs, length_obs$year), function(z) {
    z <- z[order(z$length_bin), , drop = FALSE]
    p <- z$value / sum(z$value)
    covered <- z$length_bin %in% lengths
    weight <- 5.40706e-6 * (z$length_bin + 2.5)^3.19601
    biomass <- inputs$value[
      inputs$type == "catch" & inputs$measure == "total_biomass" &
        inputs$year == z$year[1]
    ]
    stopifnot(length(biomass) == 1L, sum(p * weight) > 0)

    numbers <- biomass * 1000 / sum(p * weight)
    age_p <- as.numeric(p[covered] %*%
      key[as.character(z$length_bin[covered]), , drop = FALSE])
    out <- z[rep(1L, 13L), , drop = FALSE]
    out$age <- 0:12
    out$value <- numbers * age_p
    out$measure <- "numbers_at_age"
    out$basis <- "numbers"
    out$unit <- "fish"
    out$notes <- paste(
      "Translation: pooled supplied-N-weighted empirical fishery age-length key;",
      "uncovered number fraction", signif(1 - sum(p[covered]), 5),
      "left unallocated. Total numbers use original fixed weight-length relation",
      "at 5-cm bin midpoints."
    )
    out
  })
  catch <- do.call(rbind, catch)

  # Retain only active survey marginal-age observations, allocated from VAST total N.
  survey <- inputs[
    inputs$type == "index" & inputs$measure == "proportion_at_age" &
      grepl("^Active", inputs$notes) & inputs$year %in% years, ,
    drop = FALSE
  ]
  survey$value <- survey$value / stats::ave(survey$value, survey$observation_id, FUN = sum)
  total <- inputs[inputs$type == "index" & inputs$measure == "total_numbers", ]
  survey$value <- survey$value * total$value[match(survey$year, total$year)] * 1000
  survey$measure <- "numbers_at_age"
  survey$basis <- "numbers"
  survey$unit <- "fish"
  survey$notes <- paste(
    "Translation: active marginal survey number proportions times original VAST",
    "total abundance; no fitted parameter adjusts observations."
  )

  # Fixed plug-in biology reconstructed from the source's fitted outputs.
  states <- .ebs_cod_biology(source$outputs, years)
  n <- states$numbers
  w <- states$weight
  mat <- states$maturity
  biology <- lapply(split(seq_len(nrow(n)), paste(n$year, pmin(n$age, 12))), function(j) {
    out <- inputs[rep(which(inputs$type == "M")[1], 2L), ]
    out$year <- n$year[j[1]]
    out$year_basis <- "calendar_year"
    out$age <- min(n$age[j])
    out$type <- c("weight", "maturity")
    out$measure <- c("weight_at_age", "maturity_at_age")
    out$value <- c(
      stats::weighted.mean(w$value[j], n$value[j]),
      stats::weighted.mean(mat[j], n$value[j] * w$value[j])
    )
    out$unit <- c("kg/fish", "proportion")
    out$basis <- c("kg_per_fish", "proportion")
    out$source_type <- "derived_source_output"
    out$notes <- paste(
      "Translation only: fitted population weights; maturity proxy from",
      "weight-equivalent length, not official integrated maturity.",
      "Age-12+ biology weighted by official N; no fitted states used",
      "to allocate source observations."
    )
    out
  })
  biology <- do.call(rbind, biology)

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    rbind(catch, survey, biology, inputs[inputs$type == "M", ]),
    years = years,
    ages = ages,
    maturity_multiplier = 0.5,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ logistic(age) + rw(year),
      sd_form = ~ 1
    )
  )
}

comparison <- function(source, spec) {
  states <- .ebs_cod_biology(source$outputs, spec$years)
  ssb_age <- states$numbers
  ssb_age$value <- ssb_age$value * states$weight$value * 0.5 * states$maturity
  ssb_age$se <- ssb_age$lwr <- ssb_age$upr <- NA_real_
  ssb_age <- .afsc_mature_biomass(ssb_age, paste(
    "Common-definition female January biomass using weight-derived maturity proxy;",
    "not official length-integrated female SSB. Thousand fish times kg gives tonnes."
  ))
  comparison_outputs <- rbind(source$outputs, ssb_age)

  comparison_definitions <- list(
    F = list(
      status = "approximate",
      definition = "F from beginning/midyear official N, pooled at age 12+",
      reason = "Rounded N limits precision; tail F is N-weighted, without covariance."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Population-weighted mean of recovered F",
      reason = "Derived from rounded beginning/midyear N; not native apical F."
    ),
    ssb = list(
      status = "approximate",
      definition = "Common-age female biomass with shared maturity proxy",
      reason = "Original maturity integrates over length; native female SSB and reported SD remain separate."
    ),
    recruitment = list(
      status = "matched",
      definition = "Same-calendar-year age-1 entry from official N",
      reason = "Native recruitment is age 0."
    )
  )

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}

# The age samples are inactive in the source likelihood. They provide
# an empirical allocation of observed lengths to ages for tinyAM.
.ebs_cod_age_key <- function(inputs) {
  key_rows <- inputs[
    inputs$type == "catch" & inputs$measure == "conditional_proportion_at_age", ,
    drop = FALSE
  ]
  lengths <- sort(unique(key_rows$length_bin_lower))
  key <- matrix(0, length(lengths), 13, dimnames = list(lengths, 0:12))

  for (bin in lengths) {
    z <- key_rows[key_rows$length_bin_lower == bin, , drop = FALSE]
    z$value <- z$value / stats::ave(z$value, z$observation_id, FUN = sum)
    count <- tapply(z$value * z$sample_size, z$age, sum)
    key[as.character(bin), ] <- count[as.character(0:12)] / sum(count)
  }
  key
}

# Use the same maturity proxy for the model and the SSB comparison.
.ebs_cod_biology <- function(outputs, years) {
  state_key <- function(z) paste(z$year, z$age)
  n <- outputs[outputs$measure == "numbers_at_age" & outputs$year %in% years, ]
  w <- outputs[outputs$measure == "weight_at_age" & outputs$year %in% years, ]
  w <- w[match(state_key(n), state_key(w)), ]
  mat <- stats::plogis(0.132 * ((w$value / 5.40706e-6)^(1 / 3.19601) - 58))
  mat[n$age < 1] <- 0
  list(numbers = n, weight = w, maturity = mat)
}
