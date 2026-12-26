hake_inputs <- function(inputs, years) {
  inputs <- inputs[!is.na(inputs$year) & inputs$year %in% years, ]
  p <- inputs$measure == "frequency_at_age"
  totals <- stats::ave(inputs$value[p], inputs$observation_id[p], FUN = sum)
  inputs$value[p] <- inputs$value[p] / totals
  inputs$measure[p] <- "proportion_at_age"
  inputs$basis[p] <- "proportion_numbers"
  inputs$unit[p] <- "proportion"
  inputs$notes[p] <- paste(inputs$notes[p], "Translation: native percentages normalized jointly as in SS3; source percentages remain canonical.")
  w <- inputs[inputs$type == "weight" & is.na(inputs$survey), ]
  mat <- inputs[inputs$measure == "maturity_fecundity_at_age", ]
  key <- function(x) paste(x$year, x$age)
  mat$value <- mat$value / w$value[match(key(mat), key(w))]
  mat$value[mat$age < 2] <- 0
  mat$type <- "maturity"
  mat$measure <- "maturity_at_age"
  mat$basis <- mat$unit <- "proportion"
  mat$notes <- "Translation: original maturity-fecundity weight divided by original population weight; source first mature age 2 applied. Female fraction 0.5 supplied separately."
  rbind(
    inputs[inputs$type != "biology", , drop = FALSE],
    mat
  )
}

translate <- function(source) {
  years <- 1975:2024
  ages <- 2:15
  inputs <- hake_inputs(source$inputs, years)
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages,
    maturity_multiplier = .5, assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0
  obs$pop_covariates$M_prior_group <- factor("stock")
  obs$index$q_block <- factor(pmin(obs$index$age, 6))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 1.4),
    F_settings = list(process = "cor_rw"),
    M_settings = list(
      process = "off", mu_form = ~ 0 + iid(M_prior_group, sd = 0.1),
      mu_supplied = ~ I(exp(-1.60944))
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ q_block,
      sd_form = ~ 1,
      sd_supplied = ~ relative_sd,
      q_link = "logit"
    )
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  inputs <- hake_inputs(source$inputs, years)
  w <- inputs[inputs$type == "weight" & is.na(inputs$survey), ]
  mat <- inputs[inputs$type == "maturity" & inputs$measure == "maturity_at_age", ]
  key <- function(x) paste(x$year, x$age)
  comparison_outputs <- source$outputs
  ssb_age <- source$outputs[source$outputs$measure == "numbers_at_age" & source$outputs$year %in% years, ]
  ssb_age$value <- ssb_age$value * 1000 * w$value[match(key(ssb_age), key(w))] *
    .5 * mat$value[match(key(ssb_age), key(mat))]
  ssb_age$type <- "biomass"
  ssb_age$measure <- "mature_biomass_at_age"
  ssb_age$unit <- "t"
  ssb_age$source_type <- "derived_source_output"
  ssb_age$notes <- "Female begin-year mature biomass from marginal posterior median N and supplied deterministic biology; a sum of marginal medians need not equal the median of total SSB. No combined interval reconstructed."
  comparison_outputs <- rbind(comparison_outputs, ssb_age)
  comparison_definitions <- list(
    N = list(
      status = "approximate", definition = "Posterior median N at age, pooling source ages 15-20+",
      reason = "Ages 2-14 retain marginal medians; the 15+ sum of marginal medians is not necessarily the posterior median of pooled N."
    ),
    abundance = list(
      status = "approximate", definition = "Sum of marginal median N over modeled ages",
      reason = "Joint posterior draws unavailable; not a native posterior median of total abundance."
    ),
    biomass = list(
      status = "approximate", definition = "Sum of marginal biomass medians over modeled ages",
      reason = "A sum of age-specific posterior medians need not be the posterior median of aggregate biomass."
    ),
    B = list(
      status = "approximate", definition = "Marginal median biomass at age, pooling source ages 15-20+",
      reason = "The 15+ sum of marginal medians is not necessarily the median of pooled biomass."
    ),
    ssb = list(
      status = "approximate", definition = "Modeled-age female begin-year mature biomass from marginal N medians",
      reason = "Native posterior median SSB and its 95% credible interval remain separate; derived sums have no reconstructed uncertainty."
    ),
    recruitment = list(
      status = "matched", definition = "Age-2 entry from official N in the same calendar year",
      reason = "Native recruitment is age 0; comparison uses marginal posterior median N at age 2."
    )
  )
  list(comparison_outputs = comparison_outputs, comparison_definitions = comparison_definitions)
}
