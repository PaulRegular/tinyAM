translate <- function(source) {
  years <- 1990:2023
  ages <- 2:25
  survey <- "GOA bottom trawl survey"
  inputs <- source$inputs
  inputs <- inputs[inputs$measure != "proportion_at_length", ]
  # Use the model population weights; preserve supporting survey/fishery weights separately.
  population_weight <- inputs$type == "weight" & (is.na(inputs$survey) | inputs$survey == "")
  population_weights <- inputs[population_weight, ]
  maturity <- source$outputs[source$outputs$type == "biology" &
    source$outputs$measure == "maturity_at_age" & source$outputs$year == 1961, ]
  template <- inputs[which(population_weight)[1], ]
  maturity_rows <- template[rep(1, nrow(maturity)), ]
  maturity_rows$type <- "maturity"
  maturity_rows$measure <- "maturity_at_age"
  maturity_rows$basis <- "proportion"
  maturity_rows$age <- maturity$age
  maturity_rows$value <- maturity$value
  maturity_rows$unit <- "proportion"
  maturity_rows$source_reference <- maturity$source_reference
  maturity_rows$transformation <- "Official fitted female maturity ogive used as a fixed biological plug-in; its uncertainty is not propagated."
  inputs <- rbind(inputs, maturity_rows)
  catch_weight <- inputs$type == "catch_weight"
  inputs$season[catch_weight] <- "annual"
  inputs <- rbind(inputs[!catch_weight, ], .translation_repeat_biology(
    inputs[catch_weight, ], years, NULL, "Catch weights"))
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, weight_survey = "", maturity_multiplier = 0.5,
    sampling_times = stats::setNames(0, survey), assumptions = source$assumptions)
  # Preserve ages 26–29+ for tinyAM's internal plus-group biology.
  older_weight <- .translation_repeat_biology(population_weights[population_weights$age > max(ages), ],
    years, NULL, "Older population weights")
  if (nrow(older_weight)) {
    obs$weight <- rbind(obs$weight, data.frame(year = older_weight$year,
      age = older_weight$age, obs = older_weight$value / 1000, unit = "kg"))
    older_maturity <- .translation_repeat_biology(maturity_rows[maturity_rows$age > max(ages), ],
      years, NULL, "Older maturity")
    obs$maturity <- rbind(obs$maturity, data.frame(year = older_maturity$year,
      age = older_maturity$age, obs = older_maturity$value * 0.5))
    older <- older_weight[c("year", "age")]
    obs$catch <- rbind(obs$catch, transform(older, obs = NA_real_, unit = "thousand fish"))
    obs$pop_covariates <- rbind(obs$pop_covariates, older)
  }
  N_settings <- list(process = "off", init = "free")
  R_settings <- list(process = "iid", mu_form = ~1)
  F_settings <- list(process = "off", mu_form = ~ logistic(age) + rw(year), mean_ages = 5:15)
  obs$pop_covariates$M_prior_group <- 1L
  M_settings <- list(
    process = "off", mu_supplied = ~ I(0.0614),
    mu_form = ~ 0 + iid(M_prior_group, sd = 0.1)
  )
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~logistic(age), sd_form = ~1)

  list(
    data = obs, years = years, ages = ages, N_settings = N_settings,
    R_settings = R_settings, F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  # Match the native Model 20.1 age-specific point estimates to the historical
  # point series, excluding overlapping Table 9.8 medians and executive summaries.
  comparison_outputs <- subset(
    source$outputs,
    !(type == "biomass" & measure %in% c("SSB", "total_biomass") |
        type == "recruitment" & measure == "recruitment") |
      endsWith(source_reference, "/processed/bio_rec_f.csv")
  )
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(
    N = list(status = "approximate", reason = "Observed age compositions include age error; tinyAM treats their bins as population ages."),
    ssb = list(status = "approximate", reason = "Fitted maturity is a plug-in and plus-group biology is approximated; native SSB changes timing in 2023."))
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
