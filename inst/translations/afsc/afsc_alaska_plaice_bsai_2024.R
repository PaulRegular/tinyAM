# Alaska plaice, AFSC 2024, Model 24.1b.
translate <- function(source) {
  years <- 2000:2023
  ages <- 5:25
  inputs <- source$inputs
  outputs <- source$outputs
  weights <- outputs[outputs$measure == "weight_at_age", ]
  observations <- .plaice_observations(inputs, outputs)

  biology <- inputs[inputs$type == "M" & inputs$sex == "female", ]
  biology$sex <- "combined"
  wf <- weights$value[weights$sex == "female"] / 1000
  wm <- weights$value[weights$sex == "male"] / 1000
  mat <- inputs$value[inputs$type == "maturity"]
  stock_weight <- maturity <- biology
  stock_weight$type <- "weight"
  stock_weight$measure <- "weight_at_age"
  stock_weight$basis <- "kg_per_fish"
  stock_weight$unit <- "kg/fish"
  stock_weight$value <- (wf + wm) / 2
  stock_weight$notes <- "Translation: equal-sex average of computed beginning-year weights."
  maturity$type <- "maturity"
  maturity$measure <- "maturity_at_age"
  maturity$basis <- maturity$unit <- "proportion"
  maturity$value <- mat * wf / (wf + wm)
  maturity$notes <- "Translation: effective female maturity for equal abundance of the sexes; weight times maturity equals half female weight times female maturity."
  obs <- .database_to_tam_obs(source$assessment$assessment_id,
    rbind(observations, biology, stock_weight, maturity), years = years, ages = ages,
    assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(process = "rw"),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + logistic(age), sd_form = ~ 1)
  )
}

comparison <- function(source, spec) {
  inputs <- source$inputs
  outputs <- source$outputs
  weights <- outputs[outputs$measure == "weight_at_age", ]
  mat <- inputs$value[inputs$type == "maturity"]
  female_ages <- inputs$age[inputs$type == "M" & inputs$sex == "female"]

  n <- outputs[outputs$measure == "numbers_at_age", ]
  f <- outputs[outputs$measure == "fishing_mortality_at_age", ]
  f$value <- f$value * n$value[match(paste(f$sex, f$year, f$age), paste(n$sex, n$year, n$age))]
  pooled_n <- stats::aggregate(value ~ year + age, n, sum)
  pooled_f <- stats::aggregate(value ~ year + age, f, sum)
  pooled_f$value <- pooled_f$value / pooled_n$value
  pool <- function(x, template) {
    z <- template[template$sex == "female", ]
    z$value <- x$value[match(paste(z$year, z$age), paste(x$year, x$age))]
    z$sex <- "combined"
    z$se <- z$lwr <- z$upr <- NA_real_
    z$source_type <- "derived_source_output"
    z$notes <- "Translation comparison: sum female/male N; mortality is weighted by native N. No covariance or pooled uncertainty available."
    z
  }
  ssb_age <- n[n$sex == "female", ]
  ssb_age$value <- ssb_age$value * weights$value[match(.sex_age(ssb_age), .sex_age(weights))] *
    mat[match(ssb_age$age, female_ages)]
  ssb_age$sex <- "combined"
  ssb_age <- .afsc_mature_biomass(ssb_age,
    "January 1 female mature biomass from sex-specific official N, computed weight and original maturity; no uncertainty reconstructed.")
  comparison_outputs <- rbind(outputs[!outputs$measure %in% c("numbers_at_age", "fishing_mortality_at_age"), ],
    pool(pooled_n, n), pool(pooled_f, f), ssb_age)
  comparison_definitions <- list(ssb = list(status = "approximate",
    definition = "January 1 female mature biomass at modeled ages",
    reason = "The official sex-specific calculation is compared with a pooled-sex model using equal-sex biological weights."))

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}

.sex_age <- function(x) paste(x$sex, x$age)

# Reconstruct each total before limiting the population to ages 5 and older.
.plaice_observations <- function(inputs, outputs) {
  catch_weights <- outputs[outputs$measure == "catch_weight_at_age", ]
  compositions <- inputs[inputs$measure == "proportion_at_age", ]
  observations <- lapply(split(compositions, compositions$observation_id), function(p) {
    total <- inputs[inputs$type == p$type[1] & inputs$measure == "total_biomass" &
      inputs$year == p$year[1], ]
    stopifnot(nrow(total) == 1)
    weight_kg <- catch_weights$value[match(.sex_age(p), .sex_age(catch_weights))] / 1000
    p$value <- .translation_numbers_from_biomass(total$value * 1000, p$value, weight_kg)
    p <- p[order(p$sex, p$age), ]
    pooled <- p[p$sex == "female", ]
    pooled$value <- pooled$value + p$value[p$sex == "male"]
    pooled$sex <- "combined"
    pooled$measure <- "numbers_at_age"
    pooled$basis <- "numbers"
    pooled$unit <- "fish"
    pooled$notes <- "Translation only: total biomass times joint-sex number proportions divided by their sex-specific mid-year weighted mean. Growth-derived weights held at the official estimate."
    pooled
  })
  observations <- do.call(rbind, observations)
  # Fixed source q is a known calibration, not a fitted adjustment to observations.
  observations$value[observations$type == "index"] <-
    observations$value[observations$type == "index"] / exp(.182322)
  observations
}
