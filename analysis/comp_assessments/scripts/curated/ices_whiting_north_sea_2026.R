## Observations ----
years <- 1978:2026
ages <- 0:6
assessment_id <- source$assessment$assessment_id

inputs <- source$inputs
m_rows <- inputs[inputs$assessment_id == assessment_id &
  inputs$type == "M" &
  inputs$measure == "natural_mortality_at_age", , drop = FALSE]
last_m_year <- max(as.integer(m_rows$year), na.rm = TRUE)
extra_years <- setdiff(years, unique(as.integer(m_rows$year)))
if (length(extra_years)) {
  m_last <- m_rows[as.integer(m_rows$year) == last_m_year, , drop = FALSE]
  extra_m <- m_last[rep(seq_len(nrow(m_last)), each = length(extra_years)), , drop = FALSE]
  extra_m$year <- rep(extra_years, times = nrow(m_last))
  extra_m$source_type <- "translation_assumption"
  extra_m$transformation <- "Held the final numerical M input through the remaining model years as a fixed tinyAM assumption."
  extra_m$notes <- paste(
    "Translation-only baseline extension. The official SAM run estimates",
    "later M values with its mortality GMRF."
  )
  inputs <- rbind(inputs, extra_m)
}

obs <- database_to_tam_obs(
  assessment_id,
  inputs,
  years = years,
  ages = 0:8, # Keep all source ages so prepare_tam() sums catches at 6+.
  assumptions = source$assumptions
)

obs$index$q_key <- interaction(obs$index$survey, obs$index$q_block,
  drop = TRUE, lex.order = TRUE
)

## Background and comparisons ----
age_plus_group <- max(ages)

# Match the official predicted catches to the fitted 6+ observations.
comparison_outputs <- source$outputs
older <- which(comparison_outputs$measure == "predicted_catch" &
  comparison_outputs$age >= age_plus_group)
if (length(older)) {
  plus <- comparison_outputs[older, ]
  plus$value <- ave(plus$value, plus$year, FUN = sum)
  plus <- plus[plus$age == age_plus_group, ]
  plus$age_group <- paste0(age_plus_group, "+")
  plus$se <- plus$lwr <- plus$upr <- NA_real_
  comparison_outputs <- rbind(comparison_outputs[-older, ], plus)
}

background <- c(
  "### North Sea whiting: official 2026 SAM assessment",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|---|---|---|",
  "| Years | Catch covers 1978–2025; IBTS Q1 covers 1983–2026 and Q3 covers 1991–2025. | Fit 1978–2026. | The official 2026 survey observation and native terminal states are retained. |",
  "| Ages | Ages 0–8+, with recruitment at age 0. | Ages 0–6+, with recruitment at age 0. | Both surveys pool ages 6 and older. The model estimates one fishing mortality for this group. |",
  "| N | Random-walk recruitment and cohort-survival processes, with age-specific sharing of survival-process variances. | Random-walk recruitment, IID cohort-survival deviations with one shared SD, and integrated older initial abundance with fixed r0. | The recruitment process is retained in simplified form, but older-cohort deviations are independent rather than temporally correlated; variance sharing and the fixed r0 anchor also differs. |",
  "| F | Random-walk F with AR(1) correlation across ages in annual F increments; Fbar covers ages 2–5. | Correlated F random walks (cor_rw), with AR(1) correlation across ages in annual log-F increments and one shared process SD; Fbar covers ages 2–5. | Cross-age correlation is now represented, but SAM's precise F variance grouping and other process details are not necessarily reproduced. |",
  "| M | WGSAM numerical M observations are available through 2022; SAM uses a mortality GMRF to estimate M, including later years. | Use the numerical M surface through 2022 and hold its final-year values fixed through 2026. No M process is estimated. | The fixed extension replaces SAM's estimated later-year M variation; an estimated tinyAM M process did not yield a usable fit. |",
  "| Catch | Total catch-at-age in thousands of fish, with independent lognormal observation errors and source-specific age variance groups. | Sum catches at ages 6, 7 and 8+ in thousand fish. Fit independent lognormal errors with one shared SD. | SAM's catch observation-SD age groups are simplified to a single parameter. |",
  "| Indices | IBTS Q1 ages 1–6+ and Q3 ages 0–6+, sampled at fractions 0.125 and 0.625 of the year. Catchability varies by survey and age; observation residuals have AR(1) age correlation. | Retain source observations including the 6+ group, survey timing and survey-by-age q groups. Estimate separate baseline lognormal SDs by survey and apply supplied relative SD factors, with independent age residuals. | Cross-age observation correlation is omitted. |",
  "| Weights and maturity | Annual stock and catch weights, smoothed maturity and spawning at the start of the year. | Use stock weights and maturity with start-year spawning. | Stock weights, maturity and supplied M are identical across ages 6, 7 and 8+. |",
  "",
  "The revised translation uses IID cohort-survival deviations and correlated F random walks, replacing the earlier random-walk N process and independent F random walks. The correlated F process more closely matches SAM's age correlation of annual fishing-mortality increments.",
  "",
  "The model uses tinyAM default starting values. Official estimates are used only for comparison.",
  "",
  "Catch and population counts use thousand fish; average weights use kg, and biomass uses tonnes. Relative survey indices retain their source scale, so their catchability is a scale-dependent multiplier.",
  "",
  "The reported 2026 assessment table contains SSB but not the other population summaries for 2026; native fitted state surfaces are nevertheless available through that year.",
  "",
  "The 2022 numerical M surface is extended through 2026 solely as a translation assumption. The canonical official-model inputs and outputs remain unchanged."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 2:5),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey, sd_supplied = ~ relative_sd),
    silent = silent
  )
}
