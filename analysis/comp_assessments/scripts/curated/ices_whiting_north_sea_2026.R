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

# Preserve the five native IBTS log SD groups alongside relative SDs.
obs$index$sd_key <- with(obs$index, interaction(
  survey, cut(age, c(-1, 0, 4, 6)), drop = TRUE
))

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
  "| N | Recruitment follows a random walk. Cohort survival has a separate process variance at age 8+. | Estimate first-year recruitment as a fixed effect and integrate older initial abundances. Use a common SD for independent cohort deviations. | Pooling ages 6 and older removes the separate age-8+ state. |",
  "| F | Annual log-F increments share one SD and have AR(1) correlation across ages. | Use correlated random walks with one F state per modelled age. | The oldest state represents ages 6 and older. Both models use ages 2–5 for average F. |",
  "| M | WGSAM numerical M observations are available through 2022; SAM uses a mortality GMRF to estimate M, including later years. | Use the numerical M surface through 2022 and hold its final-year values fixed through 2026. No M process is estimated. | The fixed extension replaces SAM's estimated later-year M variation; an estimated tinyAM M process did not yield a usable fit. |",
  "| Catch | Independent lognormal errors have separate SDs at age 0, ages 1–7 and age 8+. | Sum catches at ages 6, 7 and 8+ in thousands of fish. Estimate separate SDs at age 0, ages 1–5 and age 6+. | The third SD applies to the pooled catch at 6+. |",
  "| Indices | IBTS Q1 covers ages 1–6+ and Q3 covers ages 0–6+. Survey errors are correlated across ages. | Retain survey timing, catchability groups and relative SDs. Estimate SDs for ages 1–4 and 5–6+ in each survey and for age 0 in Q3. | Each survey has one AR(1) correlation across ages. SAM varies the correlation by age group. |",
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
    catch_settings = list(sd_form = ~ 0 + cut(age, c(-1, 0, 5, 6))),
    index_settings = list(
      cor_str = "ar1", q_form = ~ 0 + q_key,
      sd_form = ~ 0 + sd_key, sd_supplied = ~ relative_sd
    ),
    silent = silent
  )
}
