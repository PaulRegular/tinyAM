## Observations ----
years <- 1981:2026
ages <- 1:10
obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  assumptions = source$assumptions
)

obs$catch$sd_group <- cut_ages(obs$catch$age, c(1, 2, 3, 9, 10))
levels(obs$catch$sd_group) <- c("1", "2", "3-8", "9-10", "9-10")
q_group <- as.character(cut_ages(obs$index$age, c(1:5, 8)))
obs$index$sd_group <- cut_ages(obs$index$age, c(1:4, 7, 8))
levels(obs$index$sd_group) <- c("1", "2", "3", "4-6", "7-8", "7-8")
obs$index$q_key <- interaction(obs$index$survey, q_group,
  drop = TRUE, sep = "."
)

comparison_outputs <- source$outputs
q_rows <- comparison_outputs$type == "catchability" &
  comparison_outputs$measure == "q"
for (field in intersect(c("value", "se", "lwr", "upr"), names(comparison_outputs))) {
  comparison_outputs[[field]][q_rows] <- comparison_outputs[[field]][q_rows] * 1000
}
comparison_outputs$unit[q_rows] <- "unitless"
comparison_outputs$notes[q_rows] <- paste(
  comparison_outputs$notes[q_rows],
  "Converted q by 1000 for comparison with tinyAM's thousand-fish abundance scale."
)

## Background and comparisons ----

age_plus_group <- 10


background <- c(
  "### Northeast Atlantic blue whiting: official 2026 SAM assessment", "", print_sources(source$assessment),
  "", "| Component | Official assessment | tinyAM representation | Reason for difference |", "|---|------|------|------|",
  "| Years | Catch covers 1981–2026; IBWSS covers 2004–2026 except 2010 and 2020. | Fit 1981–2026. | All native model years are retained. |",
  "| Ages | Ages 1–10+, with recruitment at age 1 and age 10 as the plus group. | Ages 1–10, with age 10 as the plus group. | The source age range is retained. |",
  "| N | Age-1 recruitment follows a random walk; age-specific abundance deviations have separate age-1 and shared ages 2–10 variances. | Use random-walk recruitment and IID survival deviations, integrating the first-year N and recruitment states. | The first-year states have no transition density. |",
  "| F | Annual random-walk F has age-correlated increments; age 10+ shares the age-9 state. Fbar is ages 3–7. | Use correlated F increments and one shared state at ages 9 and 10+. Average F over ages 3-7. | The translation estimates the age correlation from the retained data. |",
  "| M | Fixed natural mortality is 0.2 per year at all ages. | The same fixed M surface is supplied to tinyAM. | This assumption is retained. |",
  "| Catch | One commercial catch-at-age series in thousands of fish; lognormal errors are age-correlated and use four age groups. | Retain the commercial catch series and its four SD groups. Fit AR(1) errors over age. | A single coefficient governs age correlation in catch. |",
  "| Index | IBWSS ages 1–8, in millions of fish, sampled at 0.245 of the year. Catchability uses age groups 1, 2, 3, 4, and 5–8; observation SD uses 1, 2, 3, 4–6, and 7–8. | Retain timing, q and SD groups, with AR(1) survey errors across ages. | Scale IBWSS and reference q to thousand-fish units for comparison. |",
  "| Weights and maturity | Annual stock and catch weights; time-invariant maturity-at-age. | Native biological surfaces are retained. | No biological inputs are substituted. |",
  "", "Fit from package-default starting values. tinyAM converts count units to thousand fish internally, with biomass in tonnes. Native source units and explicit comparison conversions remain documented. The 2026 advice replaces the fitted recruitment estimate with a forecast assumption; the comparison reference keeps the native fitted estimate."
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
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:9, 11), mean_ages = 3:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_group, cor_str = "ar1"),
    index_settings = list(cor_str = "ar1", q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_group),
    silent = silent
  )
}
