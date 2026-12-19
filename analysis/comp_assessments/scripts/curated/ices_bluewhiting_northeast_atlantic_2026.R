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

## Background and comparisons ----
age_plus_group <- 10

background <- c(
  "### Northeast Atlantic blue whiting: official 2026 SAM assessment", "", print_sources(source$assessment),
  "", "| Component | Official assessment | tinyAM representation | Reason for difference |", "|---|------|------|------|",
  "| Years | Catch covers 1981–2026; IBWSS covers 2004–2026 except 2010 and 2020. | Fit 1981–2026. | All native model years are retained. |",
  "| Ages | Ages 1–10+, with recruitment at age 1 and age 10 as the plus group. | Ages 1–10, with age 10 as the plus group. | The source age range is retained. |",
  "| N | Age-1 recruitment follows a random walk; age-specific abundance deviations have separate age-1 and shared ages 2–10 variances. | Random-walk recruitment and integrated older first-year abundance, with fixed r0, followed by deterministic cohort survival. | The fuller N-process fit did not converge; older initial ages have no density, as in SAM, but r0 remains fixed. |",
  "| F | Annual random-walk F has age-correlated increments; age 10+ shares the age-9 state. Fbar is ages 3–7. | Random-walk F with separate age increments; Fbar is set to ages 3–7. | tinyAM does not reproduce the source correlation between age increments. |",
  "| M | Fixed natural mortality is 0.2 per year at all ages. | The same fixed M surface is supplied to tinyAM. | This assumption is retained. |",
  "| Catch | One commercial catch-at-age series in thousands of fish; lognormal errors are age-correlated and use four age groups. | Native catch retained in thousand fish; independent lognormal errors share SDs over the same four age groups. | tinyAM does not model age-correlated observation errors. |",
  "| Index | IBWSS ages 1–8, in millions of fish, sampled at 0.245 of the year. Catchability uses age groups 1, 2, 3, 4, and 5–8; observation SD uses 1, 2, 3, 4–6, and 7–8. | Values are converted to thousand fish, with the source catchability and observation-SD groupings preserved separately. | tinyAM omits age correlation in observation errors. |",
  "| Weights and maturity | Annual stock and catch weights; time-invariant maturity-at-age. | Native biological surfaces are retained. | No biological inputs are substituted. |",
  "", "The fit uses tinyAM's default starting values. tinyAM converts count units to thousand fish internally, with biomass in tonnes. Native source units and explicit comparison conversions remain documented. The 2026 advice replaces the fitted recruitment estimate with a forecast assumption; the comparison reference keeps the native fitted estimate."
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
    N_settings = list(process = "off", init = "latent"),
    F_settings = list(process = "rw", mu_form = NULL, mean_ages = 3:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_group),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_group),
    silent = silent
  )
}
