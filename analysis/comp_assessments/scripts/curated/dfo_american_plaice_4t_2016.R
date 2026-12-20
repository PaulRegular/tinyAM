## Observations ----
years <- 1976:2015
ages <- 4:16
age_plus_group <- 16
sampling_times <- c(
  "DFO Research Vessel Trawl Survey" = 8.5,
  "Mobile Gear Sentinel Survey" = 7.5
) * 0.083333

obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  weight_survey = "",
  surveys = names(sampling_times),
  sampling_times = sampling_times,
  assumptions = source$assumptions
)

# The SAIO report tables round seven small catches to zero. Recover the
# original precision from the 2016 VPA inputs, retaining the SAIO keys.
revision <- "38c9dc4be92ce14108af2e4b338a62b305166ecd"
vpa_url <- paste0("https://raw.githubusercontent.com/ricardd/NAFO-4T-plaice-VPA-2016/",
                  revision, "/pla16m14p.dat")
cache <- file.path(.assessment_root, "results", "inputs", "pla16m14p-38c9dc4.dat")
vpa <- readLines(if (file.exists(cache)) cache else vpa_url, encoding = "UTF-8", warn = FALSE)
block <- function(rows) t(as.matrix(utils::read.table(text = vpa[rows])))
grid <- cbind(match(obs$catch$year, years), match(obs$catch$age, ages))
stopifnot(identical(obs$catch$year, obs$weight$year), identical(obs$catch$age, obs$weight$age),
          identical(obs$catch$year, obs$maturity$year), identical(obs$catch$age, obs$maturity$age))
catch <- block(71:83)[grid]
weight <- block(90:102)[grid]
maturity <- block(108:120)[grid]
rv <- obs$index$survey == "DFO Research Vessel Trawl Survey"
survey_grid <- cbind(match(obs$index$year, years), match(obs$index$age, ages))
rv_index <- rbind(block(26:38), NA, block(41:53)) # No calibrated RV index in 2003.
sentinel <- rbind(matrix(NA, 27, length(ages)), block(56:68))
index <- ifelse(rv, rv_index[survey_grid], sentinel[survey_grid])
stopifnot(all(catch > 0), all(index > 0),
          all(abs(catch - obs$catch$obs) <= 0.50001),
          all(abs(index - obs$index$obs) <= 0.05001),
          all(abs(weight - obs$weight$obs) <= 0.00051),
          all(abs(maturity - obs$maturity$obs) <= 0.00051))
if (!file.exists(cache)) {
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  writeLines(vpa, cache)
}
obs$catch$obs <- catch
obs$weight$obs <- weight
obs$maturity$obs <- maturity
obs$index$samp_time <- unname(sampling_times[as.character(obs$index$survey)])
# The logit link caps RV q at 1. Rescale Sentinel to allow q up to exp(0.5)
# in the original units. Multiply its estimated q by exp(0.5) for reporting.
obs$index$obs <- ifelse(rv, index, index / exp(0.5))
obs$index$q_key <- interaction(
  obs$index$survey, obs$index$age,
  drop = TRUE, sep = "."
)

# Match the VPA's initial natural mortality means and SDs with lognormal priors.
pop <- obs$pop_covariates
pop$M_assumption <- ifelse(pop$age <= 9, 0.6, 0.3)
pop$M_group <- tinyAM::cut_ages(pop$age, c(4, 10, 16))
pop$initial_log_SD <- sqrt(log1p((0.05 / pop$M_assumption)^2))
pop$M_median <- pop$M_assumption * exp(-0.5 * pop$initial_log_SD^2)
obs$pop_covariates <- pop

## Background and comparisons ----
comparison_aggregates <- c("abundance", "ssb")
comparison_age_groups <- list(
  F = list(`4-9` = 4:9, `10+` = 10:16),
  M = list(`4-9` = 4:9, `10+` = 10:16)
)
comparison_definitions <- list(
  abundance = list(
    status = "matched",
    definition = "Total January 1 abundance summed over ages 4-16+.",
    reason = "The reference sums January numbers at age from Table 7. A sum of point estimates can differ from a posterior median."
  ),
  recruitment = list(
    status = "matched",
    definition = "January 1 abundance at age 4 in the same calendar year.",
    reason = "Both series use age-4 abundance as recruitment. The reference comes from Table 7."
  ),
  ssb = list(
    status = "matched",
    definition = "Beginning-of-year spawning biomass using January 1 N, weight-at-age and maturity-at-age.",
    reason = "The reference uses reported January numbers at age and the original VPA weights and maturity used in tinyAM. The 2015 sum is 59,900 t. The reported posterior median SSB is 55,023 t."
  )
)

background <- c(
  "### 4T American plaice: 2016 DFO VPA",
  "",
  print_sources(source$assessment),
  paste0("- [Original VPA inputs](", vpa_url, ")"),
  "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|---|---|---|",
  "| Years and ages | VPA covers 1976-2015, ages 4-16+, with age 16 as the plus group. | Fit the same years and ages. | The source model grid is retained. |",
  "| N and recruitment | The VPA estimates 12 terminal-age abundance parameters and reconstructs population numbers from catch and M. Recruitment is age 4. | Free initial abundance at age, with an age-4 recruitment random walk. | tinyAM estimates abundance forward and does not reproduce the source VPA recursion or its terminal-state parameterization. |",
  "| F | The VPA recovers F from catch and population dynamics. Ages 15 and 16+ share F. | Retain this grouping and estimate random walks with correlated increments across ages. | The forward model estimates F jointly with other population states. |",
  "| M | Two log-scale random walks for ages 4-9 and 10+, with increment SD 0.075. Initial M has normal priors with means 0.6 and 0.3 and SD 0.05. | Estimate both walks with the same increment SD and lognormal initial priors matching the original means and SDs. | Gaussian effects on log M approximate the original natural-scale priors. |",
  "| Catch | The VPA conditions on catch at age, including discards. | Fit catches with a fixed log SD of 0.05. | The forward model allows a small observation error. Original inputs restore seven positive catches rounded to zero in the report. |",
  "| Surveys | Each survey and age has separate q and log SD. The RV and mobile Sentinel q limits are 1 and exp(0.5), respectively. | Use a logit link and divide Sentinel observations by exp(0.5). | Multiply displayed Sentinel q, observations and predictions by exp(0.5) to recover their original units. |",
  "| Survey timing | RV and Sentinel sampling occurred in September and August, respectively. | Use the original fractions of a year, approximately 0.708 and 0.625. | Retain the exclusion of the uncalibrated RV survey in 2003. |",
  "| Biology and SSB | January weights and maturity vary by year and age. | Combine Table 7 numbers at age with the original weights and maturity for comparison with tinyAM. | This gives 59,900 t in 2015. The reported posterior median is 55,023 t. The original 2003 age-16+ weight is zero. |",
  "| Outputs | N-at-age is tabulated. Annual F, M and SSB medians appear in figures; 2015 SSB is also reported as 55,023 t. | Compare N-at-age, derived total abundance, age-4 recruitment, common-definition SSB, and digitized grouped F/M where recoverable. | Figure values are approximate; some grouped mortality points cannot be separated, and F uncertainty bands are not visible. |",
  "",
  "The fit uses package starting values. F and M age-group summaries use the source's 4-9 and 10+ group definitions."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL, age_breaks = c(4:15, 17)),
    M_settings = list(
      process = "off", mu_supplied = ~ M_median,
      mu_form = ~ 0 + iid(M_group, by = initial_log_SD, sd = 1) +
        rw(year, by = M_group, sd = 0.075)
    ),
    catch_settings = list(sd_form = ~ 0, sd_supplied = ~ I(0.05)),
    index_settings = list(
      q_form = ~ 0 + q_key, q_link = "logit", sd_form = ~ 0 + q_key
    ),
    silent = silent
  )
}
