library(tinyAM)

## Recruitment assumptions ----
base <- fit_tam(cod_obs, years = 1983:2024, ages = 2:14,
  N_settings = list(process = "off"), R_settings = list(process = "rw", mu_form = NULL),
  F_settings = list(process = "rw", mu_form = NULL),
  M_settings = list(process = "off", mu_supplied = ~ I(.3)), silent = TRUE)
start <- as.list(base$sdrep, "Estimate")
start$rec_beta <- c("(Intercept)" = mean(log(base$rep$R)))
deterministic <- update(base, R_settings = list(process = "off", mu_form = ~ 1),
                        start_par = base)
independent <- update(base, N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ 1),
                      start_par = start)
beverton_holt <- update(base, N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ bh(ssb)),
                       start_par = start)

## Experimental responses at low spawning biomass ----
# Estimate shape with sig_bh(ssb) or bh(ssb, type = "sigmoid").
generalized <- update(beverton_holt,
  R_settings = list(process = "iid", mu_form = ~ sig_bh(ssb)), start_par = beverton_holt)
subset(generalized$fixed_par, par == "sr_shape")

# Fix an illustrative midpoint at 100,000 tonnes of spawning biomass.
# Omit x50 to estimate it. A positive sr_effect reduces effective biomass.
saturating <- update(beverton_holt,
  R_settings = list(process = "iid", mu_form = ~ sat_bh(ssb, x50 = 100000)),
  start_par = beverton_holt)
subset(saturating$fixed_par, par == "sr_effect")
AIC(beverton_holt, generalized, saturating)

# The Ricker family also accepts sig_ricker(ssb) and sat_ricker(ssb, x50 = 100000).
ricker_ar1 <- update(base, N_settings = list(process = "off"), R_settings = list(process = "ar1", mu_form = ~ ricker(ssb)),
                     start_par = start)

## An illustrative covariate; replace with measured annual values ----
data <- cod_obs
data$pop_covariates$temperature <- NA_real_
i <- data$maturity$age == 2
data$pop_covariates$temperature[i] <- sin((data$pop_covariates$year[i] - 1983) / 5)
start$rec_beta <- c(start$rec_beta, temperature = 0)
covariate <- update(base, data = data,
  N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ temperature), start_par = start)

## Inspect support, not just fitted curves ----
fits <- list(RW = base, Deterministic = deterministic, IID = independent, BH = beverton_holt,
             Generalized = generalized, Saturating = saturating,
             Ricker = ricker_ar1, Covariate = covariate)
check_tam(model_list = fits)
tidy_recruitment(beverton_holt)$pairs
if (interactive()) vis_tam(model_list = fits)
