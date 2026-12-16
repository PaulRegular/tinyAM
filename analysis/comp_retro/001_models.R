library(RTMB)
library(tinyAM)
library(plotly)

cod_obs <- tinyAM::cod_obs
# Preserve the original mean assigned to the model's age-14 plus group.
cod_obs$catch$F_a_block[cod_obs$catch$age >= 14] <-
  cod_obs$catch$F_a_block[match(14, cod_obs$catch$age)]
cod_obs$pop_covariates$collapse <- ifelse(cod_obs$pop_covariates$year %in% 1991:1994, 1, 0)
# cod_obs$index$q_block <- cut(cod_obs$index$age, c(min(cod_obs$index$age):6, max(cod_obs$index$age) + 1), right = FALSE)
cod_obs$index$smith_sound_q_block <- cut(cod_obs$index$age, c(min(cod_obs$index$age):14, max(cod_obs$index$age) + 1), right = FALSE)
cod_obs$index$smith_sound_year <- as.integer(cod_obs$index$year %in% 1995:2005)

## Questions:
## How should the random processes be modeled?
## - Should N deviations be iid or cor_ar1?
## - Should M deviations be iid or cor_ar1?
## - Should F deviations be approx rw or cor_ar1?
## All comparisons use the same exp N0 initialization and the
## same baseline M assumption.

dir.create("analysis/comp_retro/outputs", recursive = TRUE, showWarnings = FALSE)

## Conventions:
## Naming by deviation_process_deviation_process, e.g.:
## The short ar1 labels denote AR(1) correlation across ages and years (cor_ar1).
## - N_iid_F_rw ~ SAM style model
## - M_ar1_F_rw ~ NCAM style model

N_iid_F_rw <- fit_tam(
  cod_obs,
  years = 1983:2025,
  ages = 2:14,
  N_settings = list(
    process = "iid"
  ),
  F_settings = list(
    process = "rw",
    mu_form = NULL,
    mean_ages = 5:14
  ),
  M_settings = list(
    process = "off",
    mu_supplied = ~ I(0.3),
    mean_ages = 5:14
  ),
  catch_settings = list(
    sd_form = ~ 1
  ),
  index_settings = list(
    sd_form = ~ 1,
    q_form = ~ mono(q_block) + smith_sound_year:smith_sound_q_block
  ),
  proj_settings = list(
    n_proj = 5,
    n_mean = 3,
    F_mult = 1
  )
)
N_iid_F_rw
N_iid_F_rw$opt$objective

N_iid_F_ar1 <- update(
  N_iid_F_rw,
  N_settings = list(
    process = "iid"
  ),
  F_settings = list(
    process = "cor_ar1",
    mu_form = ~ F_a_block + F_y_block,
    mean_ages = 5:14
  )
)
N_iid_F_ar1

N_ar1_F_rw <- update(
  N_iid_F_rw,
  N_settings = list(
    process = "cor_ar1"
  )
)
N_ar1_F_rw

M_ar1_F_rw <- update(
  N_iid_F_rw,
  N_settings = list(
    process = "off"
  ),
  F_settings = list(
    process = "rw",
    mu_form = NULL,
    mean_ages = 5:14
  ),
  M_settings = list(
    process = "cor_ar1",
    mu_form = NULL,
    mu_supplied = ~ I(0.3),
    age_breaks = c(3, 5, 7, 9, 11, 14), # Coupling ages to avoid convergence issues
    mean_ages = 5:14
  )
)
M_ar1_F_rw

M_ar1_F_ar1 <- update(
  M_ar1_F_rw,
  N_settings = list(
    process = "off"
  ),
  F_settings = list(
    process = "cor_ar1",
    mu_form = ~ F_a_block + F_y_block,
    mean_ages = 5:14
  )
)
M_ar1_F_ar1

M_iid_F_rw <- update(
  M_ar1_F_rw,
  N_settings = list(
    process = "off"
  ),
  M_settings = list(
    process = "iid",
    mu_form = NULL,
    mu_supplied = ~ I(0.3),
    age_breaks = c(3, 5, 7, 9, 11, 14),
    mean_ages = 5:14
  )
)
M_iid_F_rw

model_names <- c(
  "N_iid_F_rw",
  "N_iid_F_ar1",
  "N_ar1_F_rw",
  "M_ar1_F_rw",
  "M_ar1_F_ar1",
  "M_iid_F_rw"
)
models <- mget(model_names)

saveRDS(models, file = "analysis/comp_retro/outputs/001_models.rds")

vis_tam(
  models,
  output_file = "analysis/comp_retro/outputs/001_models.html",
  open_file = FALSE
)

## To age 20
models_20plus <- lapply(seq_along(models), function(i) {
  m <- models[[i]]
  m_settings <- m$dat$M_settings[c("process", "mu_form", "mu_supplied", "first_dev_year", "mean_ages")]
  m_settings$age_breaks <- c(3, 5, 7, 9, 11, 13, 15, 17, 20)
  update(m,
    ages = 2:20, M_settings = m_settings,
    N_settings = list(process = m$dat$N_settings$process),
    start_par = as.list(m$sdrep, "Estimate")
  )
})
names(models_20plus) <- names(models)

saveRDS(models_20plus, file = "analysis/comp_retro/outputs/001_models_20plus.rds")

vis_tam(
  models_20plus,
  output_file = "analysis/comp_retro/outputs/001_models_20plus.html",
  open_file = FALSE
)
