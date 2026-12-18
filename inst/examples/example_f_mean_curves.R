# Mean fishing patterns ----
# Use the same correlation structure for both mean curves.
monotone <- fit_tam(cod_obs, years = 1983:2024, ages = 2:14,
  N_settings = list(process = "off"),
  F_settings = list(process = "cor_ar1", mu_form = ~ mono(age)),
  M_settings = list(mu_supplied = ~ I(.3)))

logistic <- update(monotone, F_settings = list(mu_form = ~ logistic(age)))

# Compare diagnostics and mean curves ----
check_tam(monotone, logistic)
head(tidy_pop(monotone)$mu_F)
head(tidy_pop(logistic)$mu_F)
if (interactive()) vis_tam(monotone, logistic)
