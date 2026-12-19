# Northern cod with independent F deviations ----
# Run from the repository root. These cases have shown false convergence.
pkgload::load_all(".")

monotone_iid <- fit_tam(cod_obs, years = 1983:2024, ages = 2:14,
  N_settings = list(process = "off"),
  F_settings = list(process = "iid", mu_form = ~ mono(age)),
  M_settings = list(mu_supplied = ~ I(.3)),
  silent = TRUE)

logistic_iid <- update(monotone_iid, F_settings = list(mu_form = ~ logistic(age)))

# Keep both fits available for inspection, even if convergence improves.
iid_checks <- check_tam(monotone_iid, logistic_iid)
print(iid_checks)
