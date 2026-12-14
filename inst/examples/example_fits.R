
## Compare two models on a subset of the cod data
N_dev <- fit_tam(
  cod_obs, years = 2005:2024, ages = 2:9,
  N_settings = list(process = "iid", init = "exp"),
  F_settings = list(process = "rw", mu_form = NULL),
  M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
  proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1),
  silent = TRUE
)
M_dev <- update(
  N_dev,
  N_settings = list(process = "off", init = "exp"),
  M_settings = list(process = "ar1", mu_supplied = ~ I(0.3),
                    age_breaks = c(3, 9))
)
fits <- list(N_dev = N_dev, M_dev = M_dev)

