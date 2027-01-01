# Run from analysis/manuscript to read the saved Northern cod comparison.
comparison <- read.csv("../case_study/outputs/cod-results.csv")
hc <- unique(comparison[c(
  "first_year", "last_year", "first_age", "last_age", "resid_first_year", "resid_last_year",
  "resid_first_age", "resid_last_age", "n_indices", "residual_seed", "q_age",
  "requested_peels", "common_peels", "scored_peels"
)])
stopifnot(identical(comparison$model, c("SCAA", "SAM", "NCAM")), nrow(hc) == 1L,
          all(is.finite(as.matrix(comparison[-1]))))
cod_years <- c(hc$first_year, hc$last_year)
cod_ages <- c(hc$first_age, hc$last_age)
resid_years <- hc$resid_first_year:hc$resid_last_year
resid_ages <- hc$resid_first_age:hc$resid_last_age
n_indices <- hc$n_indices
cod_seed <- hc$residual_seed
negative_residuals <- setNames(comparison$negative_residuals, tolower(comparison$model))
# Compare the two high-catchability fits with the January 2001 Smith Sound survey.
cod_2001 <- with(comparison, biomass_2001_tonnes[model %in% c("SCAA", "SAM")])
cod_mase <- comparison$MASE[comparison$model == "NCAM"]
cod_reduction <- round(100 * (1 - cod_mase))

# Flag changes that would require revisiting the interpretation in the text.
rho <- comparison[c("rho_ssb", "rho_recruitment", "rho_F_bar")]
stopifnot(
  length(cod_2001) == 2L, all(cod_2001 < 25000),
  with(comparison, all(q[model != "NCAM"] > q[model == "NCAM"])),
  n_indices > 0, all(negative_residuals[c("scaa", "sam")] == n_indices),
  with(comparison, AIC[model == "NCAM"] < AIC[model == "SCAA"]),
  with(comparison, model[which.min(cAIC)] == "SAM"),
  all(vapply(rho, function(x) comparison$model[which.min(abs(x))] == "SCAA", logical(1))),
  with(comparison, model[which.min(RMSE)] == "NCAM" && model[which.max(RMSE)] == "SCAA"),
  with(comparison, model[which.max(MASE)] == "SCAA" && identical(model[MASE < 1], "NCAM"))
)
