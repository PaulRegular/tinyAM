# Run from the project root after 001_models.R to update the Northern cod table.
library(tinyAM)
out_dir <- "analysis/case_study/outputs"
models <- readRDS(file.path(out_dir, "models.rds"))
hind <- readRDS(file.path(out_dir, "hindcasts.rds"))
stopifnot(identical(names(models), c("scaa", "sam", "ncam")))
scaa <- models$scaa
sam <- models$sam
ncam <- models$ncam

## Residuals in the age and year window discussed in the text ----
resid_years <- 1995:2003
resid_ages <- 6:8
res <- lapply(models, residuals, type = "quantile")
rv <- lapply(res, function(d) {
  subset(d, type == "index" & survey == "Fall 2J3KL" & is.finite(residual) &
           year %in% resid_years & age %in% resid_ages)
})
negative_residuals <- vapply(rv, function(x) {
  stopifnot(identical(x[c("year", "age")], rv$scaa[c("year", "age")]))
  sum(x$residual < 0)
}, integer(1))

## Table 1 and forecast skill ----
# Use the shared peels and observations from the printed hindcast summary.
hc <- tinyAM:::.retro_summary(hind)
aic <- AIC(scaa, sam, ncam)
caic <- cAIC(scaa, sam, ncam)
comparison <- merge(hc$rho, hc$table, by = "model", sort = FALSE)
stopifnot(setequal(comparison$model, names(models)), !anyDuplicated(comparison$model))
comparison <- comparison[match(names(models), comparison$model), ]
comparison$AIC <- aic[comparison$model, "AIC"]
comparison$cAIC <- caic[comparison$model, "cAIC"]
comparison$model <- toupper(comparison$model)

## Survey catchability, biomass in the Smith Sound survey year and terminal SSB ----
# The monotone curve can reach its plateau before the final age block.
cod_plateau <- vapply(models, function(fit) {
  index <- fit$obs_pred$index
  q <- max(index$q)
  age <- min(index$age[index$q == q])
  stopifnot(all(index$q[index$age >= age] == q))
  c(age = age, q = q)
}, numeric(2))
cod_ssb <- subset(get_ssb(models), year == max(scaa$dat$years) & !is_proj)
cod_2001 <- subset(get_biomass(models), year == 2001 & !is_proj)
stopifnot(identical(as.character(cod_ssb$model), names(models)), all(cod_ssb$unit == "tonnes"),
          identical(as.character(cod_2001$model), names(models)), all(cod_2001$unit == "tonnes"))

## Save one row per model, retaining unrounded estimates ----
cod <- data.frame(
  comparison[c("model", "AIC", "cAIC", "rho_ssb", "rho_recruitment", "rho_F_bar", "RMSE", "MASE")],
  q_age = cod_plateau["age", ], q = cod_plateau["q", ],
  biomass_2001_tonnes = cod_2001$est, ssb_tonnes = cod_ssb$est,
  negative_residuals, n_indices = nrow(rv$scaa),
  residual_seed = vapply(res, attr, integer(1), which = "residual_seed"),
  first_year = min(scaa$dat$years), last_year = max(scaa$dat$years),
  first_age = min(scaa$dat$ages), last_age = max(scaa$dat$ages),
  resid_first_year = min(resid_years), resid_last_year = max(resid_years),
  resid_first_age = min(resid_ages), resid_last_age = max(resid_ages),
  requested_peels = hc$requested_peels, common_peels = hc$common_peels, scored_peels = hc$scored_peels
)
write.csv(cod, file.path(out_dir, "cod-results.csv"), row.names = FALSE)
