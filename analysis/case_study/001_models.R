
## ---- case-study-setup
library(tinyAM)

out_dir <- "analysis/case_study/outputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- scaa-model
scaa <- fit_tam(
  cod_obs, years = 1983:2025, ages = 2:14,
  N_settings = list(process = "off", init = "exp"),
  R_settings = list(process = "off", mu_form = ~ factor(year)),
  F_settings = list(process = "off", mu_form = ~ factor(year) + factor(age)),
  M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
  catch_settings = list(sd_form = ~ 1),
  index_settings = list(sd_form = ~ 1, q_form = ~ mono(q_block))
)

## ---- sam-model
sam <- update(
  scaa,
  N_settings = list(process = "iid", init = "latent"),
  R_settings = list(process = "rw", init = "latent", mu_form = NULL),
  F_settings = list(process = "cor_rw", mu_form = NULL)
)

## ---- ncam-model
ncam <- update(
  scaa,
  R_settings = list(process = "rw", mu_form = NULL),
  F_settings = list(process = "cor_ar1", mu_form = ~ 1),
  M_settings = list(process = "cor_ar1", age_breaks = c(2, 5, 8, 14))
)

## ---- print-results
scaa
sam
ncam

## ---- vis-tam-interactive
vis_tam(scaa, sam, ncam)

## ---- vis-tam-save
background <- readLines("analysis/case_study/background.md",
                        warn = FALSE, encoding = "UTF-8")
vis_tam(scaa, sam, ncam, background = background,
        output_file = file.path(out_dir, "dashboard.html"),
        open_file = FALSE)

## ---- extract-values
out <- tidy_tam(scaa, sam, ncam)
index <- out$obs_pred$index
ssb <- get_ssb(scaa, sam, ncam)
ncam_res <- residuals(ncam, type = "quantile")

## ---- information-criteria
AIC(scaa, sam, ncam)
cAIC(scaa, sam, ncam)

## ---- hindcast-plan
future::plan(future::multisession, workers = 4)

## ---- fit-hindcast
hind <- fit_hindcast(scaa, sam, ncam, folds = 20)

## ---- hindcast-reset
future::plan(future::sequential)

## ---- hindcast-summary
hind

## ---- save-results
saveRDS(list(scaa = scaa, sam = sam, ncam = ncam),
        file.path(out_dir, "models.rds"))
saveRDS(hind, file.path(out_dir, "hindcasts.rds"))

## ---- dashboard-s1
manuscript_dir <- "analysis/manuscript"
s1_file <- file.path(manuscript_dir, "Dashboard-S1.html")
s1_background <- readLines("analysis/case_study/dashboard-s1.md", encoding = "UTF-8")
vis_tam(scaa, sam, ncam, background = s1_background,
        output_file = s1_file, open_file = FALSE)

# Omit the authors' help links only in the review copy. Binary I/O preserves
# embedded Plotly code that Windows text connections can truncate at Ctrl-Z.
s1_html <- rawToChar(readBin(s1_file, "raw", n = file.size(s1_file)))
s1_html <- gsub(
  r"(<p>\s*<a href="https://paulregular[.]github[.]io/tinyAM/reference/[^"]+">[^<]+</a>\s*</p>)",
  "", s1_html, perl = TRUE, useBytes = TRUE
)
stopifnot("Check Dashboard S1 for identifying links." =
            !grepl("paulregular", s1_html, ignore.case = TRUE, useBytes = TRUE))
writeBin(charToRaw(s1_html), s1_file)
rm(s1_html)
s1_zip <- file.path(manuscript_dir, "Dashboard-S1.zip")
zip::zipr(s1_zip, files = s1_file)
# Keep the download linked in the manuscript README identical to the review copy.
stopifnot(file.copy(s1_zip, out_dir, overwrite = TRUE))
