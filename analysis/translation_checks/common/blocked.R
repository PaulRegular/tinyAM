# Preserve the recorded source limitation for each unavailable case.
reasons <- c(
  afsc_arrowtooth_flounder_bsai_2022 = "numerical likelihood compositions",
  afsc_cod_ai_2024 = "matching final production",
  dfo_herring_sog_2025 = "aggregate spawning biomass",
  dfo_petrale_bc_2024 = "BC petrale comparison is on hold",
  dfo_pop_bc_2023 = "spawning output",
  ices_anchovy_gulf_cadiz_2025 = "current empirical stock weights and native quarterly compositions",
  dfo_greenland_halibut_2_3klmno_2026_mp = "management procedure",
  dfo_yellowtail_flounder_4t_2025 = "numeric age inputs",
  dfo_western_component_pollock_2025_hcr_update = "HCR update",
  nafo_redfish_3m_2024 = "annual age-specific inputs are unavailable",
  ices_seabass_8ab_2026 = "run-matched observations",
  iphc_pacific_halibut_2025 = "age-specific observations",
  nefsc_cod_georges_bank_2024 = "original catch/survey age inputs",
  noaa_pacific_coast_dover_sole_2021 = "age samples do not represent discards",
  noaa_west_coast_yelloweye_2025 = "age composition",
  noaa_canary_rockfish_2023 = "Conditional ages",
  noaa_black_rockfish_oregon_2023 = "age-specific catches and survey observations",
  noaa_goa_rex_sole_2026 = "final-run age observations",
  noaa_chilipepper_2025 = "not age-specific"
)
entries <- subset(tinyAM::list_translations(), blocked)
stopifnot(setequal(entries$assessment_id, names(reasons)))
for (id in names(reasons)) {
  tier <- entries$tier[match(id, entries$assessment_id)]
  record <- read_assessment(id, database)
  original <- record
  expected <- if (tier == "curated" || id == "ices_anchovy_gulf_cadiz_2025") {
    "translation_failed"
  } else {
    "source_readiness_failed"
  }
  for (fit in c(FALSE, TRUE)) {
    result <- .run_assessment(id, record, fit = fit, tier = tier)
    reason <- gsub("[[:space:]]+", " ", result$diagnostics$reason)
    stopifnot(identical(record, original), result$diagnostics$status == expected,
      result$diagnostics$translation_tier == tier,
      grepl(reasons[[id]], reason, fixed = TRUE),
      startsWith(result$background[[1L]], "### "),
      is.null(result$obs), is.null(result$fit), is.null(result$ref),
      is.null(result$summary), is.null(result$differences), is.null(result$dashboard_file),
      is.na(result$diagnostics$objective), is.na(result$diagnostics$optimizer_code),
      is.na(result$diagnostics$sdreport_success), nrow(result$audit) == nrow(record$assumptions))
  }
  if (id == "nefsc_cod_georges_bank_2024") {
    stopifnot(any(grepl("Georges Bank cod", result$background, fixed = TRUE)),
      any(grepl("source_reviews/nefsc_cod_georges_bank.md", result$background, fixed = TRUE)))
  }
  if (id == "dfo_petrale_bc_2024") {
    stopifnot(isTRUE(record$assessment$is_current),
      sum(record$inputs$measure == "proportion_at_age") == 31L * 44L)
  }
  tables <- .assessment_result_tables(list(result), save_results = FALSE)
  stopifnot(nrow(attr(tables, "comparison_summary")) == 0L,
    nrow(attr(tables, "population_timeseries")) == 0L)
}

# An assessment can have official estimates but no translatable age data.
x <- read_assessment("ices_anchovy_gulf_cadiz_2025", database)
reference <- tinyAM:::.database_to_tam_ref(x$assessment$assessment_id, x$outputs,
  years = 1989:2025, ages = 0:3, terminal_year = 2025, age_plus_group = 3,
  assumptions = x$assumptions)
stopifnot(inherits(reference, "tam_ref"), all(!reference$dat$is_proj),
  is.null(reference$pop$N),
  all(is.na(reference$fixed_par$est)), is.null(reference$opt),
  nrow(reference$pop$ssb) == 37L, nrow(reference$pop$recruitment) == 37L,
  reference$pop$ssb$est[reference$pop$ssb$year == 2025] == 18730,
  reference$pop$recruitment$est[reference$pop$recruitment$year == 2025] == 11059600)
