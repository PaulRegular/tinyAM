pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")

release <- .saio_release_source()
result <- .run_assessment("dfo_cod_2j3kl_2025", fit = FALSE)
stopifnot(
  result$source$assessment$assessment_id == "dfo_cod_2j3kl_2025",
  result$source$database_source == "saio",
  result$source$database_selection == "local_release",
  identical(result$source$commit, release$commit),
  identical(result$source$database_release, release$release),
  identical(result$source$database_ref, release$release),
  identical(result$source$database_key, release$key),
  is.data.frame(result$obs$catch),
  is.data.frame(result$obs$index),
  is.data.frame(result$audit),
  length(result$background) > 0L,
  is.null(result$fit),
  result$diagnostics$status == "not_fitted",
  identical(result$diagnostics$database_revision, release$commit),
  identical(result$diagnostics$database_ref, release$release),
  identical(result$diagnostics$database_key, release$key)
)

# Keep catch reporting separate from estimation.
mock <- list(
  obs_pred = list(catch = data.frame(
    year = c(2000, 2000, 2001, 2001),
    age = c(1, 2, 1, 2), pred = c(10, 20, 30, 40), unit = "fish"
  )),
  pop = list(
    total_yield = data.frame(year = 2000:2001, est = 0),
    total_yield_pred = data.frame(year = 2000:2001, est = 0)
  ),
  opt = list(objective = 123)
)
reporting <- list(
  weights = data.frame(
    year = c(2000, 2000, 2001, 2001),
    age = c(1, 2, 1, 2), weight = c(0.1, 0.2, 0.3, 0.4)
  ),
  totals = data.frame(year = 2000:2001, yield = c(6, 26))
)
reported <- .assessment_catch_reporting(mock, reporting)
stopifnot(
  identical(reported$pop$total_yield$est, c(.006, .026)),
  isTRUE(all.equal(reported$pop$total_yield_pred$est, c(.005, .025))),
  identical(reported$rep$total_yield, reported$pop$total_yield$est),
  identical(reported$rep$total_yield_pred, reported$pop$total_yield_pred$est),
  identical(reported$opt, mock$opt),
  all(mock$pop$total_yield$est == 0),
  identical(.assessment_catch_reporting(mock, NULL), mock)
)
reporting$weights <- reporting$weights[-1, ]
stopifnot(inherits(tryCatch(.assessment_catch_reporting(mock, reporting),
  error = identity
), "error"))

# Sablefish reports annual landed tonnes, including years without age samples.
annual <- data.frame(year = 2001:2000, value = c(26, 6))
reported <- .assessment_catch_reporting(mock, list(annual_tonnes = annual))
stopifnot(
  identical(reported$pop$total_yield$est, c(6, 26)),
  identical(reported$rep$total_yield, reported$pop$total_yield$est),
  identical(reported$pop$total_yield_pred, mock$pop$total_yield_pred),
  inherits(tryCatch(.assessment_catch_reporting(mock,
    list(annual_tonnes = rbind(annual, annual))), error = identity), "error")
)

# A failed optimizer must leave numerical diagnostics unavailable.
failed <- .assessment_diagnostics("test", list(commit = "test"), "not_converged",
  fit = list(
    opt = structure("NA/NaN gradient evaluation", class = "try-error"),
    is_converged = FALSE, sdrep = list(pdHess = FALSE),
    obj = list(env = list(random = 1:3))
  )
)
stopifnot(
  failed$status == "fit_failed", is.na(failed$optimizer_code),
  is.na(failed$max_abs_gradient), !failed$positive_definite_hessian,
  grepl("NA/NaN", failed$reason)
)

# Coverage of the assessment assumptions and documentation links.
fixture <- data.frame(
  assessment_id = "fixture",
  component = c("recruitment", "recruitment", "recruitment", "index", "index", "F", "M", "M"),
  setting = c(
    "stock_recruitment", "stock_recruitment", "deviation_distribution",
    "observation_correlation", "observation_correlation", "process", "process", "process_sd"
  ),
  value = c(
    "Beverton-Holt", "hockey-stick", "AR1", "Independent", "AR1 across ages",
    "Random walk with age-correlated increments", "AR1", "Fixed 0.075"
  ),
  source_reference = "offline fixture", notes = ""
)
audit <- audit_assumptions("fixture", fixture)
stopifnot(
  identical(
    audit$tinyam_support,
    c(
      "partially_supported", "unsupported", "partially_supported", "supported",
      "unsupported", "partially_supported", "partially_supported", "partially_supported"
    )
  ),
  grepl("supplied SD", audit$audit_notes[8]),
  !any(grepl("basic random walk|does not fit.*autocorrelated", audit$audit_notes))
)
walks <- fixture[rep(6L, 3L), ]
walks$component <- c("N", "F", "M")
audit <- audit_assumptions("fixture", walks)
stopifnot(all(audit$tinyam_support == "partially_supported"),
  all(grepl("cor_rw", audit$audit_notes)))
cat("Current-capability audit classifications passed.\n")

all_sources <- data.frame(
  assessment_url = "https://example.test/report%2F2026",
  framework_url = "https://example.test/framework",
  data_url = "https://example.test/data",
  model_url = "https://example.test/model",
  repository_url = "https://example.test/repository",
  stringsAsFactors = FALSE
)
all_lines <- print_sources(all_sources)
stopifnot(
  identical(all_lines[[1L]], "#### Assessment documentation"),
  all(vapply(c(
    "- [Assessment report](https://example.test/report%2F2026)",
    "- [Framework / methodology](https://example.test/framework)",
    "- [Assessment data](https://example.test/data)",
    "- [Native model / fitted run](https://example.test/model)",
    "- [Assessment repository](https://example.test/repository)"
  ), function(line) line %in% all_lines, logical(1)))
)

sparse_sources <- data.frame(
  assessment_url = NA_character_,
  framework_url = "",
  data_url = "   ",
  model_url = "https://example.test/only",
  repository_url = NA_character_,
  stringsAsFactors = FALSE
)
sparse_lines <- print_sources(sparse_sources)
stopifnot(
  length(sparse_lines) == 2L,
  identical(
    sparse_lines[[2L]],
    "- [Native model / fitted run](https://example.test/only)"
  )
)

duplicate_sources <- data.frame(
  assessment_url = "https://example.test/shared",
  framework_url = "https://example.test/shared",
  data_url = NA_character_,
  model_url = "",
  repository_url = "https://example.test/repository",
  stringsAsFactors = FALSE
)
duplicate_lines <- print_sources(duplicate_sources)
stopifnot(
  length(duplicate_lines) == 3L,
  identical(
    duplicate_lines[[2L]],
    "- [Assessment report / Framework / methodology](https://example.test/shared)"
  ),
  sum(grepl("https://example.test/shared", duplicate_lines, fixed = TRUE)) == 1L
)

no_sources <- data.frame(
  assessment_url = NA_character_,
  framework_url = "",
  data_url = NA_character_,
  model_url = " ",
  repository_url = "",
  stringsAsFactors = FALSE
)
stopifnot(
  identical(print_sources(no_sources), character()),
  identical(
    print_sources(data.frame(other = "value")),
    character()
  )
)

cat("Assessment source-link tests passed.\n")
