#' Northern cod assessment example data
#'
#' @description
#' Age-structured fishery, survey, biological, and covariate data for Northern
#' cod (*Gadus morhua*) in Northwest Atlantic Fisheries Organization (NAFO)
#' Divisions 2J3KL. The data are adapted from Northern cod assessment inputs
#' and arranged for use with [fit_tam()]. They provide a reproducible example
#' for fitting and comparing alternative observation and population-process
#' models; they are not a reproduction of the full official assessment.
#'
#' @format
#' A `tam_data` object containing five data frames. The catch grid covers
#' 1954-2025 and ages 0-20. Many examples use 1983-2025 and ages 2-14.
#'
#' - **`catch`**: Commercial catch numbers at age (`year`, `age`, `obs`), in
#'   thousands of fish; observations can be missing. `F_y_block` and `F_a_block`
#'   are candidate fishing-mortality mean groups.
#' - **`index`**: DFO autumn research-vessel (RV) abundance index at age
#'   (`year`, `age`, `obs`), with `survey`, survey timing `samp_time = 0.8`,
#'   and catchability age group `q_block`. Survey observations have been expanded using
#'   12,048,556 trawl units and expressed in thousands of fish.
#' - **`weight`**: Two weights per year and age (`obs`, kg per fish).
#'   January weights (`type = "stock"`) determine stock biomass. Midyear
#'   weights (`type = "catch"`) convert catch numbers to yield.
#' - **`maturity`**: Annual proportion mature at age (`obs`, from 0 to 1).
#' - **`pop_covariates`**: A complete year-age table with `M_a_block`
#'   (candidate natural-mortality age groups), `allometric_M_assumption`
#'   (a weight-based baseline M, per year), and `capelin` and `capelin_sd`
#'   (the annual spring acoustic capelin biomass index and its measurement
#'   standard error, both in tonnes). The same measurement appears at each age.
#'
#' Catch and RV indices have `unit = "thousand fish"`; individual weights have
#' `unit = "kg"`. Multiplying thousands of fish by kg per fish yields tonnes.
#' A covariate declared in `covariate_settings` contributes its measurement
#' likelihood even when the stock model has no covariate effect.
#'
#' @details
#' **Assessment provenance.** The example uses a subset of the inputs to
#' the extended Northern Cod Assessment Model (xteNCAM).
#' The framework methods and additional data sources are documented by
#' DFO (2024) and Regular et al. (2025a, 2025b). The example omits tagging
#' observations, juvenile and Sentinel surveys, and the full Smith Sound
#' likelihood. Differences between results from tinyAM and the
#' official assessment should therefore not be interpreted as discrepancies in
#' the published stock assessment.
#'
#' **Natural mortality assumptions.** `allometric_M_assumption` uses
#' `M = M0 * weight^(-0.305)`, following the weight-scaling approach of
#' Lorenzen (1996). The multiplier `M0` is calibrated so that the arithmetic
#' mean of these M values over January stock weights for ages 5-14 is 0.30 per
#' year, before restricting the example to the catch years. The mean over the
#' packaged subset can therefore differ from 0.30.
#' This is a constructed example baseline, not an independently estimated
#' natural-mortality series.
#'
#' **Capelin availability.** The underlying spring acoustic survey measured
#' biomass in 32 of the 43 years from 1983 to 2025. Other years are missing.
#' `capelin_sd` is the NCAM survey CV times the observed index. NCAM used
#' published intervals to approximate some SEs and used the 1988 CV for
#' 1985-1987. The measurements are independent of age. For a stock-biomass
#' denominator, tinyAM can calculate January 1 cod biomass within the model.
#'
#' **Mortality blocks.** `M_a_block` defines broad age groups that can be used
#' to allow natural mortality responses to differ among younger and older fish.
#' For fishing mortality, `F_y_block` groups years into periods starting
#' in 1954, 1992, 1998, 2002, 2006 and 2023. `F_a_block` groups ages in
#' pairs from 0-1 through 16-17, with a final group for ages 18-20.
#' These groupings are illustrative model-design variables, not observations
#' or assumptions imposed by the accepted assessment. They have no effect
#' unless explicitly included in the corresponding model settings, and
#' alternative groupings may be defined to explore competing hypotheses.
#'
#' @source
#' Adapted from `NCAM::inputs` for the 2026 Northern cod assessment using
#' observations through 2025. The `pwts` table supplies January stock weights
#' (`weight`) and midyear catch weights (`midyw`).
#' The Fisheries Science Advisory Report (DFO 2026)
#' summarizes the assessment. Regular et al. (in press) describe the data
#' and methods in detail. See `data-raw/cod_obs.R` in the tinyAM repository
#' for the preparation steps.
#'
#' @references
#' DFO. 2024. Northern (2J3KL) Atlantic Cod Assessment Framework.
#' DFO Can. Sci. Advis. Sec. Sci. Advis. Rep. 2024/046.
#' \url{https://publications.gc.ca/collections/collection_2025/mpo-dfo/fs70-6/Fs70-6-2024-046-eng.pdf}
#'
#' DFO. 2026. NAFO Divisions 2J3KL Northern Cod
#' (*Gadus morhua*) Stock Assessment to 2026.
#' DFO Can. Sci. Advis. Sec. Sci. Advis. Rep. 2026/030.
#' \url{https://www.publications.gc.ca/site/eng/9.963381/publication.html}
#'
#' Regular, P.M., Robertson, G.J., Kumar, R., Varkey, D.A., Gregory, R.S.,
#' Lewis, R.S., Skanes, K., Gullage, N., Koen-Alonso, M., and Dwyer, K.S.
#' 2025a. Extending the Northern Cod Assessment Model - Part I: Bridging
#' Gaps with Additional Data and Model Variations. DFO Can. Sci. Advis.
#' Sec. Res. Doc. 2025/034.
#' \url{https://publications.gc.ca/collections/collection_2025/mpo-dfo/fs70-5/Fs70-5-2025-034-eng.pdf}
#'
#' Regular, P.M., Kumar, R., Varkey, D.A., Koen-Alonso, M., and Stenson,
#' G.B. 2025b. Extending the Northern Cod Assessment Model - Part II:
#' Quantifying the Impact of Capelin and Seals. DFO Can. Sci. Advis.
#' Sec. Res. Doc. 2025/035.
#' \url{https://publications.gc.ca/collections/collection_2025/mpo-dfo/fs70-5/Fs70-5-2025-035-eng.pdf}
#'
#' Regular, P.M., Skanes, K., Novaczek, E., Robertson, G.J., Rideout, R.M.,
#' Trueman, S., Kumar, R., Gregory, R.S., Koen-Alonso, M., and Munro, H.
#' In press. Assessment of the Northern Cod (*Gadus morhua*) Stock in NAFO
#' Divisions 2J3KL in 2026. DFO Can. Sci. Advis. Sec. Res. Doc.
#'
#' Lorenzen, K. 1996. The relationship between body weight and natural
#' mortality in juvenile and adult fish: a comparison of natural
#' ecosystems and aquaculture. J. Fish Biol. 49: 627-642.
#' \doi{10.1111/j.1095-8649.1996.tb00060.x}
#'
#' @examples
#' data(cod_obs)
#' names(cod_obs)
#' print(cod_obs)
#'
#' @seealso [as_tam_data()], [fit_tam()], [fit_hindcast()]
#' @docType data
#' @keywords datasets
#' @name cod_obs
#' @usage data(cod_obs)
"cod_obs"



#' @rdname make_tam_data
#' @order 2
#' @export
as_tam_data <- function(data) {
  check_tam_data(data, quiet = TRUE)
  class(data) <- unique(c("tam_data", class(data)))
  data
}

#' Prepare and check tinyAM input data
#'
#' @order 1
#' @description
#' Assemble input tables with `make_tam_data()`, or add the `tam_data` class to
#' an existing list with `as_tam_data()`. Both validate the inputs quietly.
#' Printing a `tam_data` object shows compact table previews.
#' Use `check_tam_data()` to check inputs after edits and print a short summary.
#' Plain lists are also valid inputs to [prepare_tam()] and [fit_tam()].
#'
#' @param catch,index,weight,maturity Required data frames described below.
#' @param pop_covariates Optional year-by-age population covariates.
#' @param data A named list of the required tables and, optionally, `pop_covariates`.
#' @param quiet Logical. Suppress the validation summary and advisory
#'   composition warning? Defaults to `FALSE`. Errors are always reported.
#'
#' @section Input tables:
#' Every required table has numeric `year`, `age` and `obs` columns. Years and
#' ages must be finite whole numbers, without missing values. Keys must be unique.
#'
#' | Table | Key columns | Values in `obs` |
#' |:------|:------------|:----------------|
#' | `catch` | `year`, `age`; add optional `fleet` | Estimated catch numbers at age. |
#' | `index` | `year`, `age`, required `survey` | Survey abundance index at age, in the survey's units. |
#' | `weight` | `year`, `age`; add optional `type` and catch-weight `fleet` | Average individual weight, conventionally kg. |
#' | `maturity` | `year`, `age` | Proportion mature, from 0 to 1. |
#'
#' `index$survey` identifies the survey and is required even for one survey.
#' Required `index$samp_time` gives sampling time as a fraction of the year,
#' from 0 to 1, without missing values. Optional `maturity$spawn_time` gives the
#' spawning fraction on the same scale; if absent, spawning is at the start of
#' the year. See [prepare_tam()] for how timing enters the calculations.
#'
#' The input range spans the smallest to largest year and age across the four
#' required tables. Catch and maturity must cover every year-age pair in this
#' range, with a complete catch grid per fleet when `fleet` is supplied. Weight
#' needs the same grid for each type and catch-weight fleet supplied. Include
#' retained biological ages beyond a modeled plus age. Surveys may omit
#' year-age combinations. Use `NA` for missing catch or index observations;
#' missing observations are not zeros. Weight and maturity cannot contain
#' missing values. Non-missing `obs` values must be finite and non-negative,
#' and maturity cannot exceed one. Sampled zeros are allowed; lognormal
#' observations exclude them, while delta and Tweedie families can use them.
#' See [observation_families].
#'
#' For a catch-only model, supply a zero-row `index` table with all its required
#' columns. It adds no catchability or survey-dispersion parameters. The
#' remaining model still needs suitable assumptions to separate its effects.
#'
#' Supply catch numbers and survey indices at age, rather than totals or
#' compositions. tinyAM does not fit annual catch totals in numbers or biomass,
#' total survey indices, age or length compositions, or totals and compositions
#' jointly. If a total in numbers and age proportions describe the same fishery
#' or survey, sampling period and population, multiply the total by each age's
#' proportion before fitting. Converting biomass totals to numbers also requires
#' matching weights at age and a compatible composition basis. Reconstructed
#' ages share information from the total; their likelihood differs from fitting that
#' total and its composition as separate components.
#'
#' @section Stock and catch weights:
#' Optional `weight$type` contains `"stock"` or `"catch"`. Stock weights are
#' required and determine biomass and spawning stock biomass (SSB). Catch
#' weights determine yield and catch targets. Without a `type` column, or with
#' stock weights alone, the supplied stock weights serve both purposes.
#' Each supplied type must cover the complete same grid. Missing catch-weight
#' cells do not fall back individually to stock weights.
#'
#' Optional `weight$fleet` applies only to catch weights; stock rows use `NA`.
#' Supply shared catch weights without fleet labels, or complete catch-weight
#' grids for every fleet named in `catch$fleet`. Shared and fleet-specific rows
#' cannot mix. To reshape a table with `stock` and `catch` columns:
#' ```r
#' tidyr::pivot_longer(wide, c(stock, catch),
#'   names_to = "type", values_to = "obs")
#' ```
#'
#' @section Covariates:
#' Keep F mean, process-SD and correlation-group covariates in `catch`, including
#' rows with missing catch. The response `obs` cannot predict F. Keep q and
#' survey-dispersion covariates in `index`, and catch-dispersion covariates in
#' `catch`. Weight, maturity and spawning timing stay in the biological tables.
#'
#' Optional `pop_covariates` has one row per input year and age, with `year` and
#' `age` keys and no required `obs`. It supplies recruitment and N/M mean and
#' process-SD covariates, and supplied M assumptions. Population formulas read
#' these columns and the model's `year` and `age`; they do not search other
#' tables. Values may be missing where no formula uses them. Recruitment
#' covariates are read at the youngest modeled age. Population process-SD
#' designs must be constant across years and within shared M age blocks.
#' For a model plus group, use the covariate row at its terminal age; covariates
#' are not summed or averaged. SSB is calculated inside the model.
#'
#' @section Future assumptions:
#' To change a projection, append rows to the relevant table. Set `is_proj`
#' to `FALSE` for historical rows and `TRUE` for the new rows. Tables without
#' this column contain historical data only. Supply `proj_settings$n_proj`
#' in [fit_tam()] or [prepare_tam()]. Each future year must fall within that
#' horizon. Only historical rows define the data range and required grids.
#'
#' Use the same keys as in the historical table. Supply only the combinations
#' of years, ages and series that you want to change. Use the modeled plus
#' age for predictors and the original ages for weight and maturity. Leave
#' `catch$obs` and `index$obs` as `NA`, including for unfished ages.
#' Missing rows and `NA` values keep the default for that year. A value in
#' one projection year does not replace the default in later years.
#'
#' - Use `weight` and `maturity` to change weight, maturity or spawning time.
#' - Use `pop_covariates` to change predictors of recruitment, cohort survival
#'   or natural mortality. Supply recruitment predictors at the youngest age.
#' - Use `index` to change survey timing, catchability or dispersion predictors.
#' - Use `catch` to change observation dispersion predictors. Projections
#'   retain each fleet's terminal selectivity even if a predictor of F changes.
#'
#' Use existing fleets, surveys and factor levels. Only `year` can extend
#' the range of numeric coordinates in `rw()` and `ar1()` terms.
#' Do not supply future measurements or measurement SDs for registered
#' latent covariates.
#' Their fitted processes extend into projection years. The model treats
#' other supplied future values as fixed assumptions. Compare scenarios
#' to assess sensitivity to those values.
#'
#' @section Units:
#' Optional character `unit` columns label catch numbers, individual weights and
#' survey indices. Use one nonempty label throughout catch, one throughout
#' weight, and one per survey. Units never convert input values during fitting.
#' For example, `"thousand fish"` catch and `"kg"` weight give abundance in
#' thousands and biomass/SSB in tonnes. Unknown units leave derived quantities
#' unlabeled; descriptive survey units such as `"fish per tow"` are retained.
#' Reported tables and default plots carry these units. Explicit plot labels
#' take precedence. Matrix views convert recognized abundance/mass units to
#' fish/kg for comparisons, independently of aggregate comparison scales;
#' missing reference units remain unavailable.
#'
#' @section Validation:
#' `check_tam_data()` checks a list without adding a class. Inputs are checked
#' again during model preparation. On failure, validation aborts with a `cli`
#' error. On success, it prints the year and age range and fleet/survey counts.
#' `quiet = TRUE` suppresses this summary and the advisory composition warning.
#' Constructors use this quiet mode; errors are always reported.
#'
#' Explicit composition unit labels such as `"proportion_at_age"` in catch or
#' index produce an error. Without a recognized count or count-rate unit, the
#' check warns if values across ages sum to within 0.005 of one in every
#' comparable year. This requires at least three complete years with at least
#' two positive ages each. The warning asks you to check the observation scale.
#'
#' @return `make_tam_data()` and `as_tam_data()` return a validated `tam_data`
#'   list. Table values, types and attributes are unchanged.
#'   `check_tam_data()` returns `TRUE` invisibly when validation passes.
#'   The print method returns its input `x` invisibly.
#' @examples
#' dat <- make_tam_data(
#'   catch = cod_obs$catch, index = cod_obs$index,
#'   weight = cod_obs$weight, maturity = cod_obs$maturity,
#'   pop_covariates = cod_obs$pop_covariates
#' )
#' print(dat, n = 2)
#'
#' # An existing list can be used directly or given compact printing.
#' dat <- as_tam_data(unclass(dat))
#' dat$pop_covariates$age_group <- factor(dat$pop_covariates$age)
#' check_tam_data(dat)
#' check_tam_data(dat, quiet = TRUE)
#'
#' # Assume natural mortality of 0.3 for ages 5 to 14+ in 2026.
#' # In 2027 the model again uses the terminal historical assumptions.
#' dat$pop_covariates$is_proj <- FALSE
#' future <- subset(dat$pop_covariates, year == 2025 & age %in% 5:14)
#' dat$pop_covariates <- rbind(dat$pop_covariates,
#'   transform(future, year = 2026, allometric_M_assumption = 0.3, is_proj = TRUE))
#' d <- prepare_tam(dat, years = 1983:2025, ages = 2:14,
#'   M_settings = list(mu_supplied = ~ allometric_M_assumption),
#'   proj_settings = list(n_proj = 2))
#' subset(d$pop_data, year >= 2025 & age == 6)
#' @seealso [cod_obs], [sim_cod_obs], [prepare_tam()], [fit_tam()]
#' @export
make_tam_data <- function(catch, index, weight, maturity, pop_covariates = NULL) {
  data <- list(catch = catch, index = index, weight = weight, maturity = maturity)
  if (!is.null(pop_covariates)) data$pop_covariates <- pop_covariates
  as_tam_data(data)
}

#' @rdname make_tam_data
#' @order 4
#' @param x A `tam_data` object.
#' @param n Number of first and last rows to show per table (default five).
#' @param ... Arguments passed to table printing.
#' @export
print.tam_data <- function(x, n = 5, ...) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n)) {
    cli::cli_abort("n must be one positive integer.")
  }
  cli::cli_h1("tinyAM data")
  for (nm in names(x)) {
    d <- x[[nm]]
    cli::cli_h2("{nm}: {nrow(d)} rows, {ncol(d)} columns")
    if (nrow(d)) {
      cli::cli_text("Years {min(d$year)}\u2013{max(d$year)}; ages {min(d$age)}\u2013{max(d$age)}")
      rows <- if (nrow(d) <= 2 * n) {
        seq_len(nrow(d))
      } else {
        c(seq_len(n), seq.int(nrow(d) - n + 1L, nrow(d)))
      }
      preview <- d[rows, , drop = FALSE]
      if (nrow(d) > 2 * n) {
        preview <- format(as.data.frame(preview), ...)
        separator <- preview[1L, , drop = FALSE]
        separator[] <- "\u22ee"
        rownames(separator) <- "\u22ee"
        preview <- rbind(
          preview[seq_len(n), , drop = FALSE], separator,
          preview[seq.int(n + 1L, nrow(preview)), , drop = FALSE]
        )
      }
      print(preview, ...)
    }
  }
  invisible(x)
}

# One model-surface frame, ordered year within age, for every population formula.
.population_data <- function(dat, formula = NULL, label = "Population formula", table = "data$pop_covariates") {
  d <- dat$pop_data
  if (!is.null(formula)) {
    if (.contains_q_power(formula)) cli::cli_abort("q_power() is only supported in index_settings$q_form.")
    missing <- setdiff(.formula_input_variables(formula), names(d))
    if (length(missing)) {
      cli::cli_abort("{label} needs {paste(missing, collapse = ', ')} in {table}.")
    }
  }
  d
}

#' @rdname make_tam_data
#' @order 3
#' @importFrom cli cli_abort cli_warn
#' @export
check_tam_data <- function(data, quiet = FALSE) {
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    cli::cli_abort("{.arg quiet} must be TRUE or FALSE.")
  }
  obs <- data
  if (!is.list(obs)) {
    cli::cli_abort(c(
      "{.strong Invalid input}",
      "x" = "`obs` must be a list."
    ))
  }

  if (is.null(names(obs)) || anyNA(names(obs)) || any(!nzchar(names(obs))) || anyDuplicated(names(obs))) {
    cli::cli_abort("data must have unique, nonempty table names.")
  }

  required_tabs <- c("catch", "index", "weight", "maturity")
  missing_tabs <- setdiff(required_tabs, names(obs))
  if (length(missing_tabs)) {
    cli::cli_abort(c(
      "{.strong Invalid obs list}",
      "x" = "Missing required tables: {paste(missing_tabs, collapse = \", \")}",
      "i" = "Expected names: {paste(required_tabs, collapse = \", \")}"
    ))
  }

  # Scenario rows are sparse. Only historical rows define the required grids.
  future <- .projection_inputs(obs)
  obs <- .historical_inputs(obs)

  # helper: integerish (allow numeric with no fractional part)
  .is_integerish <- function(x) is.numeric(x) && all(is.finite(x)) && all(x == as.integer(x))

  # per-table checks
  check_one <- function(x, nm) {
    if (!is.data.frame(x)) {
      cli::cli_abort(c(
        "{.strong Invalid obs {nm}}",
        "x" = "`{nm}` must be a data.frame (got {class(x)[1]})."
      ))
    }

    need <- c("year", "age", "obs")
    miss <- setdiff(need, names(x))
    if (length(miss)) {
      cli::cli_abort(c(
        "{.strong Invalid obs {nm}}",
        "x" = "`{nm}` is missing required column(s): {paste(miss, collapse = \", \")}"
      ))
    }

    # type and NA checks
    if (!.is_integerish(x$year)) {
      cli::cli_abort(c("{.strong Invalid obs {nm}}",
                       "x" = "`{nm}$year` must be numeric/integer with no NA and no fractional values."
      ))
    }
    if (!.is_integerish(x$age)) {
      cli::cli_abort(c("{.strong Invalid obs {nm}}",
                       "x" = "`{nm}$age` must be numeric/integer with no NA and no fractional values."
      ))
    }
    if (!is.numeric(x$obs)) {
      cli::cli_abort(c("{.strong Invalid obs {nm}}",
                       "x" = "`{nm}$obs` must be numeric (NA allowed in `catch`/`index`, not in `weight`/`maturity`)."
      ))
    }

    # table-specific NA policy for obs
    if (nm %in% c("weight", "maturity") && any(is.na(x$obs))) {
      cli::cli_abort(c(
        "{.strong Missing values in {nm}$obs}",
        "x" = "`{nm}$obs` must be available for all years and ages (no NA)."
      ))
    }
    if (any(!is.finite(x$obs[!is.na(x$obs)])) || any(x$obs < 0, na.rm = TRUE)) {
      cli::cli_abort("{nm}$obs must contain finite, non-negative values (NA allowed for catch and index).")
    }
    if (nm == "maturity" && any(x$obs > 1)) {
      cli::cli_abort("maturity$obs must contain proportions between 0 and 1.")
    }

    if (nm == "maturity" && "spawn_time" %in% names(x)) {
      time <- x$spawn_time
      if (!is.numeric(time) || any(!is.finite(time)) || any(time < 0 | time > 1)) {
        cli::cli_abort("maturity$spawn_time must contain finite fractions between 0 and 1 for every year and age.")
      }
    }

    # index survey and samp_time: required, numeric in [0,1], no NA
    if (nm == "index") {
      if (!("survey" %in% names(x))) {
        cli::cli_abort(c(
          "{.strong Missing `index$survey`}",
          "x" = "Please supply survey name(s)."
        ))
      }
      if (!("samp_time" %in% names(x))) {
        cli::cli_abort(c(
          "{.strong Missing `index$samp_time`}",
          "x" = "Please supply survey timing as a fractional year in [0, 1] (no NA)."
        ))
      }
      ok_num <- is.numeric(x$samp_time)
      ok_rng <- all(x$samp_time >= 0 & x$samp_time <= 1, na.rm = TRUE)
      ok_na <- !any(is.na(x$samp_time))
      if (!(ok_num && ok_rng && ok_na)) {
        cli::cli_abort(c(
          "{.strong Invalid `index$samp_time`}",
          "x" = "`index$samp_time` must be numeric in [0, 1] with no NA."
        ))
      }
    }

    invisible(TRUE)
  }

  for (nm in required_tabs) check_one(obs[[nm]], nm)
  if ("fleet" %in% names(obs$catch)) {
    fleet <- obs$catch$fleet
    if ((!is.character(fleet) && !is.factor(fleet)) || anyNA(fleet) || any(!nzchar(trimws(as.character(fleet))))) {
      cli::cli_abort("catch$fleet must contain nonempty fleet names, without missing labels.")
    }
  }
  if ("type" %in% names(obs$weight)) {
    type <- as.character(obs$weight$type)
    if (anyNA(type) || any(!type %in% c("stock", "catch"))) {
      cli::cli_abort("weight$type must contain only 'stock' or 'catch', without missing types.")
    }
    if (!"stock" %in% type) cli::cli_abort("Stock weights are required; catch-only weights are not supported.")
  }
  .check_weight_fleets(obs)

  # Covariates cannot change the range supplied by observations and biology.
  obs_years <- unlist(lapply(obs[required_tabs], function(d) d$year))
  obs_ages <- unlist(lapply(obs[required_tabs], function(d) d$age))
  years <- seq.int(min(obs_years, na.rm = TRUE), max(obs_years, na.rm = TRUE))
  ages <- seq.int(min(obs_ages, na.rm = TRUE), max(obs_ages, na.rm = TRUE))
  grid_size <- length(years) * length(ages)

  if (!is.null(obs$pop_covariates)) {
    d <- obs$pop_covariates
    if (!is.data.frame(d) || !all(c("year", "age") %in% names(d))) {
      cli::cli_abort("pop_covariates must be a data.frame with year and age columns.")
    }
    if (!.is_integerish(d$year) || !.is_integerish(d$age)) {
      cli::cli_abort("pop_covariates year and age must be finite numeric integer values.")
    }
    if (any(!d$year %in% years) || any(!d$age %in% ages)) {
      cli::cli_abort("pop_covariates must use the year-age range supplied by catch, index, weight and maturity.")
    }
  }
  must_be_full <- c(
    "catch", "weight", "maturity",
    if (!is.null(obs$pop_covariates)) "pop_covariates"
  )
  for (nm in must_be_full) {
    keys <- c("year", "age", if (nm == "catch" && "fleet" %in% names(obs$catch)) "fleet",
      if (nm == "weight" && "type" %in% names(obs$weight)) "type",
      if (nm == "weight" && "fleet" %in% names(obs$weight)) "fleet")
    if (anyDuplicated(obs[[nm]][, keys])) {
      cli::cli_abort("{.arg {nm}} must have exactly one row per {paste(keys, collapse = ' and ')}; duplicate rows would misalign the model surfaces.")
    }
    xy <- unique(obs[[nm]][, c("year", "age")])
    groups <- setdiff(keys, c("year", "age"))
    sizes <- if (length(groups)) {
      group <- do.call(paste, c(lapply(obs[[nm]][groups], function(x) ifelse(is.na(x), "<shared>", as.character(x))), sep = "\r"))
      as.integer(table(group))
    } else nrow(xy)
    if (any(sizes != grid_size)) {
      cli::cli_abort(c(
        "{.strong `{nm}` coverage is incomplete}",
        "x" = "`{nm}` must contain a row for every (year, age) in the modeled range: {years[1]}-{years[length(years)]} x {ages[1]}-{ages[length(ages)]}.",
        "i" = if (length(keys) == 3L) "Every weight type must cover the complete stock-weight grid, including retained plus ages." else
          "Current unique (year, age) rows in `{nm}`: {nrow(xy)} (expected {grid_size})."
      ))
    }
  }

  for (nm in names(future)) .check_projection_input(future[[nm]], obs[[nm]], nm)
  units <- .data_units(obs)
  .check_age_compositions(obs, units, quiet)
  if (!quiet) {
    n_fleets <- if ("fleet" %in% names(obs$catch)) length(unique(obs$catch$fleet)) else 1L
    n_surveys <- length(unique(obs$index$survey))
    cli::cli_inform(c(
      "v" = "Input data passed validation.",
      "i" = "Years {years[1]}-{years[length(years)]}; ages {ages[1]}-{ages[length(ages)]}; fleets: {n_fleets}; surveys: {n_surveys}."
    ))
  }
  invisible(TRUE)
}

.check_age_compositions <- function(obs, units, quiet) {
  survey_labels <- sprintf('survey "%s"', names(units$index))
  labels <- c("catch data", survey_labels)
  unit_keys <- trimws(gsub("[[:space:]_-]+", " ",
    tolower(c(units$numbers, units$index))))
  composition_labels <- c("age composition", "composition at age",
    "proportion at age", "proportions at age", "percent at age", "percentage at age")
  labelled <- labels[unit_keys %in% composition_labels]
  if (length(labelled)) {
    cli::cli_abort(c(
      "Age composition supplied for {labelled}.",
      "i" = "Supply catch numbers at age or survey indices at age. See {.help as_tam_data}."
    ))
  }
  if (quiet) return(invisible(NULL))

  affected <- character()
  if (is.na(.unit_scale(units$numbers, "numbers"))) {
    fleets <- if ("fleet" %in% names(obs$catch)) {
      split(obs$catch, as.character(obs$catch$fleet))
    } else {
      list(obs$catch)
    }
    fleet_labels <- if (is.null(names(fleets))) "catch data" else {
      sprintf('catch fleet "%s"', names(fleets))
    }
    affected <- fleet_labels[vapply(fleets, .looks_like_age_composition, logical(1))]
  }
  known_index <- vapply(units$index, function(unit) {
    is.finite(.count_unit(unit)$scale)
  }, logical(1))
  surveys <- split(obs$index, as.character(obs$index$survey))[!known_index]
  affected <- c(affected, survey_labels[!known_index][
    vapply(surveys, .looks_like_age_composition, logical(1))])
  if (length(affected)) {
    cli::cli_warn(c(
      "Input looks like age composition for {affected}.",
      "i" = "Values across ages repeatedly sum to one. Check that {.field obs} contains catch numbers or survey indices at age, in the original observation units."
    ))
  }
  invisible(NULL)
}

.looks_like_age_composition <- function(data) {
  n_ages <- length(unique(data$age))
  if (n_ages < 2L) return(FALSE)

  years <- split(seq_len(nrow(data)), data$year)
  complete <- Filter(function(rows) {
    length(rows) == n_ages && !anyDuplicated(data$age[rows]) &&
      !anyNA(data$obs[rows])
  }, years)
  length(complete) >= 3L && all(vapply(complete, function(rows) {
    values <- data$obs[rows]
    sum(values > 0) >= 2L && abs(sum(values) - 1) <= 0.005
  }, logical(1)))
}

# Select stock or catch weights; stock is the fallback only when catch is absent.
.select_weights <- function(weight, type = "stock", fleet = NULL) {
  if (!"type" %in% names(weight)) return(weight)
  if (type == "catch" && !any(weight$type == "catch")) type <- "stock"
  out <- weight[weight$type == type, , drop = FALSE]
  if (type == "catch" && "fleet" %in% names(out) && any(!is.na(out$fleet))) {
    if (is.null(fleet)) cli::cli_abort("Select a fleet when catch weights are fleet-specific.")
    out <- out[!is.na(out$fleet) & out$fleet == fleet, , drop = FALSE]
  }
  out
}

.check_weight_fleets <- function(data) {
  w <- data$weight
  if (!"fleet" %in% names(w)) return(invisible(NULL))
  if (!"type" %in% names(w)) cli::cli_abort("weight$fleet requires type = 'stock' or 'catch'; stock weights have no fleet label.")
  label <- as.character(w$fleet)
  if (any(!is.na(label[w$type == "stock"]))) cli::cli_abort("Stock weights must have missing fleet labels.")
  catch <- label[w$type == "catch"]
  if (any(!is.na(catch) & !nzchar(trimws(catch)))) cli::cli_abort("Catch-weight fleet names must be nonempty, or NA for shared weights.")
  if (anyNA(catch) && any(!is.na(catch))) cli::cli_abort("Catch weights cannot mix shared rows and fleet-specific rows.")
  if (length(catch) && !anyNA(catch)) {
    fleets <- if ("fleet" %in% names(data$catch)) unique(as.character(data$catch$fleet)) else character()
    if (!setequal(unique(catch), fleets)) cli::cli_abort("Fleet-specific catch weights must name every declared catch fleet exactly.")
  }
  invisible(NULL)
}

