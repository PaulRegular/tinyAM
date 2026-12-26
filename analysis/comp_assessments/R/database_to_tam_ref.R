.tam_template_na <- function(x) {
  if (is.data.frame(x)) {
    keys <- c(
      "year", "age", "age_group", "age_block", "fleet", "survey",
      "sex", "region", "season", "samp_time", "q_block", "q_key",
      "par", "coef", "is_proj"
    )
    for (name in setdiff(names(x), keys)) x[[name]][] <- NA
    return(x)
  }
  if (is.list(x)) {
    x[] <- lapply(x, .tam_template_na)
    return(x)
  }
  if (is.atomic(x)) {
    x[] <- NA
    return(x)
  }
  NA
}

.tam_table_key <- function(x, columns) {
  do.call(paste, c(lapply(x[columns], function(value) {
    value <- as.character(value)
    value[is.na(value)] <- "<NA>"
    value
  }), sep = "\034"))
}

# Units describe the scale; source qualifications belong in notes. Only known
# plain counts with an explicit inference annotation are separated here.
.reference_count_units <- function(data) {
  if(is.null(data$unit))return(data)
  original <- as.character(data$unit)
  annotation <- "\\s*(\\(\\s*inferred\\b|;\\s*inferred\\b).*"
  tagged <- !is.na(original) & grepl(annotation,original,ignore.case=TRUE,perl=TRUE)
  if(!any(tagged))return(data)
  prefix <- trimws(sub(annotation,"",original,ignore.case=TRUE,perl=TRUE))
  scale <- tinyAM:::.unit_scale(prefix,"numbers")
  i <- which(tagged & is.finite(scale))
  if(!length(i))return(data)
  labels <- c("1"="fish","1000"="thousand fish","1e+06"="million fish","1e+09"="billion fish")
  data$unit <- original
  data$unit[i] <- unname(labels[as.character(scale[i])])
  if(is.null(data$notes))data$notes <- rep(NA_character_,nrow(data))
  data$notes <- as.character(data$notes)
  notes <- data$notes[i]
  notes[is.na(notes)] <- ""
  data$notes[i] <- paste0(notes,ifelse(nzchar(notes)," ",""),"Unit provenance: ",original[i])
  data
}

# The blue whiting assessment estimates IBWSS catchability with survey counts
# in millions and population numbers in thousands. Both comparison tiers plot
# the survey in thousands. Change only the copy used for official comparisons.
.ibwss_comparison_outputs <- function(source) {
  outputs <- source$outputs
  rows <- outputs$type %in% "catchability" & outputs$measure %in% "q" &
    outputs$survey %in% "IBWSS" & outputs$unit %in% "index per abundance unit"
  if (!any(rows)) return(outputs)

  survey <- source$inputs$survey %in% "IBWSS" & source$inputs$type %in% "index"
  abundance <- outputs$measure %in% "numbers_at_age"
  if (!identical(unique(source$inputs$unit[survey]), "million fish") ||
      !identical(unique(outputs$unit[abundance]), "thousand fish")) {
    cli::cli_abort("Check the IBWSS survey and population units before converting catchability.")
  }
  for (field in intersect(c("value", "se", "lwr", "upr"), names(outputs))) {
    outputs[[field]][rows] <- 1000 * outputs[[field]][rows]
  }
  outputs$unit[rows] <- "unitless"
  outputs$notes[rows] <- paste(outputs$notes[rows],
    "Converted q by 1000 for comparison with tinyAM's thousand-fish abundance scale.")
  outputs
}

.fill_tam_table <- function(template, source) {
  if (!nrow(template) || !nrow(source)) {
    return(template)
  }
  keys <- intersect(c(
    "year", "age", "age_group", "age_block", "fleet", "survey",
    "sex", "region", "season", "samp_time", "q_block", "q_key",
    "is_proj"
  ), intersect(names(template), names(source)))
  for (name in setdiff(names(source), names(template))) {
    template[[name]] <- source[[name]][rep(NA_integer_, nrow(template))]
  }
  if (!length(keys)) {
    return(template)
  }
  source_key <- .tam_table_key(source, keys)
  if (anyDuplicated(source_key)) {
    duplicate_keys <- unique(source_key[duplicated(source_key)])
    keep <- rep(TRUE, nrow(source))
    for (key in duplicate_keys) {
      rows <- which(source_key == key)
      derived <- if ("source_type" %in% names(source)) {
        rows[!is.na(source$source_type[rows]) &
          source$source_type[rows] == "derived_source_output"]
      } else {
        integer()
      }
      if (length(derived) != 1L) {
        cli::cli_abort("Assessment output rows do not map uniquely to the fitted template groups.")
      }
      keep[rows] <- FALSE
      keep[derived] <- TRUE
    }
    source <- source[keep, , drop = FALSE]
    source_key <- source_key[keep]
    if (anyDuplicated(source_key)) {
      cli::cli_abort("Assessment output rows do not map uniquely to the fitted template groups.")
    }
  }
  index <- match(.tam_table_key(template, keys), source_key)
  matched <- which(!is.na(index))
  for (name in setdiff(names(source), keys)) {
    template[[name]][matched] <- source[[name]][index[matched]]
  }
  template
}

.fill_tam_report_array <- function(x, table, years, ages) {
  if (!is.data.frame(table) || !all(c("year", "est") %in% names(table))) {
    return(x)
  }
  dimensions <- dim(x)
  if (length(dimensions) == 3L && setequal(names(dimnames(x)),c("year","age","fleet"))) {
    labels <- dimnames(x)
    if (!all(names(labels) %in% names(table))) return(x)
    coordinates <- vapply(names(labels),function(name)
      match(as.character(table[[name]]),labels[[name]]),integer(nrow(table)))
    take <- which(rowSums(is.na(coordinates)) == 0L)
    if (length(take)) x[coordinates[take,,drop=FALSE]] <- table$est[take]
    return(x)
  }
  if (length(dimensions) == 2L) {
    if (!"age" %in% names(table)) {
      return(x)
    }
    dim_names <- dimnames(x)
    year_dim <- match("year", names(dim_names))
    age_dim <- match("age", names(dim_names))
    if (is.na(year_dim)) year_dim <- which(dimensions == length(years))[1L]
    if (is.na(age_dim)) age_dim <- which(dimensions == length(ages))[1L]
    if (is.na(year_dim) || is.na(age_dim) || year_dim == age_dim) {
      return(x)
    }
    year_names <- dim_names[[year_dim]]
    age_names <- dim_names[[age_dim]]
    if (is.null(year_names)) year_names <- as.character(years)
    if (is.null(age_names)) age_names <- as.character(ages)
    row_index <- match(as.character(table$year), year_names)
    column_index <- match(as.character(table$age), age_names)
    take <- which(!is.na(row_index) & !is.na(column_index))
    if (length(take)) {
      coordinates <- matrix(NA_integer_, nrow = length(take), ncol = 2L)
      coordinates[, year_dim] <- row_index[take]
      coordinates[, age_dim] <- column_index[take]
      x[coordinates] <- table$est[take]
    }
    return(x)
  }
  if (is.null(dimensions) && length(x) == length(years)) {
    year_names <- names(x)
    if (is.null(year_names)) year_names <- as.character(years)
    index <- match(as.character(table$year), year_names)
    take <- which(!is.na(index))
    if (length(take)) x[index[take]] <- table$est[take]
  }
  x
}

.fill_tam_observation_outputs <- function(obs_pred, template_obs_pred, source) {
  for (name in c("catch", "index")) {
    target <- obs_pred[[name]]
    if (!is.data.frame(target)) next
    measure <- if (name == "catch") "predicted_catch" else "predicted_index"
    type <- if (name == "catch") "catch" else "index"
    dimension <- if (name == "catch") "fleet" else "survey"
    rows <- source[source$type == type & source$measure == measure, , drop = FALSE]
    keys <- c("year", "age")
    target_dimension <- if (dimension %in% names(target)) {
      as.character(target[[dimension]])
    } else {
      character()
    }
    has_dimension <- length(target_dimension) && any(
      !is.na(target_dimension) & nzchar(target_dimension)
    )
    if (has_dimension) keys <- c(keys, dimension)
    if (!nrow(rows) || !all(keys %in% names(target)) || !all(keys %in% names(rows))) next
    key <- .tam_table_key(rows, keys)
    if (anyDuplicated(key)) {
      cli::cli_abort("Assessment {measure} rows do not map uniquely to observations.")
    }
    index <- match(.tam_table_key(target, keys), key)
    matched <- which(!is.na(index))
    if (length(matched)) target$pred[matched] <- rows$value[index[matched]]
    obs_pred[[name]] <- target
  }

  target <- obs_pred$index
  template <- template_obs_pred$index
  rows <- source[source$type == "catchability" & source$measure == "q", , drop = FALSE]
  if (!is.data.frame(target) || !is.data.frame(template) || !nrow(rows) ||
    !all(c("survey", "age") %in% names(rows))) {
    return(obs_pred)
  }

  for (i in seq_len(nrow(target))) {
    survey_rows <- which(
      as.character(rows$survey) == as.character(template$survey[i])
    )
    observation_age <- suppressWarnings(as.integer(as.character(template$age[i])))
    age_match <- vapply(survey_rows, function(j) {
      group <- if ("age_group" %in% names(rows)) {
        trimws(as.character(rows$age_group[j]))
      } else {
        ""
      }
      if (!is.na(group) && nzchar(group)) {
        bounds <- regmatches(group, regexec("^([0-9]+)-([0-9]+)$", group))[[1L]]
        if (length(bounds) == 3L) {
          return(observation_age >= as.integer(bounds[[2L]]) &&
            observation_age <= as.integer(bounds[[3L]]))
        }
        plus <- regmatches(group, regexec("^([0-9]+)\\+$", group))[[1L]]
        if (length(plus) == 2L) {
          return(observation_age >= as.integer(plus[[2L]]))
        }
      }
      source_age <- suppressWarnings(as.integer(as.character(rows$age[j])))
      !is.na(source_age) && !is.na(observation_age) && source_age == observation_age
    }, logical(1))
    candidates <- survey_rows[age_match]
    if ("year" %in% names(rows)) {
      year <- suppressWarnings(as.integer(as.character(rows$year[candidates])))
      exact_year <- candidates[!is.na(year) & year == as.integer(template$year[i])]
      if (length(exact_year)) {
        candidates <- exact_year
      } else {
        candidates <- candidates[is.na(year)]
      }
    }
    if (length(candidates) > 1L) {
      group <- if ("age_group" %in% names(rows)) {
        unique(trimws(as.character(rows$age_group[candidates])))
      } else {
        character()
      }
      fields <- intersect(
        c("value", "se", "lwr", "upr", "unit", "source_reference", "notes"),
        names(rows)
      )
      same_estimate <- length(group) == 1L && !is.na(group) && nzchar(group) &&
        all(vapply(fields, function(field) {
          length(unique(rows[[field]][candidates])) == 1L
        }, logical(1)))
      bounds <- if (same_estimate) {
        regmatches(group, regexec("^([0-9]+)-([0-9]+)$", group))[[1L]]
      } else {
        character()
      }
      if (length(bounds) == 3L) {
        representative <- candidates[
          suppressWarnings(as.integer(as.character(rows$age[candidates]))) ==
            as.integer(bounds[[2L]])
        ]
        if (length(representative) == 1L) candidates <- representative
      }
      if (length(candidates) > 1L) {
        cli::cli_abort("Assessment q rows do not map uniquely to observations.")
      }
    }
    if (length(candidates) != 1L) next

    row <- rows[candidates, , drop = FALSE]
    target$q[i] <- row$value
    if ("unit" %in% names(row) && "q_unit" %in% names(target)) {
      target$q_unit[i] <- as.character(row$unit)
    }
    if ("se" %in% names(row) && "q_se" %in% names(target) &&
      is.finite(row$se) && is.finite(row$value)) {
      scale <- if ("q_se_scale" %in% names(template)) {
        as.character(template$q_se_scale[i])
      } else {
        ""
      }
      target$q_se[i] <- switch(
        scale,
        log = row$se / row$value,
        logit = row$se / (row$value * (1 - row$value)),
        identity = row$se,
        row$se
      )
    }
    for (field in c("q_lwr", "q_upr")) {
      source_field <- sub("^q_", "", field)
      if (field %in% names(target) && source_field %in% names(row)) {
        target[[field]][i] <- row[[source_field]]
      }
    }
  }
  obs_pred$index <- target
  obs_pred
}

.fill_tam_reference_report <- function(rep, pop, years, ages) {
  aliases <- tinyAM:::.population_summary_names
  tables <- intersect(unname(aliases), names(pop))
  names(pop)[match(tables, names(pop))] <- names(aliases)[match(tables, aliases)]
  for (name in intersect(names(rep), names(pop))) {
    rep[[name]] <- .fill_tam_report_array(rep[[name]], pop[[name]], years, ages)
  }
  rep
}

database_to_tam_ref <- function(assessment_id, outputs, obs = NULL, years = NULL,
                                ages = NULL, terminal_year = NULL,
                                age_plus_group = NULL,
                                comparison_scales = NULL, template = NULL,
                                assumptions = NULL,
                                comparison_aggregates = character(),
                                comparison_age_groups = list(),
                                comparison_definitions = list()) {
  required <- c(
    "assessment_id", "type", "measure", "year", "age", "age_group",
    "value", "se", "lwr", "upr", "unit"
  )
  missing <- setdiff(required, names(outputs))
  if (length(missing)) {
    cli::cli_abort("outputs is missing required columns: {paste(missing, collapse = ', ')}")
  }
  if (length(assessment_id) != 1L || is.na(assessment_id) || !nzchar(assessment_id)) {
    cli::cli_abort("assessment_id must be one non-empty value.")
  }
  if (!is.null(template) &&
    (!is.list(template) ||
      !all(c("dat", "pop", "rep", "obs_pred", "fixed_par", "random_par") %in% names(template)))) {
    cli::cli_abort("template must be a fitted tinyAM object with its reporting components.")
  }

  source <- outputs[!is.na(outputs$assessment_id) &
    outputs$assessment_id == assessment_id, , drop = FALSE]
  if (!nrow(source)) cli::cli_abort("No output rows found for assessment_id {.val {assessment_id}}.")
  source$year <- suppressWarnings(as.integer(as.character(source$year)))
  source$age <- suppressWarnings(as.integer(as.character(source$age)))
  source$value <- suppressWarnings(as.numeric(as.character(source$value)))
  source$se <- suppressWarnings(as.numeric(as.character(source$se)))
  source$lwr <- suppressWarnings(as.numeric(as.character(source$lwr)))
  source$upr <- suppressWarnings(as.numeric(as.character(source$upr)))

  if (is.null(years)) {
    years <- if (is.null(template)) sort(unique(source$year[!is.na(source$year)])) else template$dat$years
  }
  if (is.null(ages)) {
    ages <- if (is.null(template)) sort(unique(source$age[!is.na(source$age)])) else template$dat$ages
    if (!length(ages) && !is.null(obs$weight$age)) ages <- sort(unique(obs$weight$age))
  }
  for (name in c("years", "ages")) {
    value <- get(name)
    if (!is.numeric(value) || anyNA(value) || any(!is.finite(value)) ||
      any(value != as.integer(value)) || anyDuplicated(value) ||
      (length(value) > 1L && any(diff(value) != 1L))) {
      cli::cli_abort("{name} must be a consecutive sequence of whole numbers.")
    }
  }
  years <- as.integer(years)
  ages <- as.integer(ages)
  if (!is.null(template) &&
    (!identical(years, as.integer(template$dat$years)) ||
      !identical(ages, as.integer(template$dat$ages)))) {
    cli::cli_abort("Requested years and ages must match the fitted template.")
  }
  if (!is.null(age_plus_group) &&
    (length(age_plus_group) != 1L || !is.numeric(age_plus_group) ||
      !is.finite(age_plus_group) || age_plus_group != as.integer(age_plus_group) ||
      !age_plus_group %in% ages)) {
    cli::cli_abort("age_plus_group must be one of the requested model ages.")
  }
  if (is.null(terminal_year)) terminal_year <- if (length(years)) max(years) else NA_integer_
  if (!is.null(comparison_scales)) {
    if (!is.numeric(comparison_scales) || is.null(names(comparison_scales)) ||
      any(!nzchar(names(comparison_scales))) || anyDuplicated(names(comparison_scales)) ||
      any(!is.finite(comparison_scales)) || any(comparison_scales <= 0)) {
      cli::cli_abort("comparison_scales must be NULL or a named vector of positive finite numbers.")
    }
  }

  age_label <- function(rows) {
    age <- as.character(rows$age)
    grouped <- (is.na(age) | !nzchar(age)) &
      !is.na(rows$age_group) & nzchar(as.character(rows$age_group))
    age[grouped] <- as.character(rows$age_group[grouped])
    if (all(is.na(age) | grepl("^[0-9]+$", age))) {
      suppressWarnings(as.integer(age))
    } else {
      age
    }
  }
  reporting_table <- function(rows) {
    if (!nrow(rows)) {
      return(NULL)
    }
    out <- data.frame(
      year = rows$year,
      age = age_label(rows),
      est = rows$value,
      se = rows$se,
      se_scale = NA_character_,
      lwr = rows$lwr,
      upr = rows$upr,
      unit = rows$unit,
      source_type = rows$source_type,
      source_reference = rows$source_reference,
      notes = rows$notes,
      is_proj = !is.na(rows$year) & !is.na(terminal_year) & rows$year > terminal_year,
      stringsAsFactors = FALSE
    )
    if (all(is.na(out$age))) out$age <- NULL
    dimensions <- intersect(c("age_group", "fleet", "survey", "sex", "region", "season"), names(rows))
    for (name in dimensions) {
      value <- as.character(rows[[name]])
      if (any(!is.na(value) & nzchar(value))) out[[name]] <- value
    }
    .reference_count_units(out)
  }

  measure_map <- c(
    numbers_at_age = "N",
    fishing_mortality_at_age = "F",
    natural_mortality_at_age = "M",
    SSB = "ssb",
    recruitment = "recruitment",
    total_biomass = "biomass",
    total_numbers = "abundance",
    biomass_at_age = "B",
    biomass_by_age_group = "B",
    mature_biomass_at_age = "S",
    total_mortality_at_age = "Z",
    Fbar = "F_bar",
    Mbar = "M_bar",
    Zbar = "Z_bar"
  )
  type_map <- c(
    numbers_at_age = "population",
    fishing_mortality_at_age = "mortality",
    natural_mortality_at_age = "mortality",
    SSB = "biomass",
    recruitment = "recruitment",
    total_biomass = "biomass",
    total_numbers = "population",
    biomass_at_age = "biomass",
    biomass_by_age_group = "biomass",
    mature_biomass_at_age = "biomass",
    total_mortality_at_age = "mortality",
    Fbar = "mortality",
    Mbar = "mortality",
    Zbar = "mortality"
  )
  pop <- list()
  for (measure in names(measure_map)) {
    rows <- source[source$measure == measure &
      source$type == unname(type_map[[measure]]), , drop = FALSE]
    if (nrow(rows)) pop[[unname(measure_map[[measure]])]] <- reporting_table(rows)
  }
  if (!is.null(pop$F$fleet)) {
    labeled <- !is.na(pop$F$fleet) & nzchar(pop$F$fleet)
    fleets <- unique(pop$F$fleet[labeled])
    if (length(fleets) > 1L || (length(fleets) && isTRUE(template$dat$has_fleet))) {
      if (isTRUE(template$dat$has_fleet) && !all(fleets %in% template$dat$fleets)) {
        cli::cli_abort("Source F fleet names must match the fitted catch fleets; supply an explicit source-label mapping.")
      }
      pop$F_fleet <- pop$F[labeled,,drop=FALSE]
      pop["F"] <- list(if(any(!labeled))pop$F[!labeled,,drop=FALSE] else NULL)
      # Component rates are not silently reconstructed as a stock-wide source F.
    }
  }
  native_pop <- pop

  # Recruitment on the model grid is N at its first age in the same year.
  if (length(ages)) {
    recruitment_age <- unique(stats::na.omit(pop$recruitment$age))
    if (!length(recruitment_age) && !is.null(assumptions)) {
      value <- unique(assumptions$value[assumptions$setting == "recruitment_age"])
      if (length(value) == 1L && grepl("^[0-9]+$", value)) recruitment_age <- as.integer(value)
    }
    if (length(recruitment_age) != 1L || recruitment_age != min(ages)) {
      n <- pop$N
      if (!is.null(n)) {
        at_age <- suppressWarnings(as.integer(as.character(n$age))) == min(ages)
        if ("age_group" %in% names(n)) {
          grouped <- !is.na(n$age_group) & nzchar(n$age_group) &
            n$age_group != as.character(n$age)
          at_age <- at_age & !grouped
        }
        n <- n[which(at_age), , drop = FALSE]
      }
      if (!is.null(n) && nrow(n)) {
        n$notes <- paste(
          n$notes, "Comparable recruitment: official beginning-of-year N at age",
          min(ages), "in the same calendar year; native recruitment is retained separately."
        )
        pop$recruitment <- n
      } else {
        pop$recruitment <- NULL
      }
    } else if (is.null(pop$recruitment$age)) {
      pop$recruitment$age <- rep(min(ages), nrow(pop$recruitment))
    }
  }

  source_m_status <- attr(obs, "translation")$M$status
  if (is.null(pop$M) && !is.null(obs$pop_covariates$M_assumption) &&
    identical(source_m_status, "fixed_numerical_input")) {
    m <- unique(obs$pop_covariates[c("year", "age", "M_assumption")])
    names(m)[[3L]] <- "est"
    m$year <- as.integer(m$year)
    m$se <- NA_real_
    m$se_scale <- NA_character_
    m$lwr <- NA_real_
    m$upr <- NA_real_
    m$unit <- "per year"
    m$source_type <- "translated_source_input"
    provenance <- attr(obs, "translation")$source_provenance
    m$source_reference <- if (is.null(provenance)) {
      NA_character_
    } else {
      paste(unique(provenance$source_reference[provenance$component == "M"]), collapse = "; ")
    }
    m$notes <- "Fixed natural mortality input; not an estimated output."
    m$is_proj <- FALSE
    pop$M <- m[c(
      "year", "age", "est", "se", "se_scale", "lwr", "upr",
      "unit", "source_type", "source_reference", "notes", "is_proj"
    )]
  }

  if (!is.null(age_plus_group)) {
    source_n <- pop$N
    for (metric in intersect(c("N", "F", "F_fleet", "M", "Z", "B", "S"), names(pop))) {
      x <- pop[[metric]]
      age_number <- suppressWarnings(as.integer(as.character(x$age)))
      in_plus <- !is.na(age_number) & age_number >= age_plus_group
      if (!any(in_plus)) next
      lower <- x[!in_plus, , drop = FALSE]
      plus <- x[in_plus, , drop = FALSE]
      expected_ages <- unique(age_number[in_plus])
      by_year <- if(metric == "F_fleet")split(plus,interaction(plus$year,plus$fleet,drop=TRUE)) else split(plus,plus$year)
      rows <- lapply(by_year, function(group) {
        row <- group[1L, , drop = FALSE]
        values <- group$est
        collapsed <- nrow(group) > 1L
        complete <- all(is.finite(values)) && age_plus_group %in% group$age &&
          (!collapsed || setequal(as.integer(as.character(group$age)), expected_ages))
        if (!complete) {
          row$est <- NA_real_
        } else if (!collapsed) {
          row$est <- values[[1L]]
        } else if (metric %in% c("F", "F_fleet", "M", "Z")) {
          # A shared rate is unchanged by aggregation, even when older N is
          # reported only as a plus group (as in the BSAI POP reference).
          weights <- source_n$est[match(
            paste(group$year, as.integer(as.character(group$age))),
            paste(source_n$year, source_n$age)
          )]
          weights <- suppressWarnings(as.numeric(weights))
          if (length(unique(values)) == 1L) {
            row$est <- values[[1L]]
          } else if (length(weights) != length(values) || any(!is.finite(weights)) ||
            any(weights < 0) || sum(weights) <= 0) {
            row$est <- NA_real_
          } else {
            row$est <- stats::weighted.mean(values, weights)
          }
        } else {
          row$est <- sum(values)
        }
        row$age <- age_plus_group
        if ("age_group" %in% names(row)) row$age_group <- paste0(age_plus_group, "+")
        if (collapsed || !complete) {
          row$se <- row$lwr <- row$upr <- NA_real_
          if ("source_reference" %in% names(row)) {
            row$source_reference <- paste(unique(group$source_reference), collapse = "; ")
          }
        }
        source_notes <- if ("notes" %in% names(group)) {
          unique(group$notes[!is.na(group$notes) & nzchar(group$notes)])
        } else {
          character()
        }
        transformation_note <- if (collapsed) {
          paste0(
            "Collapsed ", nrow(group), " source ages for comparison with the tinyAM plus age; ",
            if (metric %in% c("F", "F_fleet", "M", "Z")) {
              if (length(unique(values)) == 1L && complete) {
                "The rate is constant across these ages; it is retained without N weights. Uncertainty is not combined."
              } else {
                "Mortality is N-weighted and uncertainty is not combined."
              }
            } else {
              "values are summed and uncertainty is not combined."
            }
          )
        } else {
          if (complete) {
            paste0(
              "One source row at age ", age_plus_group,
              " was retained without aggregation."
            )
          } else {
            "Incomplete source ages or values; the plus-group estimate is unavailable."
          }
        }
        if ("notes" %in% names(row)) {
          row$notes <- paste(c(source_notes, transformation_note), collapse = " ")
        }
        row
      })
      pop[[metric]] <- do.call(rbind, c(list(lower), rows))
      rownames(pop[[metric]]) <- NULL
    }
  }

  # Preserve source groups for comparison construction, then fill model grids.
  source_pop <- lapply(pop, function(x) x[x$year %in% years, , drop = FALSE])
  age_metrics <- c("N", "F", "F_fleet", "M", "Z", "B", "S")
  for (name in names(pop)) {
    x <- source_pop[[name]]
    if (is.null(x)) next
    age_specific <- name %in% age_metrics
    if (age_specific) {
      if ("age_group" %in% names(x)) {
        grouped <- !is.na(x$age_group) & grepl("^[0-9]+\\+$", x$age_group)
        start <- suppressWarnings(as.integer(sub("\\+$", "", x$age_group)))
        x <- x[!grouped | start == max(ages), , drop = FALSE]
      }
      x$age <- suppressWarnings(as.integer(as.character(x$age)))
      x <- x[x$age %in% ages, , drop = FALSE]
      grid <- if(name == "F_fleet")expand.grid(year=years,age=ages,
        fleet=if(isTRUE(template$dat$has_fleet))template$dat$fleets else unique(x$fleet),
        KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE) else
        expand.grid(year = years, age = ages, KEEP.OUT.ATTRS = FALSE)
    } else {
      grid <- data.frame(year = years)
      if (name == "recruitment" && length(ages)) grid$age <- min(ages)
      # Native aggregate age labels are metadata, not individual fish ages.
      if (name != "recruitment") x$age <- NULL
    }
    grid$est <- NA_real_
    grid$se <- grid$lwr <- grid$upr <- NA_real_
    grid$se_scale <- NA_character_
    grid$is_proj <- grid$year > terminal_year
    pop[[name]] <- .fill_tam_table(grid, x)
  }

  if (is.null(template)) {
    obs_pred <- lapply(obs[c("catch", "index")], function(x) {
      if (is.null(x)) {
        return(NULL)
      }
      x$pred <- NA_real_
      x$sd <- NA_real_
      x$std_res <- NA_real_
      x$osa_res <- NA_real_
      x$is_proj <- !is.na(x$year) & !is.na(terminal_year) & x$year > terminal_year
      if ("survey" %in% names(x)) {
        x$q <- NA_real_
        x$q_unit <- NA_character_
      }
      x
    })
    fixed_par <- data.frame(
      par = character(), coef = character(), est = numeric(),
      se = numeric(), se_scale = character(), lwr = numeric(),
      upr = numeric(), stringsAsFactors = FALSE
    )
    out <- list(
      call = match.call(),
      dat = list(
        obs = obs, years = years, ages = ages,
        is_proj = !is.na(terminal_year) & years > terminal_year
      ),
      pop = pop, obs_pred = obs_pred, fixed_par = fixed_par, random_par = list()
    )
  } else {
    out <- .tam_template_na(template)
    out$call <- match.call()
    out$dat$obs <- if (is.null(obs)) template$dat$obs else obs
    out$dat$years <- template$dat$years
    out$dat$ages <- template$dat$ages
    out$dat$is_proj <- template$dat$is_proj

    for (name in names(template$obs_pred)) {
      input <- template$obs_pred[[name]]
      target <- out$obs_pred[[name]]
      if (!is.data.frame(input) || !is.data.frame(target)) next
      copy <- intersect(c(
        "year", "age", "fleet", "survey", "samp_time", "q_block",
        "q_key", "q_se_scale", "is_proj", "obs"
      ), names(input))
      target[copy] <- input[copy]
      out$obs_pred[[name]] <- target
    }

    out$obs_pred <- .fill_tam_observation_outputs(
      out$obs_pred, template$obs_pred, source
    )

    for (name in names(pop)) {
      source_table <- pop[[name]]
      if (is.data.frame(source_table) && "age_group" %in% names(source_table)) {
        group <- as.character(source_table$age_group)
        is_group <- grepl("^[0-9]+\\+$", group)
        group_start <- suppressWarnings(as.integer(sub("\\+$", "", group)))
        model_plus <- if (length(template$dat$ages)) max(template$dat$ages) else NA_integer_
        source_table <- source_table[!is_group | group_start == model_plus, , drop = FALSE]
      }
      if (is.data.frame(source_table) && !nrow(source_table)) source_table <- NULL
      if (is.data.frame(out$pop[[name]]) && is.data.frame(source_table)) {
        out$pop[[name]] <- .fill_tam_table(out$pop[[name]], source_table)
      } else {
        out$pop[[name]] <- source_table
      }
    }
  }

  out$comparison_scales <- comparison_scales
  attr(out, "native_pop") <- native_pop
  attr(out, "source_pop") <- source_pop
  if (!is.null(template)) {
    common <- .tam_reference_comparisons(
      template, out,
      assumptions = assumptions,
      comparison_aggregates = comparison_aggregates,
      comparison_age_groups = comparison_age_groups,
      comparison_definitions = comparison_definitions
    )
    out$comparisons <- common
    out$comparison_scales <- attr(common, "scales")
    # Dashboard population totals accompany the full fitted age range.
    # Only the comparison tables use explicitly restricted age ranges.
    restricted <- vapply(comparison_definitions, function(x) !is.null(x$ages), logical(1))
    if (any(restricted)) {
      common <- .tam_reference_comparisons(
        template, out, assumptions = assumptions,
        comparison_aggregates = comparison_aggregates,
        comparison_age_groups = comparison_age_groups,
        comparison_definitions = comparison_definitions[!restricted]
      )
    }
    for (metric in intersect(
      c("abundance", "biomass", "ssb", "F_bar", "M_bar"),
      names(out$pop)
    )) {
      rows <- common[common$metric == metric & !is.na(common$year), , drop = FALSE]
      tab <- out$pop[[metric]]
      if (!is.data.frame(tab) || !"year" %in% names(tab)) next
      index <- match(tab$year, rows$year)
      tab$est <- rows$source[index]
      tab$unit <- rows$unit[index]
      tab$se <- tab$lwr <- tab$upr <- NA_real_
      tab$definition <- rows$definition[index]
      tab$comparison_status <- rows$comparison_status[index]
      tab$notes <- rows$reason[index]
      tab$source_type <- "common_definition_comparison"
      tab$figure_derived <- rows$figure_derived[index]
      out$pop[[metric]] <- tab
    }
  }
  if (!is.null(template)) {
    # Keep native outputs in attributes; all displayed comparisons use the
    # same thousands-of-fish / tonnes convention as translated inputs.
    out$comparison_scales <- numeric()
    for (name in names(out$pop)) {
      kind <- if (name %in% c("N", "N_plus", "recruitment", "abundance", "total_catch", "total_catch_pred")) {
        "numbers"
      } else if (name %in% c("biomass", "B", "ssb", "S", "total_yield", "total_yield_pred")) {
        "mass"
      } else next
      target <- if (kind == "numbers") "thousand fish" else "tonnes"
      out$pop[[name]] <- tinyAM:::.convert_report_units(out$pop[[name]], target, kind)
      current <- template$pop[[name]]
      unit <- unique(current$unit[!is.na(current$unit)])
      if (length(unit) == 1L) out$comparison_scales[name] <-
        tinyAM:::.unit_scale(unit, kind) / tinyAM:::.unit_scale(target, kind)
    }
    out$rep <- .fill_tam_reference_report(out$rep, out$pop,
      template$dat$years, template$dat$ages)
  }
  class(out) <- c("tam_ref", "list")
  out
}
