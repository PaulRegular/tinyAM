#' Random effects in model formulas
#'
#' @description
#' Allow catchability to vary among groups or through time without fitting an
#' unrelated fixed coefficient for every value. Use these markers as additive
#' terms in `index_settings$q_form`, `F_settings$mu_form`, or
#' `M_settings$mu_form`, `catch_settings$sd_form`, or `index_settings$sd_form`;
#' ordinary formula terms supply the baseline.
#' Recruitment uses a separate named residual process in `R_settings`;
#' see [recruitment_formulas] for its initial-state convention.
#'
#' @details
#' `iid(x)` gives each level an independent, mean-zero Normal effect.
#' `(1 | group)` is shorthand for `iid(group)`. `rw(x)` allows changes to persist:
#' its first effect is zero and successive increments are independent Normal
#' variables. `ar1(x)` describes fluctuations that tend to return to zero; its
#' first state has the stationary Normal distribution. Estimated AR1 correlation
#' is between zero and one. Integer numeric coordinates preserve calendar gaps;
#' ordered factors use their declared order. RWs and AR1 need ordered coordinates.
#'
#' Gaussian effects are added on the selected log/logit scale, not the q scale.
#' Numeric `by` multiplies one shared trajectory by that covariate. Factor or
#' character `by` gives independent group trajectories sharing one SD and, for
#' AR1, one correlation. IID/AR1 effects are not forcibly centered. SD is estimated
#' unless supplied: marginal SD for IID, increment/innovation SD for RW/AR1.
#'
#' Terms must be additive, with bare column names. Unsupported aliases and
#' observation-specific IID effects indistinguishable from estimated observation
#' error are rejected. For sparse data, simpler formulas or supplied process SDs
#' may be necessary. Passing design checks does not establish biological
#' identifiability; inspect [check_tam()].
#' With a logit link, fitting warns when observation-specific IID variation and
#' observation SD are both estimated. Even with a nonlinear link, these sources
#' of variation can be hard to separate. For catchability effects, fitting
#' also flags groups with fewer than five observed levels when it estimates
#' the process SD or correlation. A level counts if a historical observation
#' enters the likelihood with a nonzero effect multiplier. Sampled zeros count
#' for delta and Tweedie families. Missing observations, structural zeros and
#' projection years do not count. These warnings are advisory.
#'
#' Forecast states follow the same normalized process density and are integrated
#' out when there are no observations. At the fitted mode, new IID levels have
#' zero effect, RW holds its last level, and AR1 decays toward zero. Simulation
#' includes future process variation. These are conditional predictions on the
#' link scale, not marginal response-scale means.
#'
#' For F and M means, effects are added to log mean mortality. The absolute
#' latent states remain `log_f` and `log_m`; their residuals are calculated
#' relative to the resulting mean surfaces. A shared `rw(year)` or `ar1(year)`
#' can describe a population-wide change while `process = "iid"` represents
#' independent residual fluctuations by age (F) or age block (M).
#' M also supports structured means with `process = "off"`.
#' Existing supplied M is an offset: `~ 0 + rw(year)` modifies it without
#' estimating another baseline. Effects must be constant within each fitted
#' M age block. Use a categorical age column for separate trajectories;
#' numeric `by = age` instead multiplies one shared trajectory by age.
#'
#' One temporal mean term is permitted on each set of applicable F/M rows,
#' with IID residuals or the residual process off. Disjoint [for_fleet()] scopes
#' can therefore have different temporal means. Structured means with RW/AR1 residuals are
#' rejected pending evidence that both temporal components can be separated,
#' except for the age-group M random slopes described below.
#' Two estimated IID variances on the same states are also rejected.
#' Known design redundancies are checked, but sparse observations and the
#' trade-off between F, M, recruitment and catchability can still make a
#' numerically converged model weakly identified. Use recovery simulations
#' before interpreting separate process components.
#' Fitting warns when M mean and IID residual SDs are both estimated, or when
#' both F and M mean SDs are estimated. Recovery experiments found weak
#' separation of small M components and imprecise AR1 persistence; begin with
#' mean-only M and add residual variation only when supported by the data.
#' [check_tam()] retains these cautions and flags wide SD/correlation intervals.
#' Warnings do not change the fitted model or establish non-identifiability.
#'
#' ## M covariate slopes with AR1 residuals
#'
#' M process `"ar1"` or `"cor_ar1"` also permits one
#' `iid(age_group, by = covariate)` mean term. Each age-defined group receives
#' one slope, reused across years; the numeric covariate multiplies it.
#' Store both columns in `data$pop_covariates`. Group membership must be constant
#' through time at each age. Supplied M, ordinary terms and random slopes must
#' all agree within each M state block: `age_breaks` still pools actual M,
#' not just its unexplained deviations. Use finer breaks for distinct age slopes.
#'
#' For example, `~ 0 + capelin + iid(M_age_group, by = capelin)` gives
#' \deqn{\log M_{a,y} = \log M^{\mathrm{sup}}_{a,y}
#'       + (\beta + u_{g(a)})x_{a,y} + \eta_{M,a,y},
#'       \qquad u_g \sim N(0,\sigma_u^2).}
#' The residual matrix \eqn{\eta} retains the existing stationary age/year AR1
#' distribution and innovation-scale SD. Random slopes are independent of it.
#' The ordinary covariate term estimates the common slope \eqn{\beta}; omit
#' that term to centre slopes on zero. No common slope, covariate centring,
#' sign restriction or covariate transformation is added automatically.
#' Supplied covariates remain external inputs, not functions recalculated from
#' the fitted population. Simulation draws one slope per group before drawing
#' the M states. Supply future M covariates in `pop_covariates` rows with
#' `is_proj = TRUE`. Otherwise projections use terminal values.
#'
#' This combination is experimental. Persistent covariates may be difficult to
#' distinguish from persistent M deviations. Fitting and [check_tam()] flag it,
#' and flag fewer than five informative slope groups when estimating their SD.
#' Several ages sharing one M state do not increase the number of independent
#' groups. Inspect uncertainty and compare a common fixed-slope model.
#' With a positive-definite uncertainty calculation, [check_tam()] also applies
#' the existing wide-SD and AR1-interval cautions to these M residual parameters.
#' Other Gaussian means with AR1 residuals, multiple random-slope terms and the
#' corresponding F extension remain unsupported.
#'
#' In observation dispersion formulas, Gaussian effects modify a positive scale:
#' \eqn{\log d_i = \log d_i^{\mathrm{sup}} +
#' \mathbf X_i^{\mathsf T}\boldsymbol\beta + h_i}.
#' The [observation family][observation_families] defines this scale: log-SD
#' for lognormal positives, CV for Gamma positives, or square root of dispersion
#' for Tweedie. A positive effect increases spread while retaining the family's
#' interpretation of the population prediction. For example, `~ iid(age)`
#' partially pools dispersion across ages,
#' while `~ survey + rw(age, by = survey)` gives separate smooth age patterns.
#' Dispersion remains positive. Supplied scales are offsets and remove the
#' ordinary intercept, as for fixed dispersion formulas. The effect's process
#' SD describes variation in log dispersion, not observation error itself.
#' There is no requirement that the age curve rise at either tail; a quadratic
#' fixed age term is also a useful simpler alternative when that pattern is expected.
#' For penalized univariate `s()` or age-year `t2()` terms on log dispersion,
#' see [smooth_formulas]. Generalized gamma uses one constant Prentice scale
#' per series; random effects and smooths on that scale are not supported.
#' Observation correlation is separate: `cor_str = "ar1"` applies only to
#' ordinary lognormal series, including those in mixed-family fits.
#'
#' One RW/AR1 term is initially allowed per observation dispersion surface. `mono()`
#' and the parametric [catchability_curves] apply to F or q. Replication across
#' years at each age helps estimate residual spread; a few ages give little information about
#' AR1 persistence. Fitting warns about levels with fewer than three observations
#' and estimated processes with fewer than five observed levels per group.
#' These descriptive cautions exclude missing observations and projections.
#' They count only positive observations, except that Tweedie zeros also inform
#' dispersion.
#' Observation-specific random SDs are scale mixtures, not the same variance
#' component as an additive Gaussian random mean; they are permitted with a
#' sparse-support warning. SD effects are integrated using RTMB's Laplace
#' approximation, so recovery checks are especially useful with sparse data.
#' This extension does not introduce formulas for latent N/F/M process SDs.
#' Estimated catch-SD age random walks also trigger an advisory: full-model
#' recovery simulations frequently failed when F was estimated jointly, despite
#' good isolated recovery. Compare IID age effects or a fixed age curve and
#' inspect numerical diagnostics. This caution does not forbid the model.
#'
#' @param x Column in the relevant observation table defining levels (IID) or
#'   ordered steps (RW/AR1).
#' @param by Optional column: numeric multiplier or categorical groups.
#' @param sd Optional positive fixed process SD. `NULL` estimates it.
#' @param phi Optional fixed AR1 correlation in `[0, 1)`. `NULL` estimates it.
#' @return Formula markers; direct calls raise an error.
#' @examples
#' ~ survey + iid(year, by = survey)
#' ~ survey + rw(year, by = survey)
#' ~ survey + ar1(year, by = survey)
#' ~ survey + (1 | vessel)
#' # F_settings = list(process = "iid", mu_form = ~ factor(age) + rw(year))
#' # M_settings = list(process = "off", mu_supplied = ~ I(0.2),
#' #                   mu_form = ~ 0 + ar1(year))
#' # M_settings = list(process = "ar1", mu_supplied = ~ I(0.3),
#' #   mu_form = ~ 0 + capelin + iid(M_age_group, by = capelin))
#' # catch_settings = list(sd_form = ~ iid(age))
#' # index_settings = list(q_form = ~ survey,
#' #                       sd_form = ~ survey + ar1(age, by = survey))
#' @seealso [catchability_curves], [prepare_tam()], [fit_tam()], [check_tam()]
#' @name formula_effects
#' @export
iid <- function(x, by = NULL, sd = NULL) .formula_marker_error("iid")

#' @rdname formula_effects
#' @export
rw <- function(x, by = NULL, sd = NULL) .formula_marker_error("rw")

#' @rdname formula_effects
#' @export
ar1 <- function(x, by = NULL, sd = NULL, phi = NULL) .formula_marker_error("ar1")

#' @rdname catchability_curves
#' @name catchability_curves
#' @export
logistic <- function(x, by = NULL) .formula_marker_error("logistic")

.formula_marker_error <- function(term) {
  cli::cli_abort("{term}() is a formula marker. Use Gaussian terms in q_form, F/M mu_form, or catch/index sd_form; logistic() belongs in q_form or F mu_form.")
}

.formula_call_name <- function(x) {
  if (!is.call(x)) {
    return("")
  }
  fun <- x[[1L]]
  if (is.symbol(fun)) {
    return(as.character(fun))
  }
  if (is.call(fun) && as.character(fun[[1L]]) %in% c("::", ":::") &&
    identical(fun[[2L]], as.name("tinyAM"))) {
    return(as.character(fun[[3L]]))
  }
  ""
}

.q_observation_support <- function(data) {
  support <- attr(data, "observation_support")
  if (!is.null(support)) return(support)
  if (is.null(data$obs)) return(rep(TRUE, nrow(data)))
  is.finite(data$obs) & data$obs > 0
}

.parse_q_formula <- function(formula, data, fixed_design = .projection_model_matrix, scope = NULL) {
  if (!inherits(formula, "formula")) cli::cli_abort("{.arg q_form} must be a formula.")
  if (.contains_scope(formula)) return(.scoped_q_design(formula,data,fixed_design,scope))
  if (any(c("bh", "ricker") %in% all.names(formula))) {
    cli::cli_abort("bh() and ricker() are restricted to R_settings$mu_form.")
  }
  special <- c(.model_feature_choices$formula_process,
    .model_feature_choices$selectivity_curve, .model_feature_choices$smooth, "q_power", "|", "te", "ti")
  contains <- function(x) {
    is.call(x) && (.formula_call_name(x) %in% special ||
      any(vapply(as.list(x)[-1L], contains, logical(1))))
  }
  if (!contains(formula)) {
    return(.parse_mono_q_formula(formula, data, fixed_design))
  }
  if (length(formula) != 2L) cli::cli_abort("Structured {.arg q_form} must be one-sided.")
  specs <- list()
  column <- function(x, label) {
    if (!is.symbol(x) || !as.character(x) %in% names(data)) {
      cli::cli_abort("Structured {.arg {label}} must name an existing observation column.")
    }
    as.character(x)
  }
  fixed <- function(x, label, upper = Inf, allow_zero = FALSE) {
    if (is.null(x) || identical(x, quote(NULL))) {
      return(NULL)
    }
    value <- tryCatch(eval(x, envir = environment(formula)), error = function(e) NULL)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || (!allow_zero && value == 0) || value >= upper) {
      cli::cli_abort("{label} must be one finite {if (allow_zero) 'non-negative' else 'positive'} number below {upper}.")
    }
    value
  }
  strip <- function(x) {
    if (!contains(x)) {
      return(x)
    }
    type <- .formula_call_name(x)
    if (type %in% special) {
      if (type %in% c("te","ti")) cli::cli_abort("Use supported s() or t2(age, year) smooths; te() and ti() are not supported.")
      if (type %in% c("s","t2")) {
        specs[[length(specs)+1L]] <<- .smooth_spec(x,environment(formula))
        return(NULL)
      }
      if (type == "|") {
        if (length(x) != 3L || !identical(x[[2L]], 1)) {
          cli::cli_abort("Only random intercept syntax {.code (1 | group)} is supported.")
        }
        spec <- list(
          type = "iid", variable = column(x[[3L]], "group"), by = NULL,
          sd = NULL, phi = NULL
        )
      } else {
        fun <- switch(type,
          iid = iid,
          rw = rw,
          ar1 = ar1,
          logistic = logistic,
          normal = normal,
          double_logistic = double_logistic,
          q_power = q_power
        )
        x[[1L]] <- as.name(type)
        args <- tryCatch(as.list(match.call(fun, x))[-1L], error = function(e) {
          cli::cli_abort("Invalid {type}() arguments: {conditionMessage(e)}")
        })
        if (type == "q_power" && !identical(args$x, quote(N))) {
          cli::cli_abort("q_power() must use the model's N: q_power(N, by = group).")
        }
        spec <- list(
          type = type, variable = if (type == "q_power") "N" else column(args$x, "x"),
          by = if (is.null(args$by) || identical(args$by, quote(NULL))) NULL else column(args$by, "by"),
          sd = fixed(args$sd, "sd"), phi = fixed(args$phi, "phi", 1, TRUE)
        )
      }
      specs[[length(specs) + 1L]] <<- spec
      return(NULL)
    }
    if (type == "(") {
      return(strip(x[[2L]]))
    }
    if (type == "+") {
      parts <- Filter(Negate(is.null), lapply(as.list(x)[-1L], strip))
      if (!length(parts)) {
        return(NULL)
      }
      if (length(parts) == 1L) {
        return(parts[[1L]])
      }
      return(as.call(c(list(as.name("+")), parts)))
    }
    if (type == "-" && length(x) == 3L && !contains(x[[3L]])) {
      left <- strip(x[[2L]])
      return(call("-", if (is.null(left)) 1 else left, x[[3L]]))
    }
    cli::cli_abort("Structured effects must be additive, without interactions or transformations.")
  }
  ordinary <- formula
  rhs <- strip(formula[[2L]])
  ordinary[[2L]] <- if (is.null(rhs)) 1 else rhs
  design <- .parse_mono_q_formula(ordinary, data, fixed_design)
  powers <- Filter(function(x) x$type == "q_power", specs)
  if (length(powers) > 1L) cli::cli_abort("Use one additive q_power() term in q_form.")
  if (length(powers)) design$q_power <- .make_q_power(powers[[1L]], data)
  specs <- Filter(function(x) x$type != "q_power", specs)
  smooth_specs <- Filter(function(x) x$type == "smooth",specs)
  specs <- Filter(function(x) x$type != "smooth",specs)
  terms <- lapply(specs, .make_q_term, data = data)
  if (length(smooth_specs)) {
    smooths <- .compile_smooths(smooth_specs,data)
    design$q_modmat <- cbind(design$q_modmat,smooths$fixed)
    terms <- c(terms,smooths$terms)
    rows <- if (is.null(data$is_proj)) rep(TRUE,nrow(data)) else !data$is_proj
    rows <- rows & .q_observation_support(data)
    fixed <- design$q_modmat[rows,,drop=FALSE]
    if (ncol(fixed) && qr(fixed)$rank < ncol(fixed)) cli::cli_abort("Smooth null-space columns duplicate ordinary fixed terms. Remove redundant linear effects, intercepts or overlapping smooths.")
  }
  ids <- vapply(terms, `[[`, character(1), "id")
  if (anyDuplicated(ids)) cli::cli_abort("Duplicate structured catchability terms are not identifiable.")
  design$q_terms <- stats::setNames(terms, ids)
  design
}

# Keep coefficient order independent of projected rows between observed ages.
.formula_groups <- function(group, data) {
  if (is.factor(group)) return(levels(droplevels(group)))
  if (any(data$is_proj)) group <- group[order(data$is_proj)]
  unique(group[!is.na(group)])
}

.make_q_term <- function(spec, data) {
  x <- data[[spec$variable]]
  if (!is.atomic(x) || !is.null(dim(x)) || anyNA(x) ||
    (is.numeric(x) && any(!is.finite(x)))) {
    cli::cli_abort("Structured {.arg x} must have finite, non-missing values.")
  }
  temporal <- spec$type %in% c("rw", "ar1")
  if (temporal && !(is.ordered(x) ||
    (is.numeric(x) && all(x == floor(x))))) {
    cli::cli_abort("RW/AR1 coordinates must be integer numeric values or ordered factors.")
  }
  curve <- .is_selectivity_curve(spec)
  if (curve && !is.numeric(x)) {
    cli::cli_abort("{spec$type}() {.arg x} must be numeric.")
  }
  by <- if (is.null(spec$by)) rep("all", nrow(data)) else data[[spec$by]]
  if (!is.atomic(by) || !is.null(dim(by)) || anyNA(by) ||
    (is.numeric(by) && any(!is.finite(by)))) {
    cli::cli_abort("Structured {.arg by} must have finite, non-missing values.")
  }
  numeric_by <- !is.null(spec$by) && is.numeric(by)
  if (numeric_by && curve) {
    cli::cli_abort("{spec$type}() only supports categorical {.arg by} groups.")
  }
  multiplier <- if (numeric_by) by else rep(1, nrow(data))
  if (numeric_by) by <- rep("all", nrow(data))
  by <- as.character(by)
  historical <- if (is.null(data$is_proj)) rep(TRUE, nrow(data)) else !data$is_proj
  observed <- historical & .q_observation_support(data)
  id <- paste(c(spec$type, spec$variable, spec$by), collapse = "_")
  groups <- lapply(.formula_groups(by, data), function(group) {
    rows <- which(by == group)
    past <- rows[historical[rows]]
    support <- rows[observed[rows] & multiplier[rows] != 0]
    if (!length(support)) cli::cli_abort("{id}: group {group} has no informative historical observations.")
    if (curve) {
      required <- if (spec$type == "double_logistic") 5L else 3L
      if (length(unique(x[support])) < required) {
        cli::cli_abort("{spec$type}() needs at least {required} observed x values per group.")
      }
      return(list(
        group = group, rows = rows, midpoint = stats::median(x[support]),
        slope = 4 / diff(range(x[support])), width = diff(range(x[support]))
      ))
    }
    if (temporal && is.numeric(x)) {
      if (spec$variable != "year" &&
          any(x[rows] < min(x[past]) | x[rows] > max(x[past]))) {
        cli::cli_abort("{id}: projection values of {spec$variable} must stay within the historical range for group {group}. Use year to extend an annual process.")
      }
      levels <- seq.int(min(x[past]), max(x[rows]))
      past_levels <- levels[levels <= max(x[past])]
    } else if (temporal) {
      levels <- levels(x)[seq_len(max(as.integer(x[rows])))]
      past_levels <- levels[seq_len(max(as.integer(x[past])))]
    } else {
      levels <- if (is.factor(x)) levels(droplevels(x[rows])) else sort(unique(x[rows]))
      past_levels <- levels[levels %in% x[past]]
      levels <- c(past_levels, setdiff(levels, past_levels))
    }
    n <- length(past_levels)
    if (n < 2L && is.null(spec$sd)) {
      cli::cli_abort("{id}: estimating an SD requires at least two historical levels; supply {.arg sd} or simplify.")
    }
    if (spec$type == "rw" && n < 2L) cli::cli_abort("rw() needs at least two historical steps.")
    if (spec$type == "ar1" && n < 3L && is.null(spec$phi)) {
      cli::cli_abort("Estimating AR1 correlation requires at least three historical steps; supply {.arg phi}.")
    }
    state_levels <- if (spec$type == "rw") levels[-1L] else levels
    list(
      group = group, rows = rows, levels = levels, n_historical = n,
      index = match(x[rows], levels), states = paste(group, state_levels, sep = ":"),
      is_proj = !state_levels %in% past_levels
    )
  })
  spec$id <- id
  spec$groups <- groups
  spec$multiplier <- multiplier
  spec$parameter <- if (curve) NULL else paste0("eta_q_", id)
  spec$sd_parameter <- if (is.null(spec$sd) && !curve) paste0("log_sd_q_", id) else NULL
  spec$phi_parameter <- if (spec$type == "ar1" && is.null(spec$phi)) paste0("logit_phi_q_", id) else NULL
  if (curve) spec <- .curve_parameter_names(spec)
  spec
}

.q_term_parameters <- function(terms) {
  parameters <- list()
  for (term in terms) {
    labels <- vapply(term$groups, `[[`, character(1), "group")
    if (.is_selectivity_curve(term)) {
      parameters <- c(parameters, .curve_parameters(term))
    } else {
      states <- unlist(lapply(term$groups, `[[`, "states"), use.names = FALSE)
      parameters[[term$parameter]] <- stats::setNames(numeric(length(states)), states)
      if (!is.null(term$sd_parameter)) parameters[[term$sd_parameter]] <- c(process = log(.1))
      if (!is.null(term$phi_parameter)) parameters[[term$phi_parameter]] <- c(process = stats::qlogis(.5))
    }
  }
  parameters
}

.q_random_parameters <- function(dat) {
  unlist(lapply(dat$q_terms, `[[`, "parameter"), use.names = FALSE)
}

.q_term_design <- function(term, n) {
  if (term$type == "smooth") return(term$design)
  states <- sum(vapply(term$groups, function(g) length(g$states), integer(1)))
  z <- matrix(0, n, states)
  offset <- 0L
  for (g in term$groups) {
    index <- g$index - as.integer(term$type == "rw")
    rows <- g$rows[index > 0L]
    z[cbind(rows, offset + index[index > 0L])] <- term$multiplier[rows]
    offset <- offset + length(g$states)
  }
  z
}

.check_q_terms <- function(dat) {
  if (!length(dat$q_terms)) {
    return(invisible(NULL))
  }
  d <- dat$obs$index
  rows <- if (is.null(dat$obs_map)) !d$is_proj & .q_observation_support(d) else
    dat$is_observed[dat$obs_map$type == "index"]
  fixed <- dat$q_modmat[rows, , drop = FALSE]
  if (!is.null(dat$q_mono_modmat)) fixed <- cbind(fixed, dat$q_mono_modmat[rows, , drop = FALSE])
  gaussian <- Filter(Negate(.is_selectivity_curve), dat$q_terms)
  designs <- lapply(gaussian, .q_term_design, n = nrow(d))
  for (term in Filter(.is_selectivity_curve, dat$q_terms)) {
    jacobian <- .curve_jacobian(term, d)
    combined <- cbind(fixed, jacobian[rows, , drop = FALSE])
    scale <- sqrt(colSums(combined^2))
    scale[scale == 0] <- 1
    if (qr(sweep(combined, 2, scale, "/"))$rank < ncol(combined)) {
      cli::cli_abort("{term$id} duplicates the ordinary or mono age/size curve. Remove redundant curve terms.")
    }
  }
  for (id in names(designs)) {
    term <- gaussian[[id]]
    z <- designs[[id]][rows, , drop = FALSE]
    informative <- colSums(abs(z)) > 0
    z <- z[, informative, drop = FALSE]
    if (!ncol(z)) cli::cli_abort("{id} has no informative effect states.")
    if (is.null(term$sd) && ncol(fixed) && qr(cbind(fixed, z))$rank == qr(fixed)$rank) {
      cli::cli_abort("{id} duplicates saturated fixed effects. Remove those fixed terms or supply {.arg sd}.")
    }
    independent <- term$type == "iid" || (term$type == "ar1" && identical(term$phi, 0))
    if (independent && is.null(term$sd) && all(colSums(z != 0) == 1L)) {
      diagonal <- rowSums(z^2)
      active <- diagonal > 0
      # Constant observation-specific variance is exactly the same component
      # as a freely estimated observation SD on those rows (for the log link).
      index_family <- dat$obs_map$family[which(dat$obs_map$type == "index")[which(rows)[active]]]
      if (all(index_family == "lognormal") && identical(dat$index_settings$q_link, "log") &&
        length(unique(diagonal[active])) == 1L) {
        s <- dat$sd_index_modmat[rows, , drop = FALSE]
        if (ncol(s) && qr(cbind(s, as.numeric(active)))$rank == qr(s)$rank) {
          noise <- if (is.null(dat$mean_component)) {
            "observation error"
          } else {
            paste("IID", dat$mean_component, "residual variance")
          }
          cli::cli_abort("{id} is indistinguishable from estimated {noise}. Use replicated levels or supply one SD.")
        }
      }
    }
  }
  independent <- vapply(gaussian, function(term) {
    term$type == "iid" ||
      (term$type == "ar1" && identical(term$phi, 0))
  }, logical(1))
  candidates <- names(designs)[independent & vapply(
    gaussian,
    function(term) is.null(term$sd), logical(1)
  )]
  if (length(candidates) > 1L) {
    partition <- function(z) {
      index <- max.col(abs(z), ties.method = "first")
      list(
        group = match(index, unique(index)),
        weight = z[cbind(seq_len(nrow(z)), index)]
      )
    }
    for (i in seq_len(length(candidates) - 1L)) {
      for (j in (i + 1L):length(candidates)) {
        a <- designs[[candidates[i]]][rows, , drop = FALSE]
        b <- designs[[candidates[j]]][rows, , drop = FALSE]
        if (identical(partition(a), partition(b))) {
          cli::cli_abort("{candidates[i]} and {candidates[j]} define the same IID variance component. Retain one term.")
        }
      }
    }
  }
  invisible(NULL)
}

.q_effects <- function(par, dat, simulate = FALSE) {
  "[<-" <- RTMB::ADoverload("[<-")
  contribution <- selectivity <- numeric(nrow(dat$obs$index))
  nll <- 0
  simulated <- list()
  rw_terms <- Filter(function(term) term$type == "rw", dat$q_terms)
  increments <- numeric(sum(vapply(rw_terms, function(term) {
    sum(vapply(term$groups, function(g) length(g$states), integer(1)))
  }, integer(1))))
  increment_offset <- 0L
  for (term in dat$q_terms) {
    if (.is_selectivity_curve(term)) {
      for (i in seq_along(term$groups)) {
        rows <- term$groups[[i]]$rows
        selectivity[rows] <- selectivity[rows] + .curve_log_selectivity(
          dat$obs$index[[term$variable]][rows], par, term, i)
      }
      next
    }
    if (term$type == "smooth") {
      sd <- exp(par[[term$sd_parameter]])
      states <- par[[term$parameter]]
      if (simulate) states[] <- stats::rnorm(length(states),0,sd)
      nll <- nll - sum(RTMB::dnorm(states,0,sd,log=TRUE))
      contribution <- contribution + drop(term$design %*% states)
      simulated[[term$parameter]] <- states
      next
    }
    sd <- if (is.null(term$sd)) exp(par[[term$sd_parameter]]) else term$sd
    phi <- if (is.null(term$phi)) {
      if (term$type == "ar1") plogis(par[[term$phi_parameter]]) else 0
    } else {
      term$phi
    }
    states <- par[[term$parameter]]
    offset <- 0L
    for (g in term$groups) {
      ii <- offset + seq_along(g$states)
      x <- states[ii]
      if (simulate) {
        if (term$type == "iid") x[] <- stats::rnorm(length(x), 0, sd)
        if (term$type == "rw") x[] <- cumsum(stats::rnorm(length(x), 0, sd))
        if (term$type == "ar1") {
          x[1L] <- stats::rnorm(1L, 0, sd / sqrt(1 - phi^2))
          if (length(x) > 1L) for (j in 2:length(x)) x[j] <- stats::rnorm(1L, phi * x[j - 1L], sd)
        }
        states[ii] <- x
      }
      if (term$type == "iid") nll <- nll - sum(RTMB::dnorm(x, 0, sd, log = TRUE))
      if (term$type == "rw") {
        delta <- x
        if (length(x) > 1L) delta[-1L] <- x[-1L] - x[-length(x)]
        increments[increment_offset + seq_along(delta)] <- delta
        increment_offset <- increment_offset + length(delta)
        nll <- nll - RTMB::dnorm(x[1L], 0, sd, log = TRUE)
        if (length(x) > 1L) {
          nll <- nll - sum(RTMB::dnorm(
            x[-1L] - x[-length(x)], 0, sd,
            log = TRUE
          ))
        }
        level <- numeric(length(x) + 1L)
        level[-1L] <- x
        x <- level
      }
      if (term$type == "ar1") {
        nll <- nll - RTMB::dnorm(x[1L], 0, sd / sqrt(1 - phi^2), log = TRUE)
        if (length(x) > 1L) {
          nll <- nll - sum(RTMB::dnorm(
            x[-1L], phi * x[-length(x)], sd,
            log = TRUE
          ))
        }
      }
      contribution[g$rows] <- contribution[g$rows] + x[g$index] * term$multiplier[g$rows]
      offset <- offset + length(g$states)
    }
    simulated[[term$parameter]] <- states
  }
  list(
    contribution = contribution, log_selectivity = selectivity,
    nll = nll, parameters = simulated, rw_increments = increments
  )
}

.q_level_metadata <- function(term) {
  if (term$type == "smooth") {
    states <- term$groups[[1L]]$states
    return(data.frame(term=term$id,process="smooth",variable=term$variable,
      by=if(is.null(term$by))NA_character_ else term$by,group=term$groups[[1L]]$group,
      level=states,coordinate=seq_along(states),basis=seq_along(states),
      is_proj=FALSE,is_fixed=FALSE))
  }
  all_levels <- unique(unlist(lapply(term$groups, `[[`, "levels"), use.names = FALSE))
  do.call(rbind, lapply(term$groups, function(g) {
    level <- as.character(g$levels)
    data.frame(
      term = term$id, process = term$type, variable = term$variable,
      by = if (is.null(term$by)) NA_character_ else term$by, group = g$group,
      level = level, coordinate = if (is.numeric(g$levels)) g$levels else match(g$levels, all_levels),
      is_proj = seq_along(level) > g$n_historical,
      is_fixed = term$type == "rw" & seq_along(level) == 1L
    )
  }))
}

.tidy_q_effects <- function(fit, interval = .95, increment_report = "eta_q_increments") {
  terms <- Filter(Negate(.is_selectivity_curve), fit$dat$q_terms)
  if (!length(terms)) {
    return(list())
  }
  estimate <- .tam_parameter_summary(fit, "Estimate")
  error <- .tam_parameter_summary(fit, "Std. Error")
  z <- stats::qnorm(.5 + interval / 2)
  report_errors <- if (is.null(fit[["sdrep"]])) {
    NULL
  } else {
    as.list(fit[["sdrep"]], "Std. Error", report = TRUE)
  }
  out <- list(levels = list(), increments = list(), contributions = list())
  offset <- 0L
  for (term in terms) {
    tab <- .q_level_metadata(term)
    if (!is.null(term$scope)) tab[[term$scope$type]] <- term$scope$name
    tab$est <- tab$se <- numeric(nrow(tab))
    tab$est[!tab$is_fixed] <- estimate[[term$parameter]]
    tab$se[!tab$is_fixed] <- error[[term$parameter]]
    tab$lwr <- tab$est - z * tab$se
    tab$upr <- tab$est + z * tab$se
    tab$se_scale <- "reported"
    out$levels[[term$id]] <- tab
    if (term$type == "rw") {
      delta <- tab[!tab$is_fixed, , drop = FALSE]
      ii <- offset + seq_len(nrow(delta))
      delta$est <- fit$rep[[increment_report]][ii]
      delta$se <- if (is.null(report_errors)) NA_real_ else report_errors[[increment_report]][ii]
      delta$lwr <- delta$est - z * delta$se
      delta$upr <- delta$est + z * delta$se
      out$increments[[term$id]] <- delta
      offset <- offset + nrow(delta)
    }
    if (term$type != "smooth" && !is.null(term$by) && is.numeric(fit$dat$obs$index[[term$by]])) {
      d <- fit$dat$obs$index
      rows <- unlist(lapply(term$groups, `[[`, "rows"), use.names = FALSE)
      index <- unlist(lapply(term$groups, `[[`, "index"), use.names = FALSE)
      contribution <- cbind(
        d[rows, intersect(c("year", "age", "survey", "is_proj"), names(d)), drop = FALSE],
        tab[index, c("term", "process", "variable", "group", "level", "coordinate", "est", "lwr", "upr", "se", "se_scale")]
      )
      contribution$multiplier <- term$multiplier[rows]
      contribution$est <- contribution$est * contribution$multiplier
      limits <- cbind(contribution$lwr, contribution$upr) * contribution$multiplier
      contribution$lwr <- apply(limits, 1, min)
      contribution$upr <- apply(limits, 1, max)
      contribution$se <- contribution$se * abs(contribution$multiplier)
      out$contributions[[term$id]] <- unique(contribution)
    }
  }
  attr(out, "interval") <- interval
  out
}

#' Catchability and fishing selectivity curves
#'
#' @description
#' Use these terms in `index_settings$q_form` or `F_settings$mu_form` to
#' describe how catchability or mean fishing mortality varies with age or size.
#' `mono()` fits non-decreasing steps, including exact plateaus.
#' `logistic()` fits a smooth rising curve. `normal()` fits a symmetric dome
#' and `double_logistic()` gives the two sides of the dome separate slopes.
#' Use [for_fleet()] or [for_survey()] to give different fleets or surveys their
#' own curves.
#'
#' @details
#' Include the curves as additive terms in formulas. Ordinary terms provide
#' the baseline. The parametric curves multiply mean F or multiply q after its
#' inverse link, so a logit link keeps q below one.
#'
#' ## Flexible steps: mono()
#'
#' Numeric values are ordered
#' increasingly; factors (including ordered factors) use their declared levels.
#' Supply factor levels in the scientifically intended order.
#'
#' The first represented level has no increment. Subsequent link-scale levels add
#' cumulative non-negative increments `dq`, fitted directly with a lower bound
#' of zero by [fit_tam()]. These are increments on the log-q scale by default,
#' or logit-q when `index_settings$q_link = "logit"`, not absolute q.
#' Both links preserve non-decreasing q. Steps start at 0.05.
#' A zero step gives an exact plateau between separate
#' levels at a finite parameter value; pooled levels also retain identical q.
#' When optimizing [nll_fun()] directly, supply the same zero lower bounds for
#' `dq`. Standard errors describe local curvature on the increment scale;
#' inference at an active boundary need not follow a symmetric normal law.
#'
#' `by` gives each group independent steps, using only levels represented in
#' that group, in their declared order. Each group needs at least two levels.
#' Baselines come from ordinary formula terms: `~ mono(x, by = survey)` shares
#' an intercept, whereas `~ survey + mono(x, by = survey)` gives separate
#' survey baselines. Other ordinary covariates can modify q, so monotonicity
#' holds with those covariates held constant. Interactions involving `mono()`,
#' transformed arguments, and ordinary effects of the same `x` are unsupported.
#'
#' ## Smooth selectivity: logistic()
#'
#' For numeric age or size, the curve is
#' \eqn{s(x) = 1 / (1 + \exp\{-k(x-x_{50})\})}, with positive slope \eqn{k}.
#' The midpoint \eqn{x_{50}} is the age/size at half the asymptotic selectivity.
#' Ordinary terms supply its baseline: `~ survey + logistic(age, by = survey)`
#' gives survey-specific baselines and curves. Each curve needs at least three
#' observed x values. Numeric `by` and interactions are unsupported.
#' Midpoint and positive slope are fixed effects, not Gaussian random effects.
#' Redundant curves, such as logistic plus an unrestricted factor of the same
#' age, are rejected. See [formula_effects] for variation around these curves.
#' Fitting warns if the midpoint lies outside the observed age/size range and
#' its 95% interval is wider than that range. Maximum catchability and curve
#' shape may then be difficult to distinguish. Uncertainty advisories require
#' a successful positive-definite uncertainty calculation; failures are reported
#' separately by the numerical convergence checks.
#'
#' ## Symmetric dome with normal()
#'
#' The normal-shaped curve is
#' \eqn{s(x) = \exp\{-\tfrac{1}{2}[(x-x_{\mathrm{peak}})/w]^2\}}.
#' It estimates a peak location \eqn{x_{\mathrm{peak}}} and a positive width
#' \eqn{w} in the units of `x`. The curve reaches one at its peak and
#' falls to about 0.61 one width away on either side. The baseline is the
#' mean F or q at the peak with other covariates held constant.
#' Each curve needs at least three observed x values.
#'
#' ## Dome with double_logistic()
#'
#' The four-parameter curve follows WHAM's raw product:
#' \deqn{s(x)=\frac{1}{1+\exp\{-(x-x_{50}^{\uparrow})/w^{\uparrow}\}}
#'             \frac{1}{1+\exp\{(x-x_{50}^{\downarrow})/w^{\downarrow}\}},}
#' with positive widths \eqn{w^{\uparrow},w^{\downarrow}}. The two midpoints
#' can occur in either order. The peak of the product can fall below one, so
#' the baseline acts as a scale multiplier. Sparse tails and alternative parameter combinations
#' can yield weak or multimodal estimates. Each curve needs at least five
#' observed x values.
#' WHAM evaluates the curve at consecutive age indices starting from one.
#' tinyAM uses the numeric coordinates in `x`.
#'
#' ## Mean fishing mortality
#'
#' Mean F curves support `"off"`, `"iid"`, `"cor_iid"`, `"ar1"` or `"cor_ar1"`.
#' Ordinary terms provide the baseline F. One curve is allowed
#' on each set of applicable rows; [for_fleet()] can give fleets different curves.
#' Its numeric coordinate must be age or an age-derived catch-table column
#' constant across years at each age within the fleet. Categorical `by` groups
#' may have separate curves. M mean curves are not enabled.
#'
#' For mono, \eqn{\log\mu_{F,i} = \mathbf X_i^{\mathsf T}\boldsymbol\beta +
#' \mathbf c_i^{\mathsf T}\mathbf d}, where \eqn{\mathbf c_i} contains cumulative
#' indicators and the directly fitted `dmu_f` increments satisfy \eqn{\mathbf d\geq0}.
#' Parametric curves use \eqn{\log\mu_{F,i} =
#' \mathbf X_i^{\mathsf T}\boldsymbol\beta + \log s(x_i)} and have their
#' own shape parameters separate from q curves. With the residual process off,
#' F equals this mean. Otherwise realized F fluctuates around it.
#' `mu_F` is the exponential of expected log F, rather than an arithmetic
#' average over lognormal process draws.
#' Static curves are rejected with RW/correlated-RW residuals because they
#' cancel from the increments. Gaussian structured mean terms retain their
#' existing IID-residual or no-residual-process restriction, including with a curve.
#' `dmu_f` has the same zero bounds and boundary-inference limitations as `dq`.
#' [tidy_pop()] reports mean-F profiles with joint RTMB-derived uncertainty.
#'
#' @param x Column name. Use a numeric coordinate or a factor for `mono()` in
#'   a q formula and a numeric coordinate for the parametric curves. F mean
#'   curves require numeric age or an age-derived catch covariate.
#' @param by Optional name of a categorical grouping column.
#' @return A formula marker. Calling the function directly raises an error.
#' @references Miller, T. J. and Stock, B. C., WHAM, `src/selectivity.hpp`,
#'   `get_selAA()`, double-logistic model 3, revision
#'   `ffcbfd093161e8210aa20716933975191b661807` (GPL-3).
#'   <https://github.com/timjmiller/wham/blob/ffcbfd093161e8210aa20716933975191b661807/src/selectivity.hpp>
#' @seealso [for_fleet()], [for_survey()], [formula_effects], [prepare_tam()],
#'   [make_par()], [tidy_obs_pred()], [tidy_par()], [tinyAM-model]
#' @examples
#' ~q_block # ordinary unconstrained q
#' ~ mono(q_block)
#' ~ survey + mono(q_block, by = survey)
#' ~ survey + logistic(age, by = survey)
#' ~ survey + double_logistic(age, by = survey)
#' ~ 0 + for_fleet("Trawl", ~ logistic(age)) +
#'   for_fleet("Gillnet", ~ normal(age))
#' @name catchability_curves
#' @export
mono <- function(x, by = NULL) {
  cli::cli_abort("mono() is only supported as an additive term in index_settings$q_form or F_settings$mu_form.")
}

.parse_mono_q_formula <- function(formula, data, fixed_design = stats::model.matrix) {
  if (!inherits(formula, "formula")) {
    cli::cli_abort("{.arg q_form} must be a formula.")
  }
  contains_mono <- function(x) {
    if (!is.call(x)) {
      return(FALSE)
    }
    if (identical(x[[1L]], as.name("mono"))) {
      return(TRUE)
    }
    if (as.character(x[[1L]])[1L] %in% c("::", ":::") &&
      identical(x[[3L]], as.name("mono"))) {
      return(TRUE)
    }
    any(vapply(as.list(x), contains_mono, logical(1)))
  }
  # Preserve the original model.matrix path, including contrasts and attributes.
  if (!contains_mono(formula)) {
    return(list(q_modmat = fixed_design(formula, data = data)))
  }
  if (length(formula) != 2L) cli::cli_abort("Monotonic {.arg q_form} must be one-sided.")
  specs <- list()
  strip <- function(x) {
    if (!contains_mono(x)) {
      return(x)
    }
    if (is.call(x) && identical(x[[1L]], as.name("mono"))) {
      spec <- tryCatch(match.call(mono, x), error = function(e) {
        cli::cli_abort("Invalid mono() arguments: {conditionMessage(e)}")
      })
      spec <- as.list(spec)[-1L]
      column <- function(arg, label) {
        if (!is.symbol(arg) || !as.character(arg) %in% names(data)) {
          cli::cli_abort("mono() {.arg {label}} must name an existing index column.")
        }
        as.character(arg)
      }
      variable <- column(spec$x, "x")
      by <- if (is.null(spec$by)) NULL else column(spec$by, "by")
      specs[[length(specs) + 1L]] <<- list(variable = variable, by = by)
      return(NULL)
    }
    if (is.call(x) && identical(x[[1L]], as.name("("))) {
      return(strip(x[[2L]]))
    }
    if (is.call(x) && identical(x[[1L]], as.name("-")) && length(x) == 3L &&
      !contains_mono(x[[3L]])) {
      left <- strip(x[[2L]])
      return(call("-", if (is.null(left)) 1 else left, x[[3L]]))
    }
    if (is.call(x) && identical(x[[1L]], as.name("+"))) {
      args <- lapply(as.list(x)[-1L], strip)
      args <- Filter(Negate(is.null), args)
      if (!length(args)) {
        return(NULL)
      }
      if (length(args) == 1L) {
        return(args[[1L]])
      }
      return(as.call(c(list(as.name("+")), args)))
    }
    cli::cli_abort("mono() must be an additive term, without interactions or transformations.")
  }
  ordinary <- formula
  rhs <- strip(formula[[2L]])
  ordinary[[2L]] <- if (is.null(rhs)) 1 else rhs
  variables <- vapply(specs, `[[`, character(1), "variable")
  ordinary_vars <- all.vars(stats::terms(ordinary, data = data))
  if (anyDuplicated(variables) || any(variables %in% ordinary_vars) ||
    any(variables %in% unlist(lapply(specs, `[[`, "by")))) {
    cli::cli_abort("A mono() variable cannot also have ordinary, duplicate, or grouping effects in {.arg q_form}.")
  }
  design <- lapply(specs, .make_mono_q_design, data = data)
  q_modmat <- fixed_design(ordinary, data = data)
  if (nrow(q_modmat) != nrow(data)) {
    cli::cli_abort("Missing ordinary q covariates would misalign mono() observation rows.")
  }
  list(
    q_modmat = q_modmat,
    q_mono_modmat = do.call(cbind, lapply(design, `[[`, "matrix")),
    q_mono_steps = do.call(rbind, lapply(design, `[[`, "steps"))
  )
}

.make_mono_q_design <- function(spec, data) {
  x <- data[[spec$variable]]
  if (!(is.numeric(x) || is.factor(x)) || !is.null(dim(x)) || anyNA(x) ||
    (is.numeric(x) && any(!is.finite(x)))) {
    cli::cli_abort("mono() {.arg x} must be numeric or a factor, with no missing or non-finite values.")
  }
  ordered_levels <- if (is.factor(x)) levels(x) else sort(unique(x))
  group <- if (is.null(spec$by)) rep("all", length(x)) else data[[spec$by]]
  if (!is.atomic(group) || !is.null(dim(group)) || anyNA(group)) {
    cli::cli_abort("mono() {.arg by} must be a categorical column with no missing values.")
  }
  groups <- .formula_groups(group, data)
  matrices <- steps <- vector("list", length(groups))
  for (i in seq_along(groups)) {
    rows <- which(group == groups[i])
    if (any(data$is_proj) && !all(x[rows] %in% x[rows[!data$is_proj[rows]]])) {
      cli::cli_abort("mono() cannot estimate a new level of {spec$variable} in projection years.")
    }
    lev <- ordered_levels[ordered_levels %in% x[rows]]
    if (length(lev) < 2L) {
      cli::cli_abort("mono() needs at least two observed levels in each group ({groups[i]}).")
    }
    k <- length(lev) - 1L
    mat <- matrix(0, nrow(data), k)
    mat[rows, ] <- outer(match(x[rows], lev), seq_len(k), `>`)
    label <- paste0(
      spec$variable,
      if (!is.null(spec$by)) paste0("[", spec$by, "=", groups[i], "]"),
      ":", utils::head(lev, -1L), "->", utils::tail(lev, -1L)
    )
    colnames(mat) <- label
    matrices[[i]] <- mat
    steps[[i]] <- data.frame(
      coef = label, variable = spec$variable,
      from_level = as.character(utils::head(lev, -1L)), to_level = as.character(utils::tail(lev, -1L)),
      by = if (is.null(spec$by)) NA_character_ else spec$by,
      by_level = if (is.null(spec$by)) NA_character_ else as.character(groups[i])
    )
  }
  list(matrix = do.call(cbind, matrices), steps = do.call(rbind, steps))
}


# Mean effects use the same unique-state compiler and densities as q effects.
.mean_formula_data <- function(dat, component) {
  d <- if (component == "F") .f_data(dat) else .population_data(dat)
  d$is_proj <- dat$is_proj[match(d$year, dat$years)]
  d$obs <- 1
  d
}

# Preserve explicit contrast coding when removing unused factor levels.
.drop_unused_levels <- function(data) {
  out <- droplevels(data)
  for (name in names(data)) {
    x <- data[[name]]
    if (!is.factor(x)) next
    reduced <- out[[name]]
    contrast <- attr(x, "contrasts")
    if (is.matrix(contrast) && nlevels(reduced) > 1L) {
      contrast <- contrast[match(levels(reduced), levels(x)), , drop = FALSE]
      independent <- qr(cbind(1, contrast))
      columns <- independent$pivot[seq_len(independent$rank)]
      columns <- columns[columns > 1L] - 1L
      attr(reduced, "contrasts") <- contrast[, columns, drop = FALSE]
    } else if (!is.null(contrast)) attr(reduced, "contrasts") <- contrast
    out[[name]] <- reduced
  }
  out
}

# M, q and observation SDs use all rows in their own table or scope.
.projection_model_matrix <- function(formula, data) {
  if (!any(data$is_proj)) return(stats::model.matrix(formula, data))
  .fixed_mean_design(formula, data, !data$is_proj, label = deparse1(formula))$matrix
}

# Fit ordinary bases to historical support, then reuse their terms and contrasts.
.fixed_mean_design <- function(formula, data, historical, active = rep(TRUE, nrow(data)),
                               carry_terminal = FALSE, carry_year_factors = FALSE, label) {
  frame <- stats::model.frame(formula, data[historical, , drop = FALSE],
    na.action = stats::na.pass)
  frame <- .drop_unused_levels(frame)
  terms <- attr(frame, "terms")
  design <- stats::model.matrix(terms, frame)
  if (nrow(design) != sum(historical) || any(!is.finite(design))) {
    cli::cli_abort("{label} needs finite covariates at every active historical year and age.")
  }
  future <- active & !historical
  if (carry_year_factors && any(future)) {
    variables <- as.list(attr(terms, "variables"))[-1L]
    annual <- vapply(seq_along(frame), function(j) {
      term <- variables[[j]]
      if (!is.factor(frame[[j]]) || !is.call(term) ||
          nlevels(frame[[j]]) != length(unique(data$year[historical])) ||
          !tail(as.character(term[[1L]]), 1L) %in% c("factor", "as.factor")) return(FALSE)
      args <- as.list(term)[-1L]
      identical(if ("x" %in% names(args)) args$x else args[[1L]], quote(year))
    }, logical(1))
    if (any(annual)) {
      data$year[future] <- max(data$year[historical])
      cli::cli_inform("{label} projections hold the terminal year-specific fixed effect.")
    }
  }
  if (carry_terminal && any(future)) {
    terminal <- which(historical & data$year == max(data$year[historical]))
    key <- function(d) paste(d$age, if ("fleet" %in% names(d)) d$fleet else "")
    data[future, ] <- data[terminal[match(key(data[future, , drop = FALSE]), key(data[terminal, , drop = FALSE]))], , drop = FALSE]
  }
  # model.frame resets factor contrasts with xlev; supply training contrasts below.
  for (name in names(data)[vapply(data, is.factor, logical(1))]) attr(data[[name]], "contrasts") <- NULL
  projected <- tryCatch(stats::model.frame(terms, data[active, , drop = FALSE],
    na.action = stats::na.pass, xlev = stats::.getXlevels(terms, frame)),
    error = function(e) cli::cli_abort("{label} cannot evaluate its projection design: {conditionMessage(e)}", parent = e))
  full <- stats::model.matrix(terms, projected, contrasts.arg = attr(design, "contrasts"))
  if (nrow(full) != sum(active) || any(!is.finite(full))) {
    cli::cli_abort("{label} needs finite covariates at every active year and age, including projections.")
  }
  # Nested, data-dependent expressions may recompute e.g. the mean on all years.
  if (any(future) && !isTRUE(all.equal(full[historical[active], , drop = FALSE],
                                    design, check.attributes = FALSE, tolerance = 1e-12))) {
    cli::cli_abort(c(
      "{label} changes the historical design when evaluated with projection rows.",
      "i" = "Use a transformation such as scale() or poly() directly, or prepare the transformed column from historical data."
    ))
  }
  list(matrix = full, historical = design, frame = frame)
}

# Rows run by year within each state. Never difference across state boundaries.
.rw_mean_increments <- function(design, year) {
  i <- which(year > min(year))
  design[i, , drop = FALSE] - design[i - 1L, , drop = FALSE]
}

.n_state_rows <- function(dat) {
  dat$pop_data$year > min(dat$years) & dat$pop_data$age > min(dat$ages)
}

.parse_mean_formula <- function(formula, dat, component) {
  if (component == "N") {
    if (is.null(formula)) return(list(matrix = matrix(numeric(), nrow(dat$pop_data), 0L), terms = list()))
    if (!inherits(formula, "formula") || length(formula) != 2L) {
      cli::cli_abort("N_settings$mu_form must be a one-sided formula or NULL.")
    }
    d <- .population_data(dat, formula, "N_settings$mu_form")
    active <- .n_state_rows(dat)
    historical <- active & !dat$is_proj[match(d$year, dat$years)]
    smooth <- .population_smooth_design(formula, d, historical, active,
      component, dat$N_settings$process)
    if (!is.null(smooth)) formula <- smooth$formula
    forbidden <- function(x) {
      if (!is.call(x)) return(FALSE)
      .formula_call_name(x) %in% c("iid", "rw", "ar1", "mono", "logistic", "normal", "double_logistic", "s", "t2", "te", "ti", "bh", "ricker", "|", "offset", "for_fleet", "for_survey") ||
        any(vapply(as.list(x)[-1L], forbidden, logical(1)))
    }
    if (forbidden(formula[[2L]])) {
      cli::cli_abort("N_settings$mu_form supports ordinary fixed terms and observed-covariate s() terms. Specify residual dependence with N_settings$process.")
    }
    fixed <- .fixed_mean_design(formula, d, historical, active, label = "N_settings$mu_form")
    design <- fixed$historical
    full <- fixed$matrix
    terms <- list()
    if (!is.null(smooth)) {
      design <- cbind(design, smooth$fixed[historical, , drop = FALSE])
      full <- cbind(full, smooth$fixed[active, , drop = FALSE])
      terms <- smooth$terms
    }
    informative <- design
    if (.process_type(dat$N_settings$process) == "rw" && ncol(design)) {
      informative <- .rw_mean_increments(design, d$year[historical])
    }
    if ((!ncol(design) && !length(terms) && !length(dat$covariate_terms$N)) ||
        (ncol(design) && (nrow(informative) < ncol(design) || qr(informative)$rank < ncol(design)))) {
      cli::cli_abort(c("N_settings$mu_form has redundant or unsupported mean directions.",
        i = if (.process_type(dat$N_settings$process) == "rw") "Constant mean directions cancel under an intrinsic RW. Use ~ 0 + time-varying covariates with independent temporal contrasts." else "Remove redundant columns and provide variation over destination years and ages."))
    }
    out <- matrix(0, nrow(d), ncol(full), dimnames = list(NULL, colnames(full)))
    out[active, ] <- full
    return(list(matrix = out, terms = terms, mono_matrix = NULL, mono_steps = NULL))
  }
  if (component == "F") .f_data(dat, formula, "F_settings$mu_form") else
    .population_data(dat, formula, paste0(component, "_settings$mu_form"))
  d <- .mean_formula_data(dat, component)
  smooth <- if (component == "M") .population_smooth_design(formula, d,
    !d$is_proj, rep(TRUE, nrow(d)), component, dat$M_settings$process) else NULL
  if (!is.null(smooth)) formula <- smooth$formula
  fixed_design <- if (component == "F") function(formula, data) {
    .fixed_mean_design(formula, data, !data$is_proj, carry_terminal = TRUE,
      label = "F_settings$mu_form")$matrix
  } else .projection_model_matrix
  design <- .parse_q_formula(formula, d, fixed_design, scope=if(component == "F") "fleet" else NULL)
  terms <- design$q_terms
  has_smooth <- any(vapply(terms,function(x)x$type == "smooth",logical(1)))
  if (component == "F" && has_smooth && .process_type(dat$F_settings$process) == "rw") {
    cli::cli_abort("Smooth F means do not support intrinsic RW residuals. Use 'off', 'iid', 'cor_iid', 'ar1' or 'cor_ar1'.")
  }
  curves <- Filter(.is_selectivity_curve, terms)
  mono <- design$q_mono_steps
  n_mono <- if (is.null(mono)) 0L else length(unique(mono$variable))
  has_curve <- n_mono + length(curves) > 0L
  if (has_curve) {
    if (component != "F") cli::cli_abort("M_settings$mu_form does not support catchability curves; they are enabled for F only.")
    scoped <- length(design$q_scope_components) > 0L
    if (!scoped && n_mono + length(curves) != 1L) cli::cli_abort("Use one mono() or parametric selectivity curve in F_settings$mu_form, or disjoint for_fleet() scopes.")
    if (.process_type(dat$F_settings$process) == "rw") {
      cli::cli_abort("F mean curves require process = 'off', 'iid' or 'ar1', including correlated IID and AR1. Static age curves cancel from RW increments.")
    }
    .check_f_curve_design(design, d, terms)
    if (n_mono) {
      combined <- cbind(design$q_modmat, design$q_mono_modmat)
      combined <- combined[!d$is_proj, , drop = FALSE]
      if (qr(combined)$rank < ncol(combined)) cli::cli_abort("The mono F curve duplicates ordinary mean terms. Remove redundant age effects or supply group baselines.")
    }
  }
  for (i in seq_along(terms)) {
    term <- terms[[i]]
    term$id <- paste(component, term$id, sep = "_")
    if (.is_selectivity_curve(term)) {
      term <- .curve_parameter_names(term, "F")
    } else {
      term$parameter <- paste0("eta_mu_", term$id)
    }
    if (!is.null(term$sd_parameter)) term$sd_parameter <- paste0("log_sd_mu_", term$id)
    if (!is.null(term$phi_parameter)) term$phi_parameter <- paste0("logit_phi_mu_", term$id)
    terms[[i]] <- term
  }
  if (!is.null(smooth)) {
    design$q_modmat <- cbind(design$q_modmat, smooth$fixed)
    terms <- c(terms, smooth$terms)
    historical <- design$q_modmat[!d$is_proj, , drop = FALSE]
    if (ncol(historical) && qr(historical)$rank < ncol(historical)) {
      cli::cli_abort("M_settings$mu_form has a rank-deficient historical design. Remove redundant ordinary terms or smooth null-space columns.")
    }
  }
  if (length(terms)) names(terms) <- vapply(terms, `[[`, character(1), "id")
  list(
    matrix = design$q_modmat, terms = terms,
    mono_matrix = design$q_mono_modmat, mono_steps = mono, scopes=design$q_scope_components
  )
}

# A slope has one age-defined coefficient reused across all modeled years.
.M_ar1_random_slope <- function(dat) {
  terms <- dat$M_terms
  if (.process_type(dat$M_settings$process) != "ar1" || length(terms) != 1L) return(FALSE)
  term <- terms[[1L]]
  if (term$type != "iid" || is.null(term$by)) return(FALSE)
  d <- .mean_formula_data(dat, "M")
  is.numeric(d[[term$by]]) && all(vapply(split(d[[term$variable]], d$age),
    function(x) length(unique(x)) == 1L, logical(1)))
}

.check_mean_terms <- function(dat, component) {
  terms <- dat[[paste0(component, "_terms")]]
  if (!length(terms)) {
    return(invisible(NULL))
  }
  settings <- dat[[paste0(component, "_settings")]]
  temporal <- Filter(function(x) x$type %in% c("rw","ar1"),terms)
  overlap <- FALSE
  if (length(temporal) > 1L) for (i in seq_len(length(temporal)-1L)) for (j in seq.int(i+1L,length(temporal))) {
    rows <- function(x) unlist(lapply(x$groups,`[[`,"rows"),use.names=FALSE)
    if (length(intersect(rows(temporal[[i]]),rows(temporal[[j]])))) overlap <- TRUE
  }
  if (overlap) {
    cli::cli_abort(c("Use one temporal process in the {component} mean.",
      "i" = "Multiple RW/AR1 mean terms may explain the same changes in mortality; their separate contributions have not been validated.",
      "i" = "Retain one rw() or ar1() term and use IID residuals for independent fluctuations."
    ))
  }
  gaussian <- Filter(function(x) !.is_selectivity_curve(x) && x$type != "smooth", terms)
  random_slope <- component == "M" && .M_ar1_random_slope(dat)
  if (length(gaussian) && !settings$process %in% c("iid", "off") && !random_slope) {
    alternative <- paste0(", or use process = 'off' to vary only the ", component, " mean")
    cli::cli_abort(c("Structured {component} means currently require IID residuals or process = off.",
      "i" = "Structured means and temporal residual processes may explain overlapping mortality variation; this combination has not been validated.",
      "i" = "Set process = 'iid'{alternative}.",
      if (component == "M") c("i" = "With AR1 M residuals, one iid(age_group, by = numeric_covariate) term is also supported. Its groups must be constant across years and respect M age blocks.")
    ))
  }
  d <- .mean_formula_data(dat, component)
  fixed <- dat[[paste0(component, "_modmat")]]
  proxy <- list(
    obs = list(index = d), q_terms = terms, q_modmat = fixed,
    q_mono_modmat = if (component == "F") dat$F_mono_modmat else NULL,
    mean_component = component,
    index_settings = list(q_link = "log"),
    sd_index_modmat = matrix(
      if (settings$process == "iid") 1 else numeric(), nrow(d),
      if (settings$process == "iid") 1L else 0L
    )
  )
  # M ages sharing one absolute process state supply one replicate, not many.
  if (component == "M" && settings$process == "iid") {
    for (term in terms) {
      if (term$type != "iid" || !is.null(term$sd)) next
      z <- .q_term_design(term, nrow(d))
      effective <- d$year %in% settings$years & d$age %in% settings$age_block_start
      outside <- !d$age %in% as.numeric(names(settings$age_blocks)) |
        !d$year %in% settings$years
      # A free mean variance must have replication beyond a single M state.
      active <- z[effective | outside, , drop = FALSE]
      if (all(colSums(active != 0) <= 1L)) {
        cli::cli_abort(c("Unreplicated IID M mean effects with IID residuals are not enabled with both SDs estimated.",
          "i" = "A shared M age block counts as one state, even when it contains several ages.",
          "i" = "Share mean effects across independent age blocks, supply sd in iid(), or use M_settings$process = 'off'."
        ))
      }
    }
  }
  .check_q_terms(proxy)
}

# These are cautions about supported designs, not proof of non-identifiability.
.mean_process_advisories <- function(dat) {
  out <- data.frame(issue = character(), detail = character())
  estimated <- function(terms) {
    any(vapply(terms, function(term) !is.null(term$sd_parameter), logical(1)))
  }
  if (.M_ar1_random_slope(dat)) {
    out <- rbind(out, data.frame(issue = "M_random_slopes_AR1", detail = paste(
      "Age-group random slopes with AR1 M residuals are an experimental combination.",
      "Persistent covariates and persistent residuals may explain similar changes in M; check slope and variance uncertainty and compare a fixed-slope model."
    )))
    term <- dat$M_terms[[1L]]
    if (!is.null(term$sd_parameter)) {
      d <- .mean_formula_data(dat, "M")
      rows <- !d$is_proj & d$year %in% dat$M_settings$years &
        d$age %in% dat$M_settings$age_block_start
      groups <- sum(colSums(abs(.q_term_design(term, nrow(d))[rows, , drop = FALSE])) > 0)
      if (groups < 5L) {
        out <- rbind(out, data.frame(issue = "M_random_slope_groups", detail = paste(
          "Only", groups, "independent slope groups are represented in fitted M states.",
          "Their slope SD may be weakly estimated; ages sharing an M state do not provide additional independent groups."
        )))
      }
    }
  }
  M_mean_processes <- Filter(function(term) !identical(term$type, "smooth"), dat$M_terms)
  if (identical(dat$M_settings$process, "iid") && estimated(M_mean_processes)) {
    out <- rbind(out, data.frame(issue = "M_variance_separation", detail = paste(
      "Both M mean-process and IID residual SDs are estimated. Simulations showed that small shared M variation can be difficult to separate from residual variation.",
      "Start with M_settings$process = 'off', or supply sd in the mean term when external information supports it; check recovery before interpreting both components."
    )))
  }
  if (estimated(dat$F_terms) && estimated(dat$M_terms)) {
    out <- rbind(out, data.frame(issue = "joint_mortality_means", detail = paste(
      "F and M mean-process SDs are both estimated. The recovery study varied one mortality mean at a time; joint estimation has not been validated.",
      "Compare with models varying only one mean and examine sensitivity of F, M and abundance."
    )))
  }
  out
}

.mean_effects <- function(par, dat, component, simulate = FALSE) {
  proxy <- list(
    obs = list(index = .smooth_component_data(dat, component)),
    q_terms = dat[[paste0(component, "_terms")]]
  )
  out <- .q_effects(par, proxy, simulate = simulate)
  if (component == "F") {
    out$contribution <- out$contribution + out$log_selectivity
    if (!is.null(dat$F_mono_modmat)) {
      out$contribution <- out$contribution + drop(dat$F_mono_modmat %*% par$dmu_f)
    }
  }
  out
}

.formula_terms <- function(dat) {
  c(dat$q_terms, dat$F_terms, dat$M_terms, dat$sd_catch_terms, dat$sd_index_terms,
    dat$N_terms, dat$R_terms)
}

.formula_random_parameters <- function(dat) {
  unlist(lapply(.formula_terms(dat), `[[`, "parameter"), use.names = FALSE)
}

.tidy_formula_effects <- function(fit, interval = .95) {
  all <- list(q = .tidy_q_effects(fit, interval))
  all$q$smooths <- .tidy_smooth_functions(fit,interval,"q")
  for (component in c("F", "M", "sd_catch", "sd_index", "N", "R")) {
    if (!length(fit$dat[[paste0(component, "_terms")]])) next
    proxy <- fit
    proxy$dat$q_terms <- fit$dat[[paste0(component, "_terms")]]
    proxy$dat$obs$index <- .smooth_component_data(fit$dat, component)
    all[[component]] <- .tidy_q_effects(proxy, interval,
      increment_report = paste0(
        "eta_", if (startsWith(component, "sd_")) "" else "mu_",
        component, "_increments"
      )
    )
    all[[component]]$smooths <- .tidy_smooth_functions(fit, interval, component)
  }
  out <- list(levels = list(), increments = list(), contributions = list(), smooths = list())
  for (component in names(all)) {
    for (part in names(out)) {
      tables <- lapply(all[[component]][[part]], function(tab) {
        tab$component <- component
        tab
      })
      out[[part]] <- c(out[[part]], tables)
    }
  }
  if (!length(out$levels)) {
    return(list())
  }
  if (!length(out$smooths)) out$smooths <- NULL
  attr(out, "interval") <- interval
  out
}


# Observation SD effects reuse the Gaussian formula-state compiler.
.parse_sd_formula <- function(formula, data, component) {
  if (.contains_q_power(formula)) cli::cli_abort("q_power() is only supported in index_settings$q_form.")
  design <- .parse_q_formula(formula, data)
  terms <- design$q_terms
  if (!is.null(design$q_mono_modmat) ||
    any(vapply(terms, .is_selectivity_curve, logical(1)))) {
    cli::cli_abort("{component}_settings$sd_form supports iid(), rw(), ar1(), s() and t2(), not catchability curves.")
  }
  for (i in seq_along(terms)) {
    term <- terms[[i]]
    term$id <- paste("sd", component, term$id, sep = "_")
    term$parameter <- paste0("eta_", term$id)
    if (!is.null(term$sd_parameter)) term$sd_parameter <- paste0("log_", term$id)
    if (!is.null(term$phi_parameter)) term$phi_parameter <- paste0("logit_phi_", term$id)
    terms[[i]] <- term
  }
  if (length(terms)) names(terms) <- vapply(terms, `[[`, character(1), "id")
  list(matrix = design$q_modmat, terms = terms)
}

.sd_effects <- function(par, dat, component, simulate = FALSE) {
  .q_effects(par, list(
    obs = list(index = dat$obs[[component]]),
    q_terms = dat[[paste0("sd_", component, "_terms")]]
  ), simulate = simulate)
}

.prepare_family_dispersion <- function(dat, type) {
  rows <- which(dat$obs_map$type == type)
  family <- dat$obs_map$family[rows]
  dispersion <- .positive_family(family)
  if (!any(dispersion %in% c("gamma", "gengamma", "tweedie"))) return(dat)
  design <- dat[[paste0("sd_", type, "_modmat")]]
  terms <- dat[[paste0("sd_", type, "_terms")]]
  setting <- paste0(type, "_settings$sd_form")
  check_shared <- function(x) {
    shared <- vapply(seq_len(ncol(x)), function(j) {
      length(unique(dispersion[x[, j] != 0])) > 1L
    }, logical(1))
    if (any(shared)) {
      group <- if (type == "catch") "fleet" else "survey"
      cli::cli_abort(c(
        "{setting} shares a dispersion coefficient across different observation distributions.",
        "i" = "Give each distribution its own coefficient, for example {.code ~ 0 + {group}}."
      ))
    }
  }
  check_shared(design)
  for (term in terms) {
    z <- .q_term_design(term, length(rows))
    if (any(z[dispersion == "gengamma", , drop = FALSE] != 0)) {
      cli::cli_abort("{setting} cannot use random effects or smooths on a generalized gamma series. Use one constant Prentice scale within the series.")
    }
    check_shared(z)
  }
  supplied <- rep_len(dat[[paste0("log_sd_", type, "_supplied")]], length(rows))
  for (j in seq_along(dat$gengamma$series)) {
    s <- dat$gengamma$series[[j]]
    if (s$type != type) next
    selected <- dat$gengamma$group[rows] == j
    d <- design[selected, , drop = FALSE]
    if ((ncol(d) && nrow(unique(d)) > 1L) ||
        length(unique(supplied[selected])) != 1L) {
      cli::cli_abort("Generalized gamma series {.val {s$name}} needs one constant Prentice scale across ages and years.")
    }
    fixed_scale <- !any(d != 0)
    if (fixed_scale) {
      dat$gengamma$series[[j]]$supplied_scale <- exp(as.numeric(supplied[selected][1L]))
    }
    if (isTRUE(s$fixed) && s$Q < 0) {
      formula <- dat[[paste0(type, "_settings")]]$sd_supplied
      if (is.null(formula) || !fixed_scale) {
        cli::cli_abort("Fixed negative Q for series {.val {s$name}} requires a supplied Prentice scale without an estimated multiplier.")
      }
      if (1 + dat$gengamma$series[[j]]$supplied_scale * s$Q <= 0) {
        cli::cli_abort("The supplied Prentice scale and fixed Q for series {.val {s$name}} require {.code 1 + sigma * Q > 0} for a finite mean.")
      }
    }
  }
  dat
}

.obs_dispersion_support <- function(dat, component) {
  map <- dat$obs_map[dat$obs_map$type == component, , drop = FALSE]
  map$is_observed & (dat$obs[[component]]$obs > 0 | map$family == "tweedie")
}

.check_sd_terms <- function(dat, component) {
  map <- dat$obs_map[dat$obs_map$type == component, , drop = FALSE]
  if (any(map$family != "lognormal")) {
    design <- dat[[paste0("sd_", component, "_modmat")]]
    support <- which(.obs_dispersion_support(dat, component))
    if (ncol(design) && qr(design[support, , drop = FALSE])$rank < ncol(design)) {
      cli::cli_abort(c(
        "{component}_settings$sd_form has a rank-deficient design among eligible observations.",
        "i" = "Positive observations inform dispersion; Tweedie zeros also contribute. Simplify the SD formula or supply known dispersions."
      ))
    }
  }

  terms <- dat[[paste0("sd_", component, "_terms")]]
  if (!length(terms)) {
    return(invisible(NULL))
  }
  if (sum(vapply(terms, function(x) x$type %in% c("rw", "ar1"), logical(1))) > 1L) {
    cli::cli_abort("Use one RW/AR1 term in {component}_settings$sd_form; overlapping ordered SD processes have not been validated.")
  }
  # A random effect on SD is not additive observation variance on the mean scale.
  data <- dat$obs[[component]]
  attr(data, "observation_support") <- .obs_dispersion_support(dat, component)
  .check_q_terms(list(
    obs = list(index = data), q_terms = terms,
    q_modmat = dat[[paste0("sd_", component, "_modmat")]],
    index_settings = list(q_link = NULL)
  ))
}

.sd_process_advisories <- function(dat) {
  out <- data.frame(issue = character(), detail = character())
  for (component in c("catch", "index")) {
    terms <- dat[[paste0("sd_", component, "_terms")]]
    if (!length(terms)) next
    d <- dat$obs[[component]]
    observed <- .obs_dispersion_support(dat, component)
    for (term in terms) {
      if (term$type == "smooth") next
      if (component == "catch" && term$type == "rw" && term$variable == "age" &&
        !is.null(term$sd_parameter)) {
        out <- rbind(out, data.frame(issue = "catch_SD_RW", detail = paste0(
          term$id,
          ": estimating an age random walk in catch SD can be numerically fragile when F is also estimated. Full assessment recovery simulations frequently failed despite repeated observations at each age. Compare IID age effects or a fixed age curve, and inspect check_tam(fit)."
        )))
      }
      for (group in term$groups) {
        rows <- group$rows[observed[group$rows] & term$multiplier[group$rows] != 0]
        support <- table(d[[term$variable]][rows])
        support <- support[support > 0]
        if (any(support < 3L)) {
          out <- rbind(out, data.frame(
            issue = "SD_effect_replication",
            detail = paste0(
              term$id, ", group ", group$group,
              ": some SD effect levels have fewer than three observations. Random SD effects describe residual spread, not mean trends; sparse levels may be weakly estimated. Compare a simpler SD formula and inspect uncertainty."
            )
          ))
        }
        if ((!is.null(term$sd_parameter) || !is.null(term$phi_parameter)) && length(support) < 5L) {
          out <- rbind(out, data.frame(issue = "SD_effect_support", detail = paste0(
            term$id,
            ", group ", group$group, ": only ", length(support),
            " observed levels inform the SD process. Its process SD or AR1 correlation may be imprecise; consider a simpler formula or externally supported sd/phi."
          )))
        }
      }
    }
  }
  out
}
