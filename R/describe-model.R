#' Describe or export a fitted assessment model
#'
#' Generate a methods draft with the equations and settings used in the fit.
#' Copy the Markdown into a report, export the draft, or view it in the dashboard.
#'
#' @param fit A `tam_fit` from [fit_tam()] or [update.tam_fit()].
#' @param file Optional path ending in `.md`, `.docx`, or `.pdf`.
#' @param overwrite Replace an existing output file after a successful export?
#' @return With no `file`, a single Markdown string. Otherwise, the absolute
#'   path to the exported file, invisibly.
#' @details Word and PDF exports use one-inch page margins. Both use Pandoc.
#'   PDF also uses XeLaTeX. Markdown
#'   generation uses the stored fitted settings, including defaults, and so
#'   works without these tools. Coverage notes identify settings for which
#'   detailed equations are unavailable. The dashboard uses the same descriptions.
#' @examples
#' \dontrun{
#' cat(describe_model(fit))
#' describe_model(fit, file = "methods.docx")
#' describe_model(fit, file = "methods.pdf")
#' }
#' @seealso [plot_model()], [vis_tam()], [tinyAM-model]
#' @export
describe_model <- function(fit, file = NULL, overwrite = FALSE) {
  markdown <- .model_description_markdown(.model_description_sections(fit))
  if (is.null(file)) return(markdown)
  .write_model_description(markdown, file, overwrite)
}

.model_description_section <- function(title, prose = character(), equations = character(),
                                       help = "tinyAM-model", missing = character(),
                                       notation = character()) {
  list(title = title, prose = prose, notation = notation, equations = equations,
       help = help, missing = missing)
}

.model_description_sections <- function(fit) {
  dat <- .require_tam_fit(fit, "fit")$dat
  years <- dat$years[!dat$is_proj]
  ages <- dat$ages
  historical <- dat$obs_map[!dat$obs_map$is_proj, , drop = FALSE]
  series <- lapply(c("catch", "index"), function(type) {
    rows <- historical[historical$type == type, , drop = FALSE]
    if (!nrow(rows)) return(NULL)
    .model_description_series(if (type == "index") "Survey" else "Catch",
      list(series = unique(.observation_series(rows, type)),
           units = unique(rows$unit[!is.na(rows$unit) & nzchar(rows$unit)])))
  })

  scope <- .model_description_section("Fit scope", c(
    sprintf("Historical years %s. Ages %s+, with recruitment at age %s.",
            .model_description_range(years), .model_description_range(ages), min(ages)),
    if (length(dat$plus_ages) > 1L)
      sprintf("Inputs retain biological ages %s within the plus group.",
              .model_description_range(dat$plus_ages)),
    unlist(series, use.names = FALSE)))

  ssb <- .model_description_section("Spawning stock biomass", c(
    "Spawning stock biomass sums mature biomass at spawning time.",
    if (length(dat$spawn_time) && all(dat$spawn_time == 0) && all(dat$spawn_time_plus == 0))
      "Spawning time is the start of the year in this fit.",
    if (length(dat$plus_ages) > 1L)
      paste("The model reconstructs abundance at the biological ages within the plus group",
            "using cohort survival.")),
    c(r"(B_{a,y}=N_{a,y}W_{a,y},\qquad S_{a,y}=B_{a,y}P_{a,y}e^{-\tau_{a,y}Z_{a,y}},
\qquad S_y=\sum_{a=a_R}^{A} S_{a,y}.)",
      if (length(dat$plus_ages) > 1L)
        r"(S_{A,y}=\sum_{a=A}^{A_{\max}}N^+_{a,y}W^+_{a,y}P^+_{a,y}
 e^{-\tau^+_{a,y}Z_{A,y}}.)"),
    notation = c(
      "Biomass at age $B_{a,y}$ is abundance $N_{a,y}$ times stock weight $W_{a,y}$. The mature fraction is $P_{a,y}$ and spawning occurs at fraction $\\tau_{a,y}$ of the year. The annual sum is $S_y$.",
      "The sum runs from recruitment age $a_R$ to the terminal group $A$.",
      if (length(dat$plus_ages) > 1L)
        "The superscript $+$ marks abundance, weight, maturity, and spawning time at each retained age within the plus group. The oldest retained biological age is $A_{\\max}$."))

  sections <- c(list(scope = scope), .model_description_population(dat),
    .model_description_observations(dat), list(ssb = ssb))
  if (length(dat$covariates)) sections$covariates <- .model_description_covariates(dat)
  if (any(dat$is_proj)) sections$projections <- .model_description_projections(dat)
  other <- .model_description_unlisted_settings(dat)
  if (length(other)) {
    sections$other <- .model_description_section("Additional settings",
      "Review these fitted settings to complete the description.", missing = other,
      help = "prepare_tam")
  }
  sections
}

.model_description_projection_handlers <- list(
  F_mult = "Multipliers of terminal fishing mortality",
  catch = "Catch biomass targets"
)

.model_description_projections <- function(dat) {
  settings <- dat$proj_settings
  years <- dat$years[dat$is_proj]
  control <- if (is.null(settings$catch)) "F_mult" else "catch"
  values <- settings[[control]]
  title <- .model_description_projection_handlers[[control]]
  units <- if (control == "catch") .population_unit(dat, "total_yield")
  by_fleet <- is.matrix(values)
  # Include the actual annual targets even when a single value was recycled.
  annual <- function(x) paste(paste0(years, " = ", .model_description_number(x)), collapse = ", ")
  targets <- if (by_fleet) {
    paste(vapply(colnames(values), function(f) {
      paste0(.model_description_code(f), " (", annual(values[, f]), ")")
    }, character(1)), collapse = ", ")
  } else annual(values)
  .model_description_section("Projections", c(
    paste0("Projection years ", .model_description_range(years), ". ",
           title, if (length(units) && !is.na(units)) paste0(" (", .model_description_code(units), ")"),
           if (by_fleet) " by fleet are " else " are ", targets, "."),
    if (by_fleet && control == "catch")
      "The model solves for all fleet multipliers together. Each fleet's catch depends on total mortality across all fleets."
    else if (control == "catch")
      "The model solves for each multiplier to meet the supplied catch biomass. A zero catch target gives zero projected removals.",
    if (by_fleet)
      "A zero value closes that fleet for the year. Changing the fleet mix can change the age pattern of total fishing mortality.",
    if (!by_fleet) "The same multiplier applies to terminal fishing mortality at each age and fleet.",
    "Recruitment, cohort survival and active natural mortality processes extend into projection years.",
    if (any(vapply(list(dat$R_settings, dat$N_settings, dat$M_settings), .is_arima, logical(1))))
      "ARIMA forecasts use the fitted process history and include uncertainty in future innovations.",
    if (.is_arima(dat$F_settings))
      "The fishing mortality process ends in the final historical year.",
    paste0("By default, future weight and maturity inputs use ", settings$n_mean,
           if (settings$n_mean == 1L) " terminal historical year." else " terminal historical years."),
    if (length(dat$projection_inputs)) paste0(
      "The ",
      paste(vapply(names(dat$projection_inputs), .model_description_code, character(1)), collapse = ", "),
      " inputs supply projection rows for specific years, ages and series. Missing values keep the defaults. ",
      "Intervals condition on these assumptions. Each fleet retains its terminal selectivity."),
    if (length(dat$covariates)) "Annual latent covariates follow their specified processes.",
    "Fixed year-factor effects carry forward their terminal level where required."),
    c(if (by_fleet) r"(F_{a,Y+h,f}=k_{h,f} F_{a,Y,f}.)"
      else if (isTRUE(dat$has_fleet)) r"(F_{a,Y+h,f}=k_h F_{a,Y,f}.)" else r"(F_{a,Y+h}=k_h F_{a,Y}.)",
      if (by_fleet && control == "catch")
        r"(C^{\mathrm{mass}}_{y,f}=\sum_a W^{\mathrm{catch}}_{a,y,f}\widetilde C_{a,y,f}.)"),
    help = "prepare_tam",
    notation = c(
      if (by_fleet)
        "For fleet $f$, the multiplier $k_{h,f}$ applies to each age in projection year $y=Y+h$. The reference year $Y$ is the final historical year."
      else "The terminal historical year is $Y$. The multiplier $k_h$ applies $h$ years after $Y$.",
      if (by_fleet && control == "catch")
        "Each catch target $C^{\\mathrm{mass}}_{y,f}$ uses the fleet's catch weights $W^{\\mathrm{catch}}_{a,y,f}$ and predicted catch numbers $\\widetilde C_{a,y,f}$."))
}

.model_description_covariate_handlers <- list(
  iid = r"(x_y\sim\mathcal N(\mu,\sigma_x^2).)",
  rw = r"(x_y-x_{y-1}\sim\mathcal N(0,\sigma_x^2).)",
  ar1 = r"(x_y-\mu=\phi_x(x_{y-1}-\mu)+\epsilon_y,\quad
\epsilon_y\sim\mathcal N(0,\sigma_x^2),\quad
x_{y_0}\sim\mathcal N(\mu,\sigma_x^2/(1-\phi_x^2)).)"
)

.model_description_covariate_scales <- list(
  identity = "The measurements and their supplied SDs use the original scale.",
  log = paste("The model takes the log of each positive measurement.",
              "Its SD on the log scale is approximated by the supplied SD divided by the measurement.")
)

.model_description_covariates <- function(dat) {
  parameter <- function(x, label) if (is.null(x)) {
    paste0(label, " is estimated.")
  } else paste0(label, " is fixed at ", .model_description_number(x), ".")
  parts <- lapply(dat$covariates, function(spec) {
    process <- .model_description_covariate_handlers[[spec$process]]
    scale <- .model_description_covariate_scales[[spec$process_scale]]
    list(prose = c(paste0("Measurements of ", .model_description_code(spec$name), " come from ",
      .model_description_code(spec$source), ". The ", toupper(spec$process),
      " process estimates one state per year, including years without measurements."),
      scale, if (spec$process == "rw") "The first annual state is estimated without an innovation penalty."
      else parameter(spec$mean, "The process mean"),
      parameter(spec$sd, "The process SD"),
      if (spec$process == "ar1") parameter(spec$phi, "The annual correlation")),
      equations = process,
      missing = c(if (is.null(process)) paste("Covariate process", spec$process, "for", spec$name),
                  if (is.null(scale)) paste("Covariate scale", spec$process_scale, "for", spec$name)))
  })
  collect <- function(key) unlist(lapply(parts, `[[`, key), use.names = FALSE)
  .model_description_section("Measured annual covariates",
    c("Each available measurement contributes once. Measurements inform the latent states even when their effects on the stock are absent.",
      collect("prose")),
    c(r"(z_y\mid x_y\sim\mathcal N(x_y,\sigma_{z,y}^2).)", unique(collect("equations"))),
    help = "prepare_tam", missing = collect("missing"),
    notation = c(
      "The measurement $z_y$ has supplied SD $\\sigma_{z,y}$ around the underlying value $x_y$ on the modelling scale.",
      "The SD $\\sigma_x$ describes annual variation or innovations in the process.",
      if (any(vapply(dat$covariates, function(x) x$process != "rw", logical(1))))
        "The IID and AR(1) processes vary around their mean $\\mu$.",
      if (any(vapply(dat$covariates, function(x) x$process == "ar1", logical(1))))
        "The AR(1) coefficient $\\phi_x$ relates successive years. The innovation is $\\epsilon_y$, and $y_0$ is the first model year."))
}

.model_description_markdown <- function(sections, heading = "##", concise = FALSE) {
  parts <- lapply(sections, function(section) {
    c(if (!is.null(heading)) paste(heading, section$title),
      if (concise) utils::head(section$prose, 1L) else section$prose,
      section$notation,
      vapply(section$equations, .model_description_equation, character(1)),
      if (length(section$missing))
        paste0("**Description coverage.** Equations are unavailable for ",
               paste(vapply(section$missing, .model_description_code, ""), collapse = ", "), "."),
      paste0("[", ifelse(section$help == "observation_families", "Observation families", "Equations and settings"),
             "](https://paulregular.github.io/tinyAM/reference/", section$help, ".html)"))
  })
  enc2utf8(paste(unlist(parts, use.names = FALSE), collapse = "\n\n"))
}

.model_description_missing <- function(fit) {
  unlist(lapply(.model_description_sections(fit), `[[`, "missing"), use.names = FALSE)
}

.model_description_equation <- function(math) paste("$$", trimws(math), "$$", sep = "\n")

.model_description_code <- function(text) {
  text <- gsub("[\r\n]+", " ", as.character(text))
  runs <- regmatches(text, gregexpr("`+", text))[[1L]]
  fence <- strrep("`", max(c(0L, nchar(runs))) + 1L)
  if (length(runs)) text <- paste0(" ", text, " ")
  paste0(fence, text, fence)
}

.model_description_range <- function(values) {
  bounds <- range(values)
  if (bounds[1L] == bounds[2L]) as.character(bounds[1L]) else
    paste(bounds, collapse = "\u2013")
}

.model_description_number <- function(x) format(x, digits = 8L, trim = TRUE,
                                                scientific = FALSE, decimal.mark = ".")

.model_description_series <- function(label, obs) {
  if (!length(obs$series)) return(character())
  code <- function(x) paste(vapply(x, .model_description_code, ""), collapse = ", ")
  paste0(label, " series ", code(obs$series), ".",
         if (length(obs$units)) paste0(" Units ", code(obs$units), "."))
}

.model_description_settings <- list(
  N_settings = c("process", "order", "init", "mu_form", "sd_form"),
  R_settings = c("process", "order", "init", "mu_form", "sd", "phi"),
  F_settings = c("process", "order", "mu_form", "sd_form", "age_breaks", "cor_form", "mean_ages"),
  M_settings = c("process", "order", "mu_form", "mu_supplied", "sd_form", "age_breaks", "first_dev_year", "mean_ages"),
  catch_settings = c("sd_form", "sd_supplied", "cor_str", "family"),
  index_settings = c("sd_form", "sd_supplied", "cor_str", "family", "q_form", "q_link"),
  proj_settings = c("n_proj", "n_mean", "F_mult", "catch"),
  covariate_settings = c("process", "process_scale", "mean", "sd", "phi")
)

.model_description_unlisted_settings <- function(dat) {
  out <- lapply(.settings_names, function(setting) {
    if (setting == "covariate_settings") {
      keys <- .model_feature_choices$covariate_settings
      active <- unique(unlist(lapply(dat[[setting]], names), use.names = FALSE))
    } else {
      keys <- names(.settings_defaults(setting))
      active <- names(Filter(Negate(is.null), dat[[setting]]))
    }
    other <- intersect(active, setdiff(keys, .model_description_settings[[setting]]))
    if (length(other)) paste0(setting, "$", other)
  })
  unlist(out, use.names = FALSE)
}

.check_model_description_coverage <- function(fits, example) {
  missing <- lapply(fits, .model_description_missing)
  missing <- Filter(length, missing)
  if (!length(missing)) return(invisible(NULL))
  notes <- paste0(names(missing), " \u2014 ", vapply(missing, paste, "", collapse = ", "))
  names(notes) <- rep("x", length(notes))
  cli::cli_abort(c("Model description is incomplete for {.val {example}}.", notes))
}
