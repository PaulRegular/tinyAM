# Descriptions use the observation rows and parameters selected in preparation.
.model_description_observation_families <- c(
  lognormal = "Lognormal", gamma = "Gamma", gengamma = "Generalized gamma",
  tweedie = "Tweedie", delta_lognormal = "Delta lognormal",
  delta_gamma = "Delta Gamma", delta_gengamma = "Delta generalized gamma"
)

.model_description_delta_links <- c(
  "logit-link" = r"(p_{+,i}=\Pr(Y_i>0)=\frac{r_i}{1+r_i}.)",
  "poisson-link" = r"(p_{+,i}=\Pr(Y_i>0)=1-e^{-\lambda_i}.)"
)

.model_description_q_links <- c(log = r"(\exp(u_{q,i}))",
                                logit = r"(\operatorname{logit}^{-1}(u_{q,i}))")

.model_description_observation_correlations <- c("independent", "ar1")

.model_description_observation_rows <- function(dat, type) {
  dat$obs_map[dat$obs_map$type == type & !dat$obs_map$is_proj, , drop = FALSE]
}

.model_description_observations <- function(dat) {
  catch <- .model_description_likelihood(dat, "catch")
  survey <- .model_description_likelihood(dat, "index")
  catch_prose <- catch_eq <- catch_notation <- character()
  if (nrow(dat$obs$catch)) {
    fleet <- if (isTRUE(dat$has_fleet)) ",f" else ""
    catch_prose <- "The Baranov equation gives predicted catch in numbers at age."
    catch_notation <- c(
      sprintf("The catch prediction is $\\widetilde C_{a,y%s}$. Abundance $N_{a,y}$ is measured at the start of year $y$ for age $a$.", fleet),
      sprintf("The equation uses fishing mortality $F_{a,y%s}$ and total mortality $Z_{a,y}$.", fleet),
      if (isTRUE(dat$has_fleet)) "The fleet is $f$. Total mortality includes all fleets.")
    catch_eq <- sprintf(r"(\widetilde C_{a,y%1$s}
      = N_{a,y}\frac{F_{a,y%1$s}}{Z_{a,y}}(1-e^{-Z_{a,y}}).)", fleet)
  }
  surveyed <- nrow(dat$obs$index) > 0L
  q <- if (surveyed) .model_description_catchability(dat) else list(
    prose = "No survey index is fitted.", equations = character(), missing = character())
  list(
    catch = .model_description_section("Catch observations",
      prose = c(catch_prose, catch$prose), equations = c(catch_eq, catch$equations),
      help = "observation_families", missing = catch$missing,
      notation = c(catch_notation, catch$notation)),
    survey = .model_description_section("Survey observations",
      prose = c(q$prose, survey$prose), equations = c(q$equations, survey$equations),
      help = "observation_families", missing = c(q$missing, survey$missing),
      notation = c(q$notation, survey$notation))
  )
}

.model_description_catchability <- function(dat) {
  settings <- dat$index_settings
  link <- settings$q_link
  valid_link <- link %in% names(.model_description_q_links)
  observations <- .model_description_observation_rows(dat, "index")
  times <- unique(observations$samp_time[is.finite(observations$samp_time)])
  terms <- .model_description_terms(dat, "q")
  curves <- Filter(.is_selectivity_curve, dat$q_terms)
  density <- .survey_density_terms(dat)
  power <- dat$q_power
  latent <- Filter(function(term) term$kind %in% c("value", "log"), dat$covariate_terms$q)
  other <- Filter(Negate(.is_selectivity_curve), dat$q_terms)
  link_effect <- length(other) || length(latent) || NROW(dat$q_mono_steps) > 0L
  predictor <- c(if (ncol(dat$q_modmat)) r"(\mathbf X_{q,i}^{\top}\boldsymbol\beta_q)",
                 if (link_effect) r"(h_{q,i})")
  if (!length(predictor)) predictor <- "0"
  if (valid_link) {
    components <- c(.model_description_q_links[[link]],
      if (length(curves)) r"(\prod_k s_{k,i})",
      if (length(power$levels)) r"((N^\tau_i)^{p_{g(i)}-1})",
      if (length(density)) r"(\exp(h_{\mathrm{density},i}))")
    link_eq <- sprintf(r"(u_{q,i}=%s,\qquad q_i=%s.)",
      paste(predictor, collapse = " + "), paste(components, collapse = r"(\,)"))
  } else link_eq <- character()

  fmt <- function(f) .model_description_code(paste(deparse(f), collapse = " "))
  data_link <- if (length(times) == 1L) {
    paste0("Sampling time $\\tau_i$ is ", .model_description_number(times),
           " years after the start of each year.")
  } else "Sampling time $\\tau_i$ is the recorded fraction of the year for each observation."
  list(
    prose = c(
      "Survey index is the product of abundance at sampling time and catchability.",
      paste0("Catchability uses the ", .model_description_code(link),
        " link and the formula ", fmt(settings$q_form), "."),
      if (length(power$levels)) {
        groups <- paste(vapply(power$levels, .model_description_code, ""), collapse = ", ")
        c(paste0("Power catchability estimates a positive exponent $p_{g(i)}$ for each active abundance group ",
                 groups, ". Rows without an active group use $p=1$."),
          "On those rows, the survey index is proportional to abundance at sampling time raised to its group exponent.")
      },
      terms$prose
    ),
    notation = c(
      "For the survey prediction $\\widetilde I_{a,y,j}$, row $i$ identifies age $a$, year $y$, and survey $j$. Catchability $q_i$ is calculated from predictor $u_{q,i}$.",
      data_link,
      "Abundance $N_i^\\tau$ at sampling time follows from start-of-year abundance $N_{a,y}$ and total mortality $Z_{a,y}$.",
      .model_description_predictor_notation(predictor),
      if (length(curves))
        "The selectivity curves $s_{k,i}$ multiply catchability after the inverse link, including when the link is logit.",
      if (length(power$levels)) "The exponent $p_{g(i)}$ applies to the active group $g(i)$.",
      if (length(density))
        "The density effect $h_{\\mathrm{density},i}$ uses stock quantities at the survey date and a signed coefficient on the log scale.",
      terms$notation),
    equations = c(
      r"(N^\tau_i=N_{a,y}e^{-\tau_i Z_{a,y}},\qquad \widetilde I_{a,y,j}=q_iN^\tau_i.)",
      link_eq, terms$equations),
    missing = c(if (!valid_link) paste("Catchability link", link), terms$missing)
  )
}

.model_description_dispersion <- function(dat, type) {
  settings <- dat[[paste0(type, "_settings")]]
  tag <- paste0("sd_", type)
  design <- dat[[paste0(tag, "_modmat")]]
  terms <- .model_description_terms(dat, tag)
  supplied <- !is.null(settings$sd_supplied)
  fixed <- ncol(design) > 0L
  structured <- length(dat[[paste0(tag, "_terms")]]) > 0L
  fmt <- function(f) .model_description_code(paste(deparse(f), collapse = " "))
  rhs <- c(if (supplied) r"(\log \sigma_{Y,i}^{\mathrm{sup}})",
           if (fixed) r"(\mathbf X_{\sigma_Y,i}^{\top}\boldsymbol\beta_{\sigma_Y})",
           if (structured) r"(h_{\sigma_Y,i})")
  list(
    prose = c(
      paste0("Observation dispersion uses ", fmt(settings$sd_form), "."),
      terms$prose
    ),
    notation = c(
      "The observation family determines the meaning of the dispersion scale $\\sigma_{Y,i}$.",
      if (supplied) paste0("The supplied baseline $\\sigma_{Y,i}^{\\mathrm{sup}}$ comes from ",
                           fmt(settings$sd_supplied), "."),
      .model_description_predictor_notation(rhs), terms$notation),
    equations = c(
      paste0("\\log \\sigma_{Y,i}=", if (length(rhs)) paste(rhs, collapse = " + ") else "0", "."),
      terms$equations
    ),
    missing = terms$missing
  )
}

.model_description_likelihood <- function(dat, type) {
  rows <- which(dat$obs_map$type == type & !dat$obs_map$is_proj)
  d <- dat$obs_map[rows, , drop = FALSE]
  series <- .observation_series(d, type)
  if (!length(series)) return(list(prose = character(), equations = character(), missing = character()))
  fitted <- dat$is_observed[rows]
  values <- dat$obs_values[rows]
  groups <- dat$obs_correlation$groups
  kinds <- unique(d$family)
  unknown <- is.na(kinds) | !kinds %in% names(.model_description_observation_families)
  missing <- if (any(unknown)) paste("Observation family", kinds[unknown]) else character()
  kinds <- kinds[!unknown]
  links <- unique(d$delta_type[.is_delta_family(d$family)])
  known_links <- links %in% names(.model_description_delta_links)
  if (any(!known_links)) missing <- c(missing, paste("Delta encounter link", links[!known_links]))
  links <- links[known_links]
  group_keys <- paste(type, series, sep = ":")
  correlated <- any(group_keys %in% groups)
  settings <- dat[[paste0(type, "_settings")]]
  configured <- unique(unname(settings$cor_str))
  unfamiliar <- setdiff(configured, .model_description_observation_correlations)
  if (length(unfamiliar)) missing <- c(missing, paste("Observation correlation", unfamiliar))
  requested <- if (!length(unfamiliar)) {
    configured_series <- unique(.observation_series(dat$obs[[type]], type))
    .obs_cor_structure(settings$cor_str, configured_series, paste0(type, "_settings$cor_str"))
  }
  series_text <- vapply(unique(series), function(name) {
    selected <- series == name
    family <- unique(d$family[selected])
    label <- .model_description_observation_families[family]
    label[is.na(label)] <- vapply(family[is.na(label)], .model_description_code, "")
    label <- paste(label, collapse = ", ")
    pos <- sum(selected & fitted & values > 0, na.rm = TRUE)
    zero <- sum(selected & fitted & values == 0, na.rm = TRUE)
    prefix <- paste0("- ", .model_description_code(name), " uses ", label,
           sprintf(" with %d positive and %d sampled zero observations in the likelihood.", pos, zero))
    corr <- if (paste(type, name, sep = ":") %in% groups) {
      "The fit estimates an across-age AR(1) correlation within years for this series."
    } else if (!is.null(requested) && identical(unname(requested[name]), "ar1")) {
      "Errors are independent in this fit because no year has an eligible pair of ages."
    } else "Errors are conditionally independent."
    parameter <- .model_description_series_parameters(dat, type, name)
    paste(c(prefix, corr, parameter), collapse = " ")
  }, "")
  dispersion <- .model_description_dispersion(dat, type)
  family <- .model_description_family_equations(kinds, links, correlated)
  list(
    prose = c(
      paste(series_text, collapse = "\n"),
      "Missing observations and projected rows do not enter the likelihood.",
      if (any(kinds %in% c("lognormal", "gamma", "gengamma")))
        "Positive-only series exclude sampled zeros from their likelihood.",
      if (any(d$is_structural))
        "Structural catch zeros arise where fishing is off. The model predicts zero deterministically and excludes these rows from the observation likelihood.",
      if (any(.is_zero_family(kinds)) && length(dat$plus_ages) > 1L)
        "For delta and Tweedie series supplied at native ages, a pooled observation needs a sampled value at every age in the plus group. Inputs already pooled at the plus age retain that resolution.",
      dispersion$prose
    ),
    notation = c(
      if (type == "catch")
        "Use $Y_i$ for an observed catch and $\\widetilde Y_i$ for its Baranov prediction."
      else "Use $Y_i$ for an observed survey value and $\\widetilde Y_i$ for its index prediction.",
      dispersion$notation, family$notation),
    equations = c(family$equations, dispersion$equations),
    missing = unique(c(missing, dispersion$missing))
  )
}

.model_description_series_parameters <- function(dat, type, name) {
  match_series <- function(spec) identical(spec$type, type) && identical(spec$name, name)
  soften <- Filter(match_series, dat$delta$series)
  shape <- Filter(match_series, dat$gengamma$series)
  power <- Filter(match_series, dat$tweedie$series)
  status <- function(x, get) {
    if (isTRUE(x$fixed)) paste("is fixed at", .model_description_number(get(x))) else "is estimated"
  }
  c(
    if (length(soften)) {
      s <- soften[[1L]]
      paste0("The ", .model_description_code(s$delta_type),
        " encounter model uses a soft detection scale `y50` that ",
        status(s, function(x) exp(x$log_start)),
        if (isTRUE(s$fixed) && !is.na(s$unit) && nzchar(s$unit))
          paste0(" ", .model_description_code(s$unit)), ".")
    },
    if (length(shape)) {
      s <- shape[[1L]]
      paste0("Prentice shape `Q` ", status(s, function(x) x$Q), ".",
        if (!is.null(s$supplied_scale)) paste0(" Its Prentice scale is fixed at ",
          .model_description_number(s$supplied_scale), "."))
    },
    if (length(power))
      paste0("Tweedie variance `power` ", status(power[[1L]], function(x) x$power), ".")
  )
}

.model_description_family_equations <- function(kinds, links, correlated) {
  delta <- any(.is_delta_family(kinds))
  gamma <- any(kinds %in% c("gamma", "delta_gamma"))
  gengamma <- any(.is_gengamma_family(kinds))
  tweedie <- "tweedie" %in% kinds
  if (delta && !length(links)) delta <- FALSE
  lognormal <- "lognormal" %in% kinds
  notation <- c(
    if (lognormal)
      "For lognormal observations, the prediction is the conditional median and $\\sigma_{Y,i}$ is the log-scale SD.",
    if (correlated)
      "The covariance applies within a year and series $j$. The correlation $\\rho_j$ is between adjacent ages, and $a_i$ is the age of observation $i$.",
    if (delta)
      "For delta observations, the prediction is the arithmetic mean over sampled zeros and positives. The ratio $r_i$ compares it with the soft detection scale $\\widetilde Y_{50,j}$ for fleet or survey $j$. At this scale, half the samples are expected to record zero. Both quantities have the units of the observation.",
    if (delta && "logit-link" %in% links)
      "The logit link makes $r_i$ the odds of a positive.",
    if (delta && "poisson-link" %in% links)
      "The Poisson link gives the chance of at least one event at rate $\\lambda_i=\\log(2)r_i$. It is equivalent to a complementary log-log link.",
    if (delta)
      "The chances of a positive and zero are $p_{+,i}$ and $p_{0,i}$. The mean of positives is $m_{+,i}$, and $g_{+,i}$ is their conditional density on the log scale.",
    if ("delta_lognormal" %in% kinds)
      "In the delta lognormal equation, $\\sigma_i=\\sigma_{Y,i}$ gives the log-scale SD of positive values.",
    if (gamma)
      "Gamma uses coefficient of variation $\\sigma_{Y,i}$. The arithmetic mean $m_i$ is $\\widetilde Y_i$ for ordinary Gamma and $m_{+,i}$ for delta Gamma.",
    if (gengamma)
      "Generalized gamma uses Prentice scale $\\sigma_{Y,i}$ and shape $Q_j$ within each series. The location $\\mu_i$ preserves arithmetic mean $m_i$, which is $\\widetilde Y_i$ for ordinary generalized gamma and $m_{+,i}$ for delta generalized gamma.",
    if (tweedie)
      "Tweedie uses a compound Poisson-Gamma distribution with arithmetic mean $\\widetilde Y_i$, dispersion $\\phi_i=\\sigma_{Y,i}^2$, and variance power $p_j$ between one and two. Its positive density $f_{\\mathrm{Tw}}$ includes the probability of recording a positive.",
    if (delta || tweedie)
      "The contribution of row $i$ to the log-likelihood is $\\ell_i$.",
    if (gamma || gengamma || tweedie)
      "Positive densities enter the likelihood on the log-observation scale. The change of scale adds $\\log Y_i$ to a log density evaluated on the original scale."
  )
  equations <- c(
    if (lognormal)
      r"(\log Y_i\sim\mathcal N(\log\widetilde Y_i,\sigma_{Y,i}^2).)",
    if (correlated)
      r"(\operatorname{Cov}(\log Y_i,\log Y_{i'})=
      \sigma_{Y,i}\sigma_{Y,i'}\,\rho_j^{|a_i-a_{i'}|}.)",
    if (delta) c(
      r"(r_i=\frac{\widetilde Y_i}{\widetilde Y_{50,j}}.)",
      unname(.model_description_delta_links[links]),
      r"(p_{0,i}=\Pr(Y_i=0)=1-p_{+,i}.)",
      r"(m_{+,i}=\frac{\widetilde Y_i}{p_{+,i}},\qquad p_{+,i}m_{+,i}=\widetilde Y_i.)",
      r"(\ell_i=\begin{cases}
        \log p_{0,i},&Y_i=0,\\
        \log p_{+,i}+\log g_{+,i}(\log Y_i),&Y_i>0,
        \end{cases})"),
    if ("delta_lognormal" %in% kinds)
      r"(\log Y_i\mid Y_i>0\sim\mathcal N\!\left(\log m_{+,i}-\frac{\sigma_i^2}{2},\,\sigma_i^2\right).)",
    if (gamma)
      r"(Y_i\mid Y_i>0\sim\operatorname{Gamma}(\text{shape}=\sigma_{Y,i}^{-2},
        \ \text{scale}=m_i\sigma_{Y,i}^2).)",
    if (gengamma) c(
      r"(k_j=Q_j^{-2},\quad t_i=\sigma_{Y,i}/Q_j,\quad G_i\sim\operatorname{Gamma}(k_j,1).)",
      r"(\log Y_i\mid Y_i>0\overset{d}{=}\mu_i+t_i\log(G_i/k_j),\quad Q_j\ne 0.)",
      r"(\mu_i=\log m_i+t_i\log k_j+\log\Gamma(k_j)-\log\Gamma(k_j+t_i).)",
      r"(1+\sigma_{Y,i}Q_j>0.)",
      r"(\log Y_i\mid Y_i>0\sim\mathcal N\!\left(\log m_i-\frac{\sigma_{Y,i}^2}{2},\,\sigma_{Y,i}^2\right),\quad Q_j=0.)"),
    if (tweedie) c(
      r"(\operatorname{Var}(Y_i)=\phi_i\widetilde Y_i^{p_j}.)",
      r"(\Pr(Y_i=0)=\exp\!\left[-\frac{\widetilde Y_i^{2-p_j}}{\phi_i(2-p_j)}\right].)",
      r"(\ell_i=\begin{cases}
          \log\Pr(Y_i=0),&Y_i=0,\\
          \log f_{\mathrm{Tw}}(Y_i)+\log Y_i,&Y_i>0.
        \end{cases})")
  )
  list(notation = notation, equations = equations)
}
