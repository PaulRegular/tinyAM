# Use named handlers for both description dispatch and feature coverage checks.
.model_description_population_handlers <- function() {
  age_year <- list(
    off = function(x) list(prose = x$off, equations = character()),
    iid = .model_description_iid,
    rw = .model_description_rw,
    ar1 = .model_description_population_ar1,
    arima = .model_description_arima,
    cor_iid = .model_description_iid,
    cor_rw = .model_description_rw,
    cor_ar1 = .model_description_population_ar1,
    cor_arima = .model_description_arima
  )
  list(
    N_init = list(
      exp = list(
        prose = "Initial abundance above recruitment age declines exponentially with each preceding age's total mortality. This also sets the first-year plus-group total.",
        equations = r"(N_{a,y_0}=N_{a-1,y_0}e^{-Z_{a-1,y_0}}.)"),
      free = list(
        prose = "The fit estimates each older age's first-year log abundance as a separate fixed parameter.",
        equations = r"(\log N_{a,y_0}=\theta_a,\qquad a>a_R.)"),
      latent = list(
        prose = "The fit integrates first-year log abundance as a separate unpenalized latent state at each older age.",
        equations = r"(\log N_{a,y_0}=u_a,\qquad a>a_R.)"),
      mono = list(
        prose = "Initial abundance at older ages, including the plus group, follows a nonincreasing curve from first-year recruitment. Adjacent ages can share the same abundance.",
        equations = r"(\log N_{a,y_0}=\log R_{y_0}-\sum_{j=a_R+1}^{a}d_j,\qquad d_j\ge0.)"),
      capped = list(
        prose = "The fit bounds initial abundance at each older age, including the plus group, by first-year recruitment. Each age has its own decrement.",
        equations = r"(\log N_{a,y_0}=\log R_{y_0}-d_a,\qquad d_a\ge0.)")
    ),
    R_init = list(
      free = "The fit estimates boundary log recruitment as fixed parameters.",
      latent = "The fit integrates boundary log recruitment as latent states with an unpenalized boundary."
    ),
    recruitment_curve = list(
      bh = list(
        label = "Beverton\u2013Holt",
        equation = r"(g(S)=\frac{\alpha S}{1+\beta S},\qquad \alpha,\beta>0.)"),
      ricker = list(
        label = "Ricker",
        equation = r"(g(S)=\alpha S e^{-\beta S},\qquad \alpha,\beta>0.)")
    ),
    N_process = age_year, F_process = age_year, M_process = age_year,
    R_process = list(
      off = list(prose = "Eligible recruitment equals its systematic prediction.", equations = character()),
      iid = list(
        prose = "Independent normal deviations describe annual log recruitment about its systematic prediction.",
        equations = r"(\eta_{R,y}\sim\mathcal N(0,\sigma_{\eta,R}^2).)"),
      rw = list(
        prose = "Random-walk recruitment has independent annual innovations on the log scale and starts from the boundary state.",
        equations = r"(\Delta\log R_y=\Delta\log\mu^R_y+\epsilon_{R,y},\qquad
\epsilon_{R,y}\sim\mathcal N(0,\sigma_{\eta,R}^2).)"),
      ar1 = list(
        prose = "Recruitment deviations follow a stationary annual AR(1) process from the first eligible year.",
        equations = r"(\eta_{R,y}=\phi_R\eta_{R,y-1}+\epsilon_{R,y},\quad
\epsilon_{R,y}\sim\mathcal N(0,\sigma_{\eta,R}^2),\quad
\operatorname{Var}(\eta_{R,y})=\frac{\sigma_{\eta,R}^{2}}{1-\phi_R^2}.)"),
      arima = .model_description_arima
    )
  )
}

.model_description_population_process <- function(kind, handlers, context) {
  handle <- handlers[[kind]]
  if (is.null(handle)) {
    return(list(prose = paste("Stored process", .model_description_code(kind)),
                equations = character(), missing = paste(context$name, kind)))
  }
  handle(context)
}

# Each process uses the same annual scale, before conditioning on adjacent ages.
.model_description_innovation <- function(x, symbol) {
  if (!x$age_correlation) {
    return(sprintf(r"(%s_{%s}\sim\mathcal N(0,\sigma_{%s}^2).)", symbol, x$state, x$scale))
  }
  sprintf(r"(\operatorname{Cov}(%1$s_{%2$s},%1$s_{%3$s})=
\sigma_{%4$s}\sigma_{%5$s}\rho_{%6$s}^{d(%7$s,%8$s)}.)",
          symbol, x$state, x$same_year, x$scale, x$other_scale, x$correlation,
          x$age, x$other_age)
}

.model_description_iid <- function(x) {
  list(prose = if (x$age_correlation)
         paste("The", x$label, "deviations are jointly normal with mean zero.",
               "They are correlated across age states and independent between years.")
       else paste("Independent", x$label, "deviations are normal with mean zero."),
       notation = x$age_notation,
       equations = .model_description_innovation(x, r"(\eta)"))
}

.model_description_rw <- function(x) {
  if (!x$has_steps) {
    return(list(prose = "The random walk has a single historical deviation with no increment penalty.",
                equations = character()))
  }
  list(prose = c(paste("The", x$label, "deviations follow a",
                     if (x$age_correlation) "correlated random walk." else "random walk."),
                 if (x$age_correlation)
                   "Annual increments are jointly normal with mean zero and independent between years."
                 else "Annual increments are independent across states and years.",
                 "The first process year has no increment penalty."),
       notation = x$age_notation,
       equations = c(
         sprintf(r"(\Delta\eta_{%1$s}=\eta_{%1$s}-\eta_{%2$s}.)", x$state, x$previous),
         .model_description_innovation(x, r"(\Delta\eta)")))
}

.model_description_population_ar1 <- function(x) {
  if (!x$has_steps) {
    out <- .model_description_iid(x)
    out$prose <- c("With one historical process year, the annual AR(1) correlation is zero.", out$prose)
    return(out)
  }
  list(prose = c(paste("The", x$label, "deviations follow",
                       if (x$age_correlation) "a separable age\u2013year AR(1) process."
                       else "an annual AR(1) process with independent age states."),
                 "The first deviations follow the stationary distribution.",
                 if (x$age_correlation)
                   "Annual innovations are jointly normal with mean zero and independent between years."
                 else "Annual innovations are independent between ages and years."),
       notation = c(sprintf(r"(The annual innovation is $\epsilon_{%s}$. The correlation between successive years is $\phi_{%s}$.)",
                            x$state, x$correlation), x$age_notation),
       equations = c(
         sprintf(r"(\eta_{%1$s}=\phi_{%2$s}\eta_{%3$s}+\epsilon_{%1$s}.)",
                 x$state, x$correlation, x$previous),
         .model_description_innovation(x, r"(\epsilon)"),
         sprintf(r"(\operatorname{Var}(\eta_{%s})=\frac{\sigma_{%s}^2}{1-\phi_{%s}^2}.)",
                 x$state, x$scale, x$correlation)))
}

.model_description_arima <- function(x) {
  p <- x$order[1L]
  difference <- x$order[2L] == 1L
  q <- x$order[3L]
  if (difference && identical(x$has_steps, FALSE)) {
    return(list(prose = "ARIMA(0, 1, 0) has a single historical deviation with no increment penalty.",
                equations = character()))
  }
  state <- if (difference) "w" else r"(\eta)"
  # Keep the year index explicit, including when a fleet index follows it.
  lag_term <- function(n, coefficient, variable, i) {
    if (!n) return(NULL)
    lag <- if (n == 1L) "1" else i
    previous <- sub(",y", paste0(",y-", lag), x$state, fixed = TRUE)
    paste0(if (n > 1L) sprintf(r"(\sum_{%s=1}^{%d})", i, n),
           coefficient, "_{", x$correlation, ",", lag, "}",
           variable, "_{", previous, "}")
  }
  terms <- c(lag_term(p, r"(\phi)", state, "i"),
             sprintf(r"(\epsilon_{%s})", x$state),
             lag_term(q, r"(\theta)", r"(\epsilon)", "j"))
  list(
    prose = c(
      sprintf("The %s deviations follow an ARIMA(%s) process.", x$label, paste(x$order, collapse = ", ")),
      if (difference)
        "Annual changes start in their stationary distribution. The starting level has no process penalty."
      else "The deviations start in their stationary distribution.",
      if (x$age_correlation)
        "Annual innovations are jointly normal with mean zero and independent between years."
      else if (x$label == "recruitment") "Annual innovations are independent between years."
      else "Annual innovations are independent between ages and years."),
    notation = c(
      if (difference) sprintf(r"(The annual change in the deviation is $w_{%s}$.)", x$state),
      sprintf(r"(The annual innovation is $\epsilon_{%s}$.)", x$state),
      if (p == 1L) sprintf(r"(The autoregressive coefficient $\phi_{%s,1}$ weights the previous year's value.)", x$correlation)
      else if (p) sprintf(r"(The autoregressive coefficient $\phi_{%s,i}$ weights the value $i$ years earlier.)", x$correlation),
      if (q == 1L) sprintf(r"(The moving-average coefficient $\theta_{%s,1}$ weights the previous year's innovation.)", x$correlation)
      else if (q) sprintf(r"(The moving-average coefficient $\theta_{%s,j}$ weights the innovation $j$ years earlier.)", x$correlation),
      x$age_notation),
    equations = c(
      if (difference) sprintf(r"(w_{%1$s}=\eta_{%1$s}-\eta_{%2$s}.)", x$state, x$previous),
      sprintf("%s_{%s}=%s.", state, x$state, paste(terms, collapse = "+")),
      .model_description_innovation(x, r"(\epsilon)")))
}

.model_description_state_context <- function(dat, component, age, fleets = FALSE) {
  other_age <- paste0(age, "'")
  fleet <- if (fleets) ",f" else ""
  state <- function(a, y) paste0(component, ",", a, ",", y, fleet)
  scale <- function(a) paste0("\\eta,", component,
                              if (!isTRUE(dat$process_sd[[component]]$default)) paste0(",", a, fleet))
  distance <- if (age == "b") "The distance $d(b,b')$ counts steps between the ordered age groups."
  else "The distance $d(a,a')$ counts steps between the ordered ages."
  settings <- dat[[paste0(component, "_settings")]]
  age_correlation <- .process_cor(settings$process)
  correlation <- paste0(component, fleet)
  list(name = paste0(component, " process"), correlation = correlation, order = settings$order,
       label = switch(component, N = "cohort survival", F = "fishing mortality", M = "natural mortality"),
       state = state(age, "y"), previous = state(age, "y-1"),
       same_year = state(other_age, "y"),
       age = age, other_age = other_age, scale = scale(age), other_scale = scale(other_age),
       age_correlation = age_correlation, has_steps = .historical_process_rows(dat, component) > 1L,
       age_notation = if (age_correlation)
         c(sprintf(r"(The correlation between annual innovations in adjacent age states is $\rho_{%s}$.)",
                   correlation), distance),
       off = paste("The fitted", switch(component, N = "cohort survival", F = "fishing mortality",
                                      M = "natural mortality"), "follows its systematic prediction."))
}

.model_description_process_scale <- function(dat, component, context, process) {
  design <- dat$process_sd[[component]]
  if (is.null(design)) return(list(prose = character(), equations = character()))
  if (.is_integrated(dat[[paste0(component, "_settings")]]) && !context$has_steps) {
    return(list(prose = "A single process year leaves the increment SD fixed at its starting value.",
                equations = character()))
  }
  scale_name <- if (.process_type(process) == "rw") "annual increment SD" else "annual innovation SD"
  if (isTRUE(design$default)) {
    return(list(prose = paste("The fit estimates a common", paste0(scale_name, ".")),
                equations = character()))
  }
  form <- dat[[paste0(component, "_settings")]]$sd_form
  index <- paste0(context$age, if (component == "F" && isTRUE(dat$has_fleet)) ",f")
  list(prose = paste("The model estimates the", scale_name, "from",
                    paste0(.model_description_population_formula(form), ".")),
       equations = sprintf(r"(\log\sigma_{%s}=\mathbf X_{\sigma,%s,%s}^{\top}\boldsymbol\beta_{\sigma,%s}.)",
                           context$scale, component, index, component))
}

.model_description_population_formula <- function(form) {
  .model_description_code(paste(deparse(form, width.cutoff = 500L), collapse = " "))
}

.model_description_predictor <- function(component, index, matrix, terms) {
  if (is.null(dim(matrix)) || !ncol(matrix)) ordinary <- character()
  else ordinary <- sprintf(r"(\mathbf X_{%1$s,%2$s}^{\top}\boldsymbol\beta_%1$s)", component, index)
  structured <- if (length(terms$equations) || length(terms$prose)) sprintf(r"(h_{%s,%s})", component, index)
  c(ordinary, structured)
}

.model_description_predictor_notation <- function(predictor, active = FALSE) {
  c(if (any(startsWith(predictor, "\\mathbf X")))
      "The predictor values are $\\mathbf X$ and their fitted regression coefficients are $\\boldsymbol\\beta$.",
    if (any(startsWith(predictor, "h_")))
      "The term $h$ represents structured predictor effects.",
    if (active) "The term $\\eta$ is a process deviation on the log scale.")
}

.model_description_sd_notation <- function(ctx, process) {
  if (process == "off") return(character())
  scale <- if (.process_type(process) == "rw") "annual increment SD" else "annual innovation SD"
  sprintf("The %s is $\\sigma_{%s}$.", scale, ctx$scale)
}

.model_description_mortality_blocks <- function(blocks, ages, zero = FALSE) {
  indexed <- split(as.numeric(names(blocks)), blocks, drop = TRUE)
  label <- vapply(indexed, function(x) paste0(.model_description_range(x),
    if (max(x) == max(ages)) "+"), character(1))
  outside <- setdiff(ages, unlist(indexed, use.names = FALSE))
  c(if (length(label) < length(ages) - length(outside))
      paste("Age groups", paste(label, collapse = ", "), "share one mortality state within each group."),
    if (length(outside)) paste0("Ages ", paste(outside, collapse = ", "), " ",
      if (zero) "have structural zero fishing mortality." else "retain their systematic natural mortality."))
}

.model_description_fit_average <- function(component, ages) {
  age_label <- if (length(ages) > 1L && all(diff(ages) == 1)) .model_description_range(ages)
  else paste(ages, collapse = ", ")
  list(notation = sprintf("The annual abundance-weighted average $\\overline{%s}_y$ uses ages %s in both sums.",
                          component, age_label),
       equations = sprintf(r"(\overline{%1$s}_y=
\frac{\sum_a N_{a,y}%1$s_{a,y}}{\sum_a N_{a,y}}.)", component))
}

.model_description_population <- function(dat) {
  handlers <- .model_description_population_handlers()
  ages <- dat$ages
  N <- dat$N_settings
  init <- handlers$N_init[[N$init]]
  initial <- .model_description_section("Initial abundance",
    if (is.null(init)) paste("Stored initialization", .model_description_code(N$init)) else init$prose,
    init$equations,
    help = "tinyAM-model", missing = if (is.null(init)) paste("N initialization", N$init),
    notation = c("The first model year is $y_0$, and $a_R$ is the recruitment age.",
      switch(N$init,
        exp = "Initial abundance $N$ decreases with total mortality $Z$ at the preceding age.",
        free = "The fixed coefficient $\\theta_a$ sets initial log abundance at age $a$.",
        latent = "The latent state $u_a$ sets initial log abundance at age $a$.",
        mono = "Each $d_j$ is a nonnegative decline in log abundance from the preceding age.",
        capped = "The nonnegative decrement $d_a$ gives the difference from log recruitment at age $a$.")))
  terms <- .model_description_terms(dat, "N")
  predictors <- .model_description_predictor("N", "a,y", dat$N_modmat, terms)
  ctx <- .model_description_state_context(dat, "N", "a")
  process <- .model_description_population_process(N$process, handlers$N_process, ctx)
  scale <- .model_description_process_scale(dat, "N", ctx, N$process)
  population <- .model_description_section("Cohort survival", c(
    "Beginning-of-year abundance is $N_{a,y}$. Total mortality is $Z_{a,y}=F_{a,y}+M_{a,y}$.",
    "Surviving fish advance one age. The plus group combines its own survivors with fish entering from the preceding age.",
    if (!is.null(N$mu_form)) paste("The mean formula", .model_description_population_formula(N$mu_form),
                                  "applies at the destination age and year after the surviving cohorts are combined."),
    terms$prose, process$prose, scale$prose),
    c(r"(\begin{aligned}
\widetilde N_{a,y+1}&=N_{a-1,y}e^{-Z_{a-1,y}}, &&a_R<a<A,\\
\widetilde N_{A,y+1}&=N_{A-1,y}e^{-Z_{A-1,y}}+N_{A,y}e^{-Z_{A,y}}.
\end{aligned})",
      if (length(predictors) || N$process != "off")
        paste(r"(\log N_{a,y}=\log\widetilde N_{a,y})",
              paste0("+", c(predictors, if (N$process != "off") r"(\eta_{N,a,y})"), collapse = " ")),
      terms$equations, process$equations, scale$equations),
    missing = c(process$missing, terms$missing),
    notation = c(
      "The predicted abundance is $\\widetilde N_{a,y}$ at age $a$ and year $y$. The recruitment age is $a_R$, and $A$ is the plus group.",
      "Total mortality $Z_{a,y}$ sums fishing mortality $F_{a,y}$ and natural mortality $M_{a,y}$.",
      .model_description_predictor_notation(predictors, N$process != "off"),
      .model_description_sd_notation(ctx, N$process), process$notation, terms$notation))

  recruitment <- .model_description_recruitment(dat, handlers)
  fishing <- .model_description_fishing(dat, handlers)
  natural <- .model_description_natural(dat, handlers)
  list(initial = initial, population = population, recruitment = recruitment,
       fishing = fishing, natural = natural)
}

.model_description_recruitment <- function(dat, handlers) {
  R <- dat$R_settings
  selected <- dat$rec
  process <- handlers$R_process[[selected$type]]
  if (is.function(process)) {
    process <- process(list(order = R$order, label = "recruitment", correlation = "R",
                            state = "R,y", previous = "R,y-1", scale = "\\eta,R",
                            age_correlation = FALSE))
  }
  initial <- handlers$R_init[[R$init]]
  curve <- if (!is.null(selected$curve)) handlers$recruitment_curve[[selected$curve$type]]
  terms <- .model_description_terms(dat, "R")
  predictor <- c(if (!is.null(curve)) r"(\log g(S_{y-\ell}))",
                 .model_description_predictor("R", "y", selected$matrix, terms))
  level_only <- .is_arima(R) && .is_integrated(R) && !length(predictor)
  .model_description_section("Recruitment", c(
    paste0("Recruitment $R_y=N_{a_R,y}$ enters the population at age ", min(dat$ages), "."),
    paste0("Boundary years ", .model_description_range(dat$years[selected$boundary]), "."),
    initial,
    if (!is.null(R$mu_form)) paste("The mean formula", .model_description_population_formula(R$mu_form),
                                  "defines log recruitment from the eligible modeled years."),
    if (is.null(process)) paste("Stored process", .model_description_code(selected$type)),
    if (is.null(initial)) paste("Stored initialization", .model_description_code(R$init)),
    if (!is.null(selected$curve) && is.null(curve))
      paste("Stored stock-recruit curve", .model_description_code(selected$curve$type)),
    if (!is.null(curve))
      paste0("The ", curve$label, " curve uses spawning stock biomass at lag $\\ell=",
             selected$curve$lag, "$ years. It describes median recruitment on the natural scale.",
             if (selected$curve$lag == 0L) " In a zero-lag curve, recruits contribute no mature biomass."),
    terms$prose, process$prose,
    if (selected$type != "off")
      if (is.null(selected$sd)) "The fit estimates the recruitment process SD."
      else paste0("The recruitment process SD is fixed at ", .model_description_number(selected$sd), "."),
    if (selected$type == "ar1")
      if (is.null(selected$phi)) "The fit estimates the annual recruitment correlation."
      else paste0("The annual recruitment correlation is fixed at ", .model_description_number(selected$phi), ".")),
    c(if (level_only) r"(\log R_y=\eta_{R,y}.)"
      else if (length(predictor)) paste(r"(\log\mu^R_y=)", paste(predictor, collapse = "+"))
      else if (selected$type == "rw") r"(\Delta\log\mu^R_y=0.)"
      else if (selected$type %in% c("off", "iid", "ar1", "arima")) r"(\log\mu^R_y=0.)",
      if (!level_only && selected$type %in% c("off", "iid", "ar1", "arima"))
        paste0(r"(\log R_y=\log\mu^R_y)", if (selected$type != "off") r"(+\eta_{R,y})", "."),
      curve$equation, terms$equations, process$equations),
    help = "recruitment_formulas",
    missing = c(if (is.null(process)) paste("R process", selected$type),
                if (is.null(initial)) paste("R initialization", R$init),
                if (!is.null(selected$curve) && is.null(curve)) paste("Recruitment curve", selected$curve$type),
                terms$missing),
    notation = c(
      if (!level_only) "The systematic recruitment prediction is $\\mu^R_y$ for year $y$.",
      if (!is.null(curve))
        "The function $g$ relates recruitment to spawning stock biomass $S$ using positive parameters $\\alpha$ and $\\beta$.",
      .model_description_predictor_notation(predictor, selected$type %in% c("iid", "ar1", "arima")),
      if (selected$type != "off")
        "The recruitment process SD is $\\sigma_{\\eta,R}$.",
      if (selected$type %in% c("rw", "ar1")) "The annual innovation is $\\epsilon_{R,y}$.",
      if (selected$type == "ar1") "The annual correlation is $\\phi_R$.",
      process$notation,
      terms$notation))
}

.model_description_fishing <- function(dat, handlers) {
  F <- dat$F_settings
  has_fleet <- isTRUE(dat$has_fleet)
  blocks <- if (has_fleet) dat$F_blocks else list(F$age_blocks)
  terms <- .model_description_terms(dat, "F")
  shape <- lengths(lapply(blocks, levels))
  age <- if (any(shape < lengths(blocks))) "b" else "a"
  ctx <- .model_description_state_context(dat, "F", age, has_fleet)
  process <- .model_description_population_process(F$process, handlers$F_process, ctx)
  scale <- .model_description_process_scale(dat, "F", ctx, F$process)
  index <- paste0("a,y", if (has_fleet) ",f")
  predictor <- .model_description_predictor("F", index, dat$F_modmat, terms)
  correlation <- names(Filter(function(axis) length(axis$levels) > 0L, dat$F_cor))
  sharing <- lapply(correlation, function(dimension) {
    fit_group <- dat$F_cor[[dimension]]
    if (!length(fit_group$index)) return(character())
    included <- !is.na(fit_group$index)
    active <- names(fit_group$group)[included]
    groups <- split(active, fit_group$group[included], drop = TRUE)
    members <- vapply(groups, function(fleets) paste(vapply(fleets, .model_description_code, ""), collapse = ", "), "")
    inactive <- setdiff(names(fit_group$group), active)
    c(if (length(active) && has_fleet)
        paste0(if (dimension == "year" && .is_arima(F)) "Fleets sharing ARIMA coefficients "
               else paste0("Fleets sharing an estimated ", dimension, " correlation "), paste(
          paste0(vapply(intersect(names(members), fit_group$levels), .model_description_code, ""),
                 " (", members[intersect(names(members), fit_group$levels)], ")"), collapse = "; "), "."),
      if (length(inactive))
        paste0("The ", dimension, " correlation is zero when that dimension has one state.",
               if (has_fleet) paste(" This applies to", paste(vapply(inactive, .model_description_code, ""), collapse = ", "), ".")))
  })
  ranges <- lapply(blocks, .model_description_mortality_blocks, ages = dat$ages, zero = TRUE)
  if (has_fleet) {
    ranges <- Map(function(name, x) if (length(x)) paste("Fleet", .model_description_code(name), paste(x, collapse = " ")),
                  names(blocks), ranges)
  }
  average <- .model_description_fit_average("F", F$mean_ages)
  .model_description_section("Fishing mortality", c(
    if (has_fleet) "Total fishing mortality sums the rates from all fleets. Fleet process deviations are independent even when fleets share correlation parameters.",
    if (!is.null(F$mu_form)) paste("The mean formula", .model_description_population_formula(F$mu_form),
                                  "uses predictors from the catch table on the log scale."),
    if (is.null(F$mu_form)) {
      if (.is_arima(F)) "The process starts at the estimated initial log fishing mortality in each active age state."
      else "Log fishing mortality follows a random walk with an estimated initial level. The annual change has mean zero."
    },
    if (length(dat$F_scopes)) "Scoped formulas have separate coefficients for their fleet. Formula terms outside scopes share coefficients across fleets.",
    if (.is_integrated(F) && length(predictor))
      "Mean covariates enter through changes between successive years. Constant directions cancel from the increments.",
    unlist(ranges, use.names = FALSE),
    terms$prose, process$prose, unlist(sharing, use.names = FALSE), scale$prose),
    c(if (has_fleet) r"(F_{a,y}=\sum_f F_{a,y,f}.)",
      sprintf(r"(\log F_{%s}=%s\qquad\text{for fished ages}.)", index,
        paste(c(predictor, if (F$process != "off")
          sprintf(r"(\eta_{%s})", if (age == "a") ctx$state else sub(",b,", ",b(a),", ctx$state)),
          if (!length(predictor) && F$process == "off") "0"), collapse = " + ")),
      if (any(F$state_index == 0L))
        sprintf(r"(F_{%s}=0\quad\text{at structurally unfished ages}.)", index),
      terms$equations, process$equations, scale$equations, average$equations),
    help = "tinyAM-model", missing = c(process$missing, terms$missing),
    notation = c(
      if (has_fleet) "Fishing mortality $F_{a,y,f}$ is the rate at age $a$, year $y$, and fleet $f$."
      else "Fishing mortality $F_{a,y}$ is the rate at age $a$ and year $y$.",
      if (age == "b" && F$process != "off")
        "The index $b(a)$ identifies the fishing mortality block containing age $a$ in its fleet.",
      .model_description_predictor_notation(predictor, F$process != "off"),
      .model_description_sd_notation(ctx, F$process), process$notation, terms$notation,
      average$notation))
}

.model_description_natural <- function(dat, handlers) {
  M <- dat$M_settings
  active <- M$process != "off"
  terms <- .model_description_terms(dat, "M")
  predictor <- .model_description_predictor("M", "a,y", dat$M_modmat, terms)
  supplied <- !is.null(M$mu_supplied)
  baseline <- unique(as.numeric(dat$log_mu_supplied_m))
  constant <- supplied && length(baseline) == 1L && is.finite(baseline)
  baseline <- if (constant) .model_description_number(exp(baseline))
  fixed <- constant && !length(predictor) && !active
  if (supplied) predictor <- c(if (constant) sprintf(r"(\log(%s))", baseline) else r"(\log M^{\mathrm{sup}}_{a,y})", predictor)
  ctx <- .model_description_state_context(dat, "M", "b")
  process <- .model_description_population_process(M$process, handlers$M_process, ctx)
  scale <- .model_description_process_scale(dat, "M", ctx, M$process)
  average <- .model_description_fit_average("M", M$mean_ages)
  .model_description_section("Natural mortality", c(
    if (fixed) "Natural mortality is fixed at the supplied rate for all ages and years."
    else if (constant) paste0("The supplied baseline is ", baseline, " per year."),
    if (supplied) paste("The supplied rate comes from", paste0(.model_description_population_formula(M$mu_supplied), ".")),
    if (!is.null(M$mu_form)) paste("The mean formula", .model_description_population_formula(M$mu_form),
                                  "adds fitted effects on the log scale.",
                                  if (supplied) "The supplied rate acts as an offset without a fitted intercept."),
    if (active) c(
      .model_description_mortality_blocks(M$age_blocks, dat$ages),
      paste0("Deviations begin in ", M$first_dev_year,
             ". Before this year and outside the selected ages, natural mortality equals its systematic value.")),
    terms$prose, process$prose, scale$prose),
    c(if (fixed) sprintf(r"(M_{a,y} = %s\ \mathrm{yr}^{-1}.)", baseline)
      else paste0(r"(\log M_{a,y}=)", paste(c(predictor,
        if (active) r"(\eta_{M,b(a),y})",
        if (!length(predictor) && !active) "0"), collapse = " + "), "."),
      terms$equations, process$equations, scale$equations, average$equations),
    missing = c(process$missing, terms$missing),
    notation = c(
      "Natural mortality $M_{a,y}$ is the rate at age $a$ and year $y$.",
      if (supplied && !constant) "The supplied rate is $M^{\\mathrm{sup}}_{a,y}$.",
      if (active) "The index $b(a)$ identifies the block containing age $a$. The deviation is zero outside the process ages and years.",
      .model_description_predictor_notation(predictor, active),
      .model_description_sd_notation(ctx, M$process), process$notation, terms$notation,
      average$notation))
}
