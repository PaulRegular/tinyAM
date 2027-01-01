# Each tuple identifies one prepared effect and the equation shared by both views.
.model_description_term_handlers <- list(
  iid = list(name = "Independent Gaussian effect",
    equations = r"(h_i^{\mathrm{Gaussian}}=z_i u_{g_i,k_i},\qquad
u_{g,k}\sim\mathcal N(0,\sigma_h^2).)"),
  rw = list(name = "Random-walk formula effect with a zero first level",
    equations = c(r"(h_i^{\mathrm{Gaussian}}=z_i u_{g_i,k_i},\qquad u_{g,1}=0.)",
      r"(u_{g,k}-u_{g,k-1}\sim\mathcal N(0,\sigma_h^2).)")),
  ar1 = list(name = "AR(1) formula effect, initialized in its stationary distribution",
    equations = c(r"(h_i^{\mathrm{Gaussian}}=z_i u_{g_i,k_i}.)",
      r"(u_{g,k}\mid u_{g,k-1}\sim\mathcal N(\phi_h u_{g,k-1},\sigma_h^2).)",
      r"(u_{g,1}\sim\mathcal N\!\left(0,\frac{\sigma_h^2}{1-\phi_h^2}\right).)")),
  logistic = list(name = "Ascending logistic selectivity",
    notation = "In the logistic curve $s(x)$, the predictor is $x$. The curve reaches half its maximum at $x_{50}$, and $k$ controls its steepness.",
    equations = r"(s(x)=\{1+\exp[-k(x-x_{50})]\}^{-1},\qquad k>0.)"),
  normal = list(name = "Normal-shaped selectivity",
    notation = "The normal curve peaks at $x_{\\mathrm{peak}}$ and has width $w$ on the predictor scale.",
    equations = r"(s(x)=\exp[-(x-x_{\mathrm{peak}})^2/(2w^2)],\qquad w>0.)"),
  double_logistic = list(name = "Double-logistic selectivity",
    notation = "In the double logistic, $x_{50}^{\\uparrow}$ and $x_{50}^{\\downarrow}$ give the half-maximum points of the rising and falling components. Their widths are $w^{\\uparrow}$ and $w^{\\downarrow}$.",
    equations = r"(s(x)=\{1+\exp[-(x-x_{50}^{\uparrow})/w^{\uparrow}]\}^{-1}
\{1+\exp[(x-x_{50}^{\downarrow})/w^{\downarrow}]\}^{-1},
\qquad w^{\uparrow},w^{\downarrow}>0.)"),
  smooth = list(name = "Penalized smooth",
    notation = "The smooth uses basis values $\\mathbf b_{j,i}$ at row $i$ and penalized coefficients $\\mathbf u_j$ for penalty $j$. Their SD is $\\sigma_{u,j}$.",
    equations = r"(h_i^{\mathrm{smooth}}=\sum_j \mathbf b_{j,i}^{\top}\mathbf u_j,\qquad
\mathbf u_j\sim\mathcal N(\mathbf0,\sigma_{u,j}^2\mathbf I).)")
)

.model_description_mono <- function(steps) {
  if (!NROW(steps)) return(list())
  cols <- intersect(c("variable", "by", "by_level", "scope"), names(steps))
  descriptors <- unique(steps[cols])
  prose <- vapply(seq_len(nrow(descriptors)), function(i) {
    x <- descriptors[i, , drop = FALSE]
    take <- rep(TRUE, nrow(steps))
    for (key in cols) {
      take <- take & if (is.na(x[[key]])) is.na(steps[[key]]) else
        !is.na(steps[[key]]) & steps[[key]] == x[[key]]
    }
    levels <- unique(c(steps$from_level[take], steps$to_level[take]))
    paste0("Monotonic effect of ", .model_description_code(x$variable),
      if (!is.na(x$by)) paste0(" in ", .model_description_code(paste0(x$by, " = ", x$by_level))),
      if (length(x$scope) && !is.na(x$scope)) paste0(" for ", .model_description_code(x$scope)),
      ". The effect accumulates estimated nonnegative steps across the ordered levels ",
      paste(vapply(levels, .model_description_code, ""), collapse = ", "), ".")
  }, character(1))
  list(prose = prose,
       notation = "For a monotonic effect, $k_i$ is the position of the predictor value in the ordered levels and $d_j$ is the increment from level $j$ to level $j+1$.",
       equations = r"(h_i^{\mathrm{mono}}=\sum_{j=1}^{k_i-1}d_j,\qquad d_j\geq0.)")
}

.model_description_density_handlers <- list(
  N = "age-specific abundance", B = "age-specific biomass",
  N_total = "total abundance", B_total = "total biomass",
  ratio = "a positive covariate per unit of stock biomass",
  value = "the latent covariate in its original units",
  log = "the latent log covariate"
)

.model_description_midpoint <- function(symbol, x50, quantity) {
  paste0("The response midpoint $", symbol, "$ is ",
    if (is.null(x50)) "estimated" else paste("fixed at", .model_description_number(x50)),
    " in the units of ", quantity, ".")
}

.model_description_covariate_effect <- function(term, component, dat) {
  kind <- .model_description_density_handlers[[term$kind]]
  if (is.null(kind)) return(list(missing = paste(component, "covariate effect", term$label)))
  label <- .model_description_code(term$label)
  if (term$kind %in% c("value", "log")) {
    quantity <- if (term$kind == "value" && dat$covariates[[term$name]]$process_scale == "log") "e^{x_y}" else "x_y"
    return(list(prose = paste0("Effect ", label, " uses ", kind, "."),
      notation = "The annual covariate state is $x_y$ on the modelling scale. Its fitted coefficient is $\\beta^{\\mathrm{cov}}$.",
      equations = paste0("h_i=\\beta^{\\mathrm{cov}} ", quantity, ".")))
  }
  time <- if (component == "q") "at the survey date" else if (1L %in% term$year) {
    "at the start of every year"
  } else "at the start of each year from year two"
  if (identical(term$response, "saturating")) {
    ratio <- term$kind == "ratio"
    return(list(
      prose = paste0("Density effect ", label, " uses ", kind, " ", time, "."),
      notation = c(
        paste0("The experimental saturating response uses $D_i$, ", kind, " ", time, "."),
        .model_description_midpoint("H_M", term$x50, kind),
        "Each term has a signed coefficient $b_M$ shared across ages. It gives the limiting change in log mortality as $D_i$ increases.",
        if (ratio)
          "The numerator has log state $x_y$. At a fixed numerator, a positive coefficient increases mortality as total biomass $B_y$ falls."
        else "A negative coefficient increases mortality as density falls."),
      equations = c(r"(h_i^{\mathrm{density}}=b_M\frac{D_i}{H_M+D_i}.)",
        if (ratio) r"(D_i=e^{x_y}/B_y.)")))
  }
  list(prose = paste0("Density effect ", label, " uses ", kind, " ", time, "."),
       notation = paste0("The fitted exponent $\\beta_D$ relates the density quantity $D_i$ to ",
         if (component == "q") "catchability." else "natural mortality.",
         if (term$kind == "ratio") " The numerator is the latent covariate with log state $x_y$. The denominator $B_y$ is total stock biomass."
         else paste0(" The quantity $D_i$ is ", kind, " ", time, ".")),
       equations = c(r"(h_i^{\mathrm{density}}=\beta_D\log D_i.)",
         if (term$kind == "ratio") r"(\log D_i=x_y-\log B_y.)"))
}

.model_description_smooth_bases <- list(
  tp = c(type = "tprs.smooth", label = "thin-plate regression spline"),
  cr = c(type = "cr.smooth", label = "cubic regression spline")
)

.model_description_smooth_forms <- c(s = "Univariate basis.", t2 = "Tensor-product basis.")

.model_description_term <- function(term, data) {
  kind <- .model_description_term_handlers[[term$type]]
  if (is.null(kind)) return(list(missing = paste("Structured effect", term$type, term$id)))
  scope <- if (length(term$scope)) {
    paste("for", term$scope$type, .model_description_code(term$scope$name))
  }
  grouped <- if (!is.null(term$by)) {
    if (is.numeric(data[[term$by]])) {
      paste("with numeric multiplier", .model_description_code(term$by))
    } else {
      paste("grouped by", .model_description_code(term$by))
    }
  }
  detail <- paste0(paste(c(kind$name, "for", .model_description_code(term$variable), scope, grouped),
                         collapse = " "), ".")
  missing <- character()
  if (term$type == "smooth") {
    margins <- term$smooth$margin
    if (!length(margins)) margins <- list(term$smooth)
    bases <- .model_description_smooth_bases
    types <- vapply(margins, function(m) class(m)[1L], "")
    labels <- unname(stats::setNames(vapply(bases, `[[`, "", "label"),
                                    vapply(bases, `[[`, "", "type"))[types])
    if (anyNA(labels)) missing <- paste("Smooth basis", unique(types[is.na(labels)]))
    if (any(!is.na(labels))) {
      form <- if (length(margins) > 1L) "t2" else "s"
      detail <- paste(detail, .model_description_smooth_forms[[form]],
        paste(paste0(labels[!is.na(labels)], " (basis size ",
          vapply(margins[!is.na(labels)], function(m) as.integer(m$bs.dim), 1L), ")"),
          collapse = ", "), "Penalized coefficients have an estimated SD for each penalty.")
    }
  }
  notation <- kind$notation
  if (term$type %in% c("iid", "rw", "ar1")) {
    notation <- c(
      "For a Gaussian effect at row $i$, the level is $k_i$ and the group is $g_i$. The multiplier $z_i$ is one unless a numeric covariate scales the effect.",
      "The group trajectories $u_{g,k}$ are independent with a common process SD $\\sigma_h$.",
      if (term$type == "ar1") "The correlation between successive levels is $\\phi_h$.")
    detail <- paste(detail,
      if (is.null(term$sd)) "The process SD is estimated."
      else paste0("The process SD is supplied as ", .model_description_number(term$sd), "."),
      if (term$type == "ar1") {
        if (is.null(term$phi)) "The AR(1) correlation is estimated."
        else paste0("The AR(1) correlation is supplied as ", .model_description_number(term$phi), ".")
      })
  }
  list(prose = detail, notation = notation, equations = kind$equations, missing = missing)
}

.model_description_terms <- function(dat, component) {
  terms <- dat[[paste0(component, "_terms")]]
  effects <- lapply(terms, .model_description_term,
                    data = .smooth_component_data(dat, component))
  latent <- lapply(dat$covariate_terms[[component]], .model_description_covariate_effect,
                   component = component, dat = dat)
  mono <- switch(component, q = dat$q_mono_steps, F = dat$F_mono_steps)
  scopes <- switch(component, q = dat$q_scope_components, F = dat$F_scopes)
  scope <- function(x) paste0("Formula ", .model_description_code(deparse1(x$formula)),
                             " applies to ", x$type, " ", .model_description_code(x$name), ".")
  all <- c(effects, latent, list(.model_description_mono(mono),
    list(prose = vapply(scopes, scope, ""))))
  collect <- function(key) unique(unlist(lapply(all, `[[`, key), use.names = FALSE))
  list(prose = collect("prose"), notation = collect("notation"), equations = collect("equations"),
       missing = collect("missing"))
}
