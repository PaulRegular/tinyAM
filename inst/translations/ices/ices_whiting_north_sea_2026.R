# North Sea whiting, ICES 2026. Both surveys pool ages 6 and older.
translate <- function(source) {
  years <- 1978:2026
  ages <- 0:6

  inputs <- source$inputs
  # Carry the last numerical mortality surface through the 2026 survey year.
  m_rows <- .translation_measure(inputs, "M", "natural_mortality_at_age")
  last_m_year <- max(as.integer(m_rows$year), na.rm = TRUE)
  extra_years <- setdiff(years, unique(as.integer(m_rows$year)))
  if (length(extra_years)) {
    m_last <- m_rows[as.integer(m_rows$year) == last_m_year, , drop = FALSE]
    extra_m <- m_last[rep(seq_len(nrow(m_last)), each = length(extra_years)), , drop = FALSE]
    extra_m$year <- rep(extra_years, times = nrow(m_last))
    extra_m$source_type <- "translation_assumption"
    extra_m$transformation <- "Held the final numerical M input through the remaining model years as a fixed tinyAM assumption."
    extra_m$notes <- paste(
      "Translation-only baseline extension. The official SAM run estimates",
      "later M values with its mortality GMRF."
    )
    inputs <- rbind(inputs, extra_m)
  }

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, inputs,
    years = years, ages = 0:8, # Keep all source ages so prepare_tam() sums catches at 6+.
    assumptions = source$assumptions
  )

  obs$index$q_key <- interaction(obs$index$survey, obs$index$q_block,
    drop = TRUE, lex.order = TRUE
  )

  # Preserve the five native IBTS log SD groups alongside relative SDs.
  obs$index$sd_key <- with(obs$index, interaction(
    survey, cut(age, c(-1, 0, 4, 6)), drop = TRUE
  ))

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 2:5),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + cut(age, c(-1, 0, 5, 6))),
    index_settings = list(
      cor_str = "ar1", q_form = ~ 0 + q_key,
      sd_form = ~ 0 + sd_key, sd_supplied = ~ relative_sd
    )
  )
}

comparison <- function(source, spec) {
  age_plus_group <- max(spec$ages)
  # Match the official predicted catches to the fitted 6+ observations.
  comparison_outputs <- source$outputs
  older <- which(comparison_outputs$measure == "predicted_catch" &
    comparison_outputs$age >= age_plus_group)
  if (length(older)) {
    plus <- comparison_outputs[older, ]
    plus$value <- stats::ave(plus$value, plus$year, FUN = sum)
    plus <- plus[plus$age == age_plus_group, ]
    plus$age_group <- paste0(age_plus_group, "+")
    plus$se <- plus$lwr <- plus$upr <- NA_real_
    comparison_outputs <- rbind(comparison_outputs[-older, ], plus)
  }
  list(comparison_outputs = comparison_outputs)
}
