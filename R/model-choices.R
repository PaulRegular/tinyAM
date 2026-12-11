# Choices used by the fitting validators and the model-description checks.
.model_feature_choices <- list(
  N_process = c("off", "iid", "rw", "ar1"),
  R_process = c("off", "rw", "iid", "ar1"),
  F_process = c("off", "iid", "rw", "cor_rw", "ar1"),
  M_process = c("off", "iid", "rw", "ar1"),
  N_init = c("exp", "free", "latent", "mono", "capped"),
  R_init = c("free", "latent"),
  recruitment_curve = c("bh", "ricker"),
  covariate_process = c("iid", "rw", "ar1"),
  covariate_scale = c("identity", "log"),
  covariate_settings = c("process", "process_scale", "mean", "sd", "phi"),
  observation_correlation = c("independent", "ar1"),
  q_link = c("log", "logit"),
  delta_link = c("logit-link", "poisson-link"),
  family = c("lognormal", "gamma", "gengamma", "tweedie",
             "delta_lognormal", "delta_gamma", "delta_gengamma"),
  projection_control = c("F_mult", "catch"),
  formula_process = c("iid", "rw", "ar1"),
  selectivity_curve = c("logistic", "normal", "double_logistic"),
  smooth = c("s", "t2"),
  smooth_basis = c("tp", "cr")
)
