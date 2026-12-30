# Declarative typed option schemas for `jaspProcessNg` (`ClassicProcess` & `BayesianProcess`).
# Mirrors every control in `inst/qml/ClassicProcess.qml`, `inst/qml/BayesianProcess.qml`,
# and `inst/qml/common/*.qml` so `jaspNg::jasp_check(MODULE, check_qml_options = TRUE)` passes
# with 0 errors and 0 warnings.

.PROC_COLOR_PALETTES <- c(
  "colorblind", "colorblind2", "colorblind3", "jaspPalette",
  "viridis", "ggplot2", "gray", "blue", "sportsTeamsNBA", "grandBudapest",
  "default", "colorblindalt"
)

.PROC_LOCAL_TEST_TYPES <- c(
  "cis", "cis.loess", "cis.chisq",
  "tetrads", "tetrads.within", "tetrads.between", "tetrads.epistemic"
)

.PROC_LOCAL_TEST_CORRECTIONS <- c(
  "none", "holm", "hochberg", "hommel", "bonferroni", "BH", "BY"
)

#' Nested schema for a single row inside `processRelationships` (`ComponentsList`).
ProcessRelationshipSchema <- jaspNg::jasp_options(
  process_independent = jaspNg::opt_var(default = ""),
  process_dependent   = jaspNg::opt_var(default = ""),
  process_type        = jaspNg::opt_enum(
    c("", "mediators", "moderators", "confounders", "directs"),
    default = ""
  ),
  process_variable    = jaspNg::opt_var(default = "")
)

#' Nested schema for a single row inside `moderationProbes` (`ComponentsList`).
ModerationProbePercentileSchema <- jaspNg::jasp_options(
  probe_percentile = jaspNg::opt_number(default = 50.0, min = 0.0, max = 100.0)
)

#' Nested schema for a single row inside `moderationProbesMeanSD` (`ComponentsList`).
ModerationProbeSDSchema <- jaspNg::jasp_options(
  probe_sd = jaspNg::opt_number(default = 0.0, min = -10.0, max = 10.0, alias = "probeSD")
)

.default_percentile_probes <- function() {
  list(
    list(probe_percentile = 16.0),
    list(probe_percentile = 50.0),
    list(probe_percentile = 84.0)
  )
}

.default_sd_probes <- function() {
  list(
    list(probe_sd = -1.0),
    list(probe_sd = 0.0),
    list(probe_sd = 1.0)
  )
}

#' Nested schema for a single tab inside `ClassicProcess` `processModels` (`TabView`).
ClassicProcessModelSchema <- jaspNg::jasp_options(
  name                         = jaspNg::opt_string(default = "Model 1"),
  input_type                   = jaspNg::opt_enum(c("inputVariables", "inputModelNumber"), default = "inputVariables"),
  process_relationships        = jaspNg::opt_list(default = list(), item_schema = ProcessRelationshipSchema),
  model_number                 = jaspNg::opt_int(default = 1L, min = 1L, max = 92L),
  model_number_independent     = jaspNg::opt_var(default = ""),
  model_number_mediators       = jaspNg::opt_vars(default = character(0)),
  model_number_moderator_w     = jaspNg::opt_var(default = "", alias = "modelNumberModeratorW"),
  model_number_moderator_z     = jaspNg::opt_var(default = "", alias = "modelNumberModeratorZ"),
  model_number_covariates      = jaspNg::opt_vars(default = character(0)),
  independent_covariances      = jaspNg::opt_bool(default = TRUE),
  mediator_covariances         = jaspNg::opt_bool(default = FALSE),
  dependent_covariances        = jaspNg::opt_bool(default = FALSE),
  path_coefficients            = jaspNg::opt_bool(default = TRUE),
  intercepts                   = jaspNg::opt_bool(default = FALSE),
  mediation_effects            = jaspNg::opt_bool(default = TRUE),
  total_effects                = jaspNg::opt_bool(default = TRUE),
  residual_covariances         = jaspNg::opt_bool(default = FALSE),
  local_tests                  = jaspNg::opt_bool(default = FALSE),
  local_test_type              = jaspNg::opt_enum(.PROC_LOCAL_TEST_TYPES, default = "cis"),
  local_test_bootstrap         = jaspNg::opt_bool(default = FALSE),
  local_test_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 10L, max = 100000L),
  conceptual_path_plot         = jaspNg::opt_bool(default = TRUE),
  statistical_path_plot        = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot      = jaspNg::opt_bool(default = FALSE),
  residual_qq_plot             = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                   = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level             = jaspNg::opt_ci(default = 0.95)
)

#' Nested schema for a single tab inside `BayesianProcess` `processModels` (`TabView`).
BayesianProcessModelSchema <- jaspNg::jasp_options(
  name                         = jaspNg::opt_string(default = "Model 1"),
  input_type                   = jaspNg::opt_enum(c("inputVariables", "inputModelNumber"), default = "inputVariables"),
  process_relationships        = jaspNg::opt_list(default = list(), item_schema = ProcessRelationshipSchema),
  model_number                 = jaspNg::opt_int(default = 1L, min = 1L, max = 92L),
  model_number_independent     = jaspNg::opt_var(default = ""),
  model_number_mediators       = jaspNg::opt_vars(default = character(0)),
  model_number_moderator_w     = jaspNg::opt_var(default = "", alias = "modelNumberModeratorW"),
  model_number_moderator_z     = jaspNg::opt_var(default = "", alias = "modelNumberModeratorZ"),
  model_number_covariates      = jaspNg::opt_vars(default = character(0)),
  independent_covariances      = jaspNg::opt_bool(default = TRUE),
  mediator_covariances         = jaspNg::opt_bool(default = FALSE),
  dependent_covariances        = jaspNg::opt_bool(default = FALSE),
  path_coefficients            = jaspNg::opt_bool(default = TRUE),
  intercepts                   = jaspNg::opt_bool(default = FALSE),
  mediation_effects            = jaspNg::opt_bool(default = TRUE),
  total_effects                = jaspNg::opt_bool(default = TRUE),
  residual_covariances         = jaspNg::opt_bool(default = FALSE),
  conceptual_path_plot         = jaspNg::opt_bool(default = TRUE),
  statistical_path_plot        = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot      = jaspNg::opt_bool(default = FALSE),
  residual_qq_plot             = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                   = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level             = jaspNg::opt_ci(default = 0.95)
)

#' Options schema for `ClassicProcess`.
ClassicProcessOptions <- jaspNg::jasp_options(
  dependent                                  = jaspNg::opt_var(default = NULL),
  covariates                                 = jaspNg::opt_vars(default = character(0)),
  factors                                    = jaspNg::opt_vars(default = character(0)),
  process_models                             = jaspNg::opt_list(default = list(), item_schema = ClassicProcessModelSchema),

  # Options section
  parameter_labels                           = jaspNg::opt_bool(default = FALSE),
  syntax                                     = jaspNg::opt_bool(default = FALSE),
  r_squared                                  = jaspNg::opt_bool(default = TRUE),
  aic_weights                                = jaspNg::opt_bool(default = FALSE),
  bic_weights                                = jaspNg::opt_bool(default = FALSE),
  hayes_number                               = jaspNg::opt_bool(default = FALSE),
  moderated_mediation_index                  = jaspNg::opt_bool(default = FALSE),
  mean_centered_moderation                   = jaspNg::opt_bool(default = TRUE),
  standardized_model_estimates               = jaspNg::opt_bool(default = FALSE),
  ci_level                                   = jaspNg::opt_ci(default = 0.95),
  error_calculation_method                   = jaspNg::opt_enum(c("standard", "robust", "bootstrap"), default = "standard"),
  bootstrap_samples                          = jaspNg::opt_int(default = 1000L, min = 10L, max = 100000L),
  bootstrap_ci_type                          = jaspNg::opt_enum(
    c("percentile", "percentileBiasCorrected", "normalTheory"),
    default = "percentile"
  ),
  set_seed                                   = jaspNg::opt_bool(default = FALSE),
  seed                                       = jaspNg::opt_int(default = 1L),

  # Plots section
  use_color_palette                          = jaspNg::opt_bool(default = TRUE),
  color_palette                              = jaspNg::opt_enum(.PROC_COLOR_PALETTES, default = "colorblind"),
  statistical_path_plots_covariances         = jaspNg::opt_bool(default = FALSE),
  statistical_path_plots_residual_variances  = jaspNg::opt_bool(default = FALSE),
  statistical_path_plots_parameter_estimates = jaspNg::opt_bool(default = FALSE),
  path_plots_legend_labels                   = jaspNg::opt_bool(default = TRUE),
  path_plots_legend_color                    = jaspNg::opt_bool(default = FALSE),
  path_plots_label_length                    = jaspNg::opt_int(default = 3L, min = 1L, max = 20L),

  # Advanced -> Set for All Models (QML defaults forwarded into per-model controls)
  independent_covariances_for_all_models     = jaspNg::opt_bool(default = TRUE),
  mediator_covariances_for_all_models        = jaspNg::opt_bool(default = FALSE),
  dependent_covariances_for_all_models       = jaspNg::opt_bool(default = FALSE),
  path_coefficients_for_all_models           = jaspNg::opt_bool(default = TRUE),
  intercepts_for_all_models                  = jaspNg::opt_bool(default = FALSE),
  mediation_effects_for_all_models           = jaspNg::opt_bool(default = TRUE),
  total_effects_for_all_models               = jaspNg::opt_bool(default = TRUE),
  residual_covariances_for_all_models        = jaspNg::opt_bool(default = FALSE),
  conceptual_path_plots_for_all_models       = jaspNg::opt_bool(default = TRUE),
  statistical_path_plots_for_all_models      = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot_for_all_models     = jaspNg::opt_bool(default = FALSE),
  residual_qq_plot_for_all_models            = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_for_all_models                  = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level_for_all_models            = jaspNg::opt_ci(default = 0.95),
  local_tests_for_all_models                 = jaspNg::opt_bool(default = FALSE),
  local_test_type_for_all_models             = jaspNg::opt_enum(.PROC_LOCAL_TEST_TYPES, default = "cis"),
  local_test_bootstrap_for_all_models        = jaspNg::opt_bool(default = FALSE),
  local_test_bootstrap_samples_for_all_models = jaspNg::opt_int(default = 1000L, min = 10L, max = 100000L),
  local_test_correction_for_all_models       = jaspNg::opt_enum(.PROC_LOCAL_TEST_CORRECTIONS, default = "bonferroni"),

  # Advanced -> Estimation
  na_action                                  = jaspNg::opt_enum(c("listwise", "fiml"), default = "listwise"),
  emulation                                  = jaspNg::opt_enum(c("lavaan", "mplus", "eqs"), default = "lavaan"),
  estimator                                  = jaspNg::opt_enum(c("default", "ml", "gls", "wls", "uls", "dwls"), default = "default"),

  # Advanced -> Moderation probes
  moderation_probe_type                      = jaspNg::opt_enum(c("percentile", "meanSD"), default = "percentile"),
  moderation_probes                          = jaspNg::opt_list(
    default     = .default_percentile_probes(),
    item_schema = ModerationProbePercentileSchema
  ),
  moderation_probes_mean_sd                  = jaspNg::opt_list(
    default     = .default_sd_probes(),
    item_schema = ModerationProbeSDSchema,
    alias       = "moderationProbesMeanSD"
  )
)

#' Options schema for `BayesianProcess`.
BayesianProcessOptions <- jaspNg::jasp_options(
  dependent                                  = jaspNg::opt_var(default = NULL),
  covariates                                 = jaspNg::opt_vars(default = character(0)),
  factors                                    = jaspNg::opt_vars(default = character(0)),
  process_models                             = jaspNg::opt_list(default = list(), item_schema = BayesianProcessModelSchema),

  # Options section
  prior_distributions                        = jaspNg::opt_bool(default = FALSE),
  parameter_labels                           = jaspNg::opt_bool(default = FALSE),
  syntax                                     = jaspNg::opt_bool(default = FALSE),
  bic_weights                                = jaspNg::opt_bool(default = FALSE),
  hayes_number                               = jaspNg::opt_bool(default = FALSE),
  mcmc_burnin                                = jaspNg::opt_int(default = 500L, min = 10L),
  mcmc_samples                               = jaspNg::opt_int(default = 1000L, min = 10L),
  mcmc_chains                                = jaspNg::opt_int(default = 3L, min = 1L),
  set_seed                                   = jaspNg::opt_bool(default = FALSE),
  seed                                       = jaspNg::opt_int(default = 1L),
  ci_level                                   = jaspNg::opt_ci(default = 0.95),
  mean_centered_moderation                   = jaspNg::opt_bool(default = TRUE),

  # Plots section
  use_color_palette                          = jaspNg::opt_bool(default = TRUE),
  color_palette                              = jaspNg::opt_enum(.PROC_COLOR_PALETTES, default = "colorblind"),
  statistical_path_plots_covariances         = jaspNg::opt_bool(default = FALSE),
  statistical_path_plots_residual_variances  = jaspNg::opt_bool(default = FALSE),
  statistical_path_plots_parameter_estimates = jaspNg::opt_bool(default = FALSE),
  path_plots_legend_labels                   = jaspNg::opt_bool(default = TRUE),
  path_plots_legend_color                    = jaspNg::opt_bool(default = FALSE),
  path_plots_label_length                    = jaspNg::opt_int(default = 3L, min = 1L, max = 20L),

  # MCMC Plots
  aggregated_chains                          = jaspNg::opt_bool(default = TRUE),
  legend                                     = jaspNg::opt_bool(default = TRUE),
  density_plot                               = jaspNg::opt_bool(default = FALSE),
  histogram_plot                             = jaspNg::opt_bool(default = FALSE),
  trace_plot                                 = jaspNg::opt_bool(default = FALSE),
  auto_cor_plot                              = jaspNg::opt_bool(default = FALSE),
  auto_cor_plot_lags                         = jaspNg::opt_int(default = 20L, min = 1L, max = 100L),
  auto_cor_plot_type                         = jaspNg::opt_enum(c("lines", "bars"), default = "lines"),
  bivariate_scatter_plot                     = jaspNg::opt_bool(default = FALSE),
  bivariate_scatter_diagonal_type            = jaspNg::opt_enum(c("density", "histogram"), default = "density"),
  bivariate_scatter_off_diagonal_type        = jaspNg::opt_enum(c("hexagon", "contour"), default = "hexagon"),

  # Advanced -> Set for All Models
  independent_covariances_for_all_models     = jaspNg::opt_bool(default = TRUE),
  mediator_covariances_for_all_models        = jaspNg::opt_bool(default = FALSE),
  dependent_covariances_for_all_models       = jaspNg::opt_bool(default = FALSE),
  path_coefficients_for_all_models           = jaspNg::opt_bool(default = TRUE),
  intercepts_for_all_models                  = jaspNg::opt_bool(default = FALSE),
  mediation_effects_for_all_models           = jaspNg::opt_bool(default = TRUE),
  total_effects_for_all_models               = jaspNg::opt_bool(default = TRUE),
  residual_covariances_for_all_models        = jaspNg::opt_bool(default = FALSE),
  conceptual_path_plots_for_all_models       = jaspNg::opt_bool(default = TRUE),
  statistical_path_plots_for_all_models      = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot_for_all_models     = jaspNg::opt_bool(default = FALSE),
  residual_qq_plot_for_all_models            = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_for_all_models                  = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level_for_all_models            = jaspNg::opt_ci(default = 0.95),

  # Advanced -> Prior distributions (`FormulaField`)
  nu_prior_mu                                = jaspNg::opt_formula(default = 0.0),
  nu_prior_sigma                             = jaspNg::opt_formula(default = 32.0, min = 1e-12),
  beta_prior_mu                              = jaspNg::opt_formula(default = 0.0),
  beta_prior_sigma                           = jaspNg::opt_formula(default = 10.0, min = 1e-12),
  psi_prior_alpha                            = jaspNg::opt_formula(default = 1.0, min = 1e-12),
  psi_prior_beta                             = jaspNg::opt_formula(default = 0.5, min = 1e-12),
  rho_prior_alpha                            = jaspNg::opt_formula(default = 1.0, min = 1e-12),
  rho_prior_beta                             = jaspNg::opt_formula(default = 1.0, min = 1e-12),

  # Advanced -> Moderation probes
  moderation_probe_type                      = jaspNg::opt_enum(c("percentile", "meanSD"), default = "percentile"),
  moderation_probes                          = jaspNg::opt_list(
    default     = .default_percentile_probes(),
    item_schema = ModerationProbePercentileSchema
  ),
  moderation_probes_mean_sd                  = jaspNg::opt_list(
    default     = .default_sd_probes(),
    item_schema = ModerationProbeSDSchema,
    alias       = "moderationProbesMeanSD"
  )
)
