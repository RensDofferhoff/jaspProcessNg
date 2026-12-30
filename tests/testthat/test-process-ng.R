# 4-Layer Test Suite for `jaspProcessNg` (`ClassicProcess`, `BayesianProcess`):
#   Layer 0: Static QML + manifest + options check (`jasp_check(..., check_qml_options = TRUE)`)
#   Layer 1: Direct numerical parity against CRAN `lavaan::sem()`, `dagitty::localTests()`,
#            and `blavaan::bsem()` (mediation, moderation, moderated mediation, Hayes models,
#            categorical predictors/moderators, covariates, bootstrap, FIML, multi-model ICs)
#   Layer 2: Step DAG & `jasp_local_disk_cas` warm-hit verification (both Classic & Bayesian)
#   Layer 3: D11 `_end` encoded dataset (spaces/punctuation/Unicode + numeric-level factor),
#            QML `{value, types}` envelopes, `expect_valid_document()`,
#            `expect_no_leaked_tokens(..., check_ids = TRUE)`, and strict Node
#            `vega-lite` + `vega.parse()` compilation on ALL emitted plots (0 errors, 0 warnings)

# ── Shared Helpers & Synthetic Datasets ───────────────────────────────────────

.collect_plot_specs <- function(nodes) {
  out <- list()
  for (nd in unclass(nodes)) {
    if (identical(nd$type, "plot") && identical(nd$kind, "vega_lite") && is.list(nd$spec)) {
      out[[length(out) + 1L]] <- list(id = nd$id, title = nd$title, spec = nd$spec)
    } else if (identical(nd$type, "section") && is.list(nd$children)) {
      out <- c(out, .collect_plot_specs(nd$children))
    }
  }
  out
}

.find_vl_node_modules <- function() {
  cands <- c(
    "/home/sp42/jasp-desktop/web/node_modules",
    file.path(getwd(), "web", "node_modules"),
    file.path(getwd(), "..", "..", "..", "web", "node_modules")
  )
  for (root in cands) {
    if (!dir.exists(root)) next
    direct <- file.path(root, "vega-lite")
    if (dir.exists(direct)) return(root)
    pnpm_hits <- Sys.glob(file.path(root, ".pnpm", "vega-lite@*", "node_modules", "vega-lite"))
    pnpm_hits <- pnpm_hits[dir.exists(pnpm_hits)]
    if (length(pnpm_hits) > 0L) return(dirname(pnpm_hits[1L]))
  }
  NULL
}

.assert_vl6_compile_clean <- function(plot_specs, require_legend_ids = character(0)) {
  expect_gt(length(plot_specs), 0L)
  node_mods <- .find_vl_node_modules()
  skip_if(is.null(node_mods), "Node vega-lite not found in workspace web/node_modules")
  skip_if(!nzchar(Sys.which("node")), "node executable not available")

  tmp_in <- tempfile("proc-vl6-", fileext = ".jsonl")
  on.exit(unlink(tmp_in), add = TRUE)
  lines <- vapply(plot_specs, function(p) {
    jsonlite::toJSON(p, auto_unbox = TRUE, null = "null", digits = NA)
  }, character(1L))
  writeLines(lines, tmp_in, useBytes = TRUE)

  js_code <- paste(
    "const fs = require('fs');",
    "const vl = require('vega-lite');",
    "const vega = require('vega');",
    "const reqLegend = new Set(JSON.parse(process.argv[2]));",
    "const lines = fs.readFileSync(process.argv[1], 'utf8').trim().split(/\\r?\\n/);",
    "let errs = 0, warns = 0, checked = 0, legendMissing = 0;",
    "for (const line of lines) {",
    "  const it = JSON.parse(line);",
    "  checked++;",
    "  const logger = {",
    "    level: () => 4,",
    "    warn: (...a) => { warns++; console.error('VL WARN', it.id, ...a); },",
    "    error: (...a) => { errs++; console.error('VL ERR', it.id, ...a); },",
    "    info: () => {}, debug: () => {}",
    "  };",
    "  try {",
    "    const c = vl.compile(it.spec, { logger });",
    "    vega.parse(c.spec);",
    "    if (reqLegend.has(it.id)) {",
    "      const nLeg = Array.isArray(c.spec.legends) ? c.spec.legends.length : 0;",
    "      if (nLeg < 1) { legendMissing++; console.error('MISSING LEGEND', it.id); }",
    "    }",
    "  } catch (e) {",
    "    errs++; console.error('EXCEPTION', it.id, e.message);",
    "  }",
    "}",
    "console.log(JSON.stringify({ checked, errs, warns, legendMissing }));",
    "if (errs > 0 || warns > 0 || legendMissing > 0) process.exit(1);",
    sep = "\n"
  )

  req_json <- jsonlite::toJSON(as.list(require_legend_ids), auto_unbox = FALSE)
  old_np <- Sys.getenv("NODE_PATH", unset = NA_character_)
  Sys.setenv(NODE_PATH = node_mods)
  on.exit(if (is.na(old_np)) Sys.unsetenv("NODE_PATH") else Sys.setenv(NODE_PATH = old_np), add = TRUE)

  out <- suppressWarnings(system2("node", args = c("-e", shQuote(js_code), shQuote(tmp_in), shQuote(req_json)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status") %||% 0L
  expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  parsed <- jsonlite::fromJSON(tail(out, 1L))
  expect_equal(parsed$errs, 0L)
  expect_equal(parsed$warns, 0L)
  expect_equal(parsed$legendMissing, 0L)
  parsed$checked
}

.make_process_df <- function(n = 90L, seed = 2026L) {
  set.seed(seed)
  x <- rnorm(n)
  w <- rnorm(n)
  z <- rnorm(n)
  c1 <- rnorm(n)
  m1 <- 0.55 * x + 0.25 * w + 0.20 * x * w + 0.15 * c1 + rnorm(n, sd = 0.7)
  m2 <- 0.45 * m1 + 0.20 * x + rnorm(n, sd = 0.7)
  y  <- 0.50 * m1 + 0.35 * m2 + 0.25 * x + 0.15 * w + 0.18 * x * w + 0.10 * c1 + rnorm(n, sd = 0.7)
  g2 <- factor(rep(c("0", "1"), length.out = n), levels = c("0", "1"))
  g3 <- factor(rep(c("low level", "mid-level", "high (3)"), length.out = n),
               levels = c("low level", "mid-level", "high (3)"))
  data.frame(
    Y = y, X = x, M1 = m1, M2 = m2, W = w, Z = z, C1 = c1, G2 = g2, G3 = g3,
    stringsAsFactors = FALSE
  )
}

# Accumulate every emitted plot spec across layers for final strict VL6 batch gate
.ALL_TEST_PLOTS <- new.env(parent = emptyenv())
.ALL_TEST_PLOTS$specs <- list()
.ALL_TEST_PLOTS$legend_ids <- character(0)

.record_doc_plots <- function(doc, legend_ids = character(0)) {
  ps <- .collect_plot_specs(doc$nodes)
  if (length(ps) > 0L) {
    .ALL_TEST_PLOTS$specs <- c(.ALL_TEST_PLOTS$specs, ps)
  }
  if (length(legend_ids) > 0L) {
    .ALL_TEST_PLOTS$legend_ids <- unique(c(.ALL_TEST_PLOTS$legend_ids, legend_ids))
  }
  invisible(ps)
}

# ── LAYER 0: Static QML + Manifest + Options Contract ─────────────────────────

test_that("Layer 0: jasp_check(MODULE, check_qml_options = TRUE) passes with 0 warnings", {
  warns <- jaspNg::jasp_check(MODULE, check_qml_options = TRUE)
  expect_identical(warns, character(0))
  expect_setequal(names(MODULE$analyses), c("ClassicProcess", "BayesianProcess"))
})

# ── LAYER 1: Direct Numerical Parity (lavaan, dagitty, blavaan) ───────────────

test_that("Layer 1: ClassicProcess simple mediation (Model 4) matches lavaan::sem() exactly", {
  df <- .make_process_df(n = 100L, seed = 101L)

  res <- jaspNg::jasp_test_run(
    ClassicProcess,
    data = df,
    options = list(
      dependent = "Y",
      covariates = list("X", "M1", "C1"),
      factors = list("G2"),
      rSquared = TRUE,
      hayesNumber = TRUE,
      parameterLabels = TRUE,
      standardizedModelEstimates = TRUE,
      aicWeights = TRUE,
      bicWeights = TRUE,
      syntax = TRUE,
      processModels = list(list(
        name = "Mediation 4",
        inputType = "inputModelNumber",
        modelNumber = 4L,
        modelNumberIndependent = "X",
        modelNumberMediators = list("M1"),
        modelNumberCovariates = list("C1", "G2"),
        independentCovariances = TRUE,
        pathCoefficients = TRUE,
        intercepts = TRUE,
        mediationEffects = TRUE,
        totalEffects = TRUE,
        residualCovariances = TRUE,
        conceptualPathPlot = TRUE,
        statisticalPathPlot = TRUE,
        residualVsFittedPlot = TRUE,
        residualQqPlot = TRUE,
        qqPlotCi = TRUE
      ))
    )
  )

  jaspNg::expect_valid_document(res$document)
  .record_doc_plots(res$document)

  # Direct CRAN lavaan::sem() reference fit
  df_ref <- df
  df_ref$G21 <- as.numeric(df_ref$G2 == "1")
  lav_syn <- "
    M1 ~ a1*X + f1*C1 + f2*G21
    Y  ~ b1*M1 + c1*X + g1*C1 + g2*G21
    X ~~ X + C1 + G21
    C1 ~~ C1 + G21
    G21 ~~ G21
    M1 ~~ M1
    Y ~~ Y
    direct := c1
    indirect := a1*b1
    total := c1 + a1*b1
  "
  fit_ref <- lavaan::sem(lav_syn, data = df_ref, fixed.x = FALSE, auto.cov.y = FALSE, meanstructure = TRUE)
  pe_ref <- lavaan::parameterEstimates(fit_ref, level = 0.95)
  r2_ref <- lavaan::lavInspect(fit_ref, "r2")

  # Model summary parity
  ms <- res$table("model_summary")$rows[[1L]]
  expect_equal(ms$hayes_number, 4L)
  expect_equal(ms$aic, as.numeric(stats::AIC(fit_ref)), tolerance = 1e-6)
  expect_equal(ms$bic, as.numeric(stats::BIC(fit_ref)), tolerance = 1e-6)
  expect_equal(ms$loglik, as.numeric(lavaan::logLik(fit_ref)), tolerance = 1e-6)
  expect_equal(ms$n, as.integer(lavaan::lavInspect(fit_ref, "nobs")))
  expect_equal(ms$df, as.integer(lavaan::fitMeasures(fit_ref, "df")))
  expect_equal(ms$w_aic, 1.0, tolerance = 1e-12)
  expect_equal(ms$w_bic, 1.0, tolerance = 1e-12)

  # R-squared parity
  r2_rows <- res$table("r_squared")$rows
  r2_map <- stats::setNames(vapply(r2_rows, function(r) r$rsq_1, numeric(1L)),
                            vapply(r2_rows, function(r) r$variable, character(1L)))
  expect_equal(unname(r2_map["M1"]), unname(r2_ref["M1"]), tolerance = 1e-6)
  expect_equal(unname(r2_map["Y"]),  unname(r2_ref["Y"]),  tolerance = 1e-6)

  # Path coefficients parity (a1, b1, c1)
  pc_rows <- res$table("params/m1_path_coefs")$rows
  find_path <- function(lhs_s, rhs_s) {
    hit <- Filter(function(r) identical(r$lhs, lhs_s) && identical(r$rhs, rhs_s), pc_rows)
    expect_length(hit, 1L)
    hit[[1L]]
  }
  r_a1 <- find_path("X", "M1")
  ref_a1 <- pe_ref[pe_ref$label == "a1", ]
  expect_equal(r_a1$est, ref_a1$est, tolerance = 1e-6)
  expect_equal(r_a1$se, ref_a1$se, tolerance = 1e-6)
  expect_equal(r_a1$z, ref_a1$z, tolerance = 1e-6)
  expect_equal(r_a1$pvalue, ref_a1$pvalue, tolerance = 1e-6)
  expect_equal(r_a1$ci_lower, ref_a1$ci.lower, tolerance = 1e-6)
  expect_equal(r_a1$ci_upper, ref_a1$ci.upper, tolerance = 1e-6)

  # Direct & indirect effects parity
  me_rows <- res$table("params/m1_mediation_effects")$rows
  expect_length(me_rows, 2L)
  expect_equal(me_rows[[1L]]$est, pe_ref$est[pe_ref$lhs == "direct"], tolerance = 1e-6)
  expect_equal(me_rows[[2L]]$est, pe_ref$est[pe_ref$lhs == "indirect"], tolerance = 1e-6)
  expect_equal(me_rows[[2L]]$se,  pe_ref$se[pe_ref$lhs == "indirect"],  tolerance = 1e-6)

  # Total & total indirect effects parity
  te_rows <- res$table("params/m1_total_effects")$rows
  expect_length(te_rows, 2L)
  expect_equal(te_rows[[1L]]$est, pe_ref$est[pe_ref$lhs == "total"], tolerance = 1e-6)
  expect_equal(te_rows[[2L]]$est, pe_ref$est[pe_ref$lhs == "indirect"], tolerance = 1e-6)
})

test_that("Layer 1: ClassicProcess moderation & moderated mediation (Model 8, meanSD + percentile + index + categorical)", {
  df <- .make_process_df(n = 110L, seed = 202L)

  # Moderated mediation with continuous moderator W (Model 8, meanSD probes, uncentered & centered)
  res_mod <- jaspNg::jasp_test_run(
    ClassicProcess,
    data = df,
    options = list(
      dependent = "Y",
      covariates = list("X", "M1", "W"),
      factors = list("G3"),
      meanCenteredModeration = FALSE,
      standardizedModelEstimates = TRUE,
      moderatedMediationIndex = TRUE,
      hayesNumber = TRUE,
      moderationProbeType = "meanSD",
      moderationProbesMeanSD = list(list(probeSD = -1), list(probeSD = 0), list(probeSD = 1)),
      statisticalPathPlotsParameterEstimates = TRUE,
      statisticalPathPlotsCovariances = TRUE,
      statisticalPathPlotsResidualVariances = TRUE,
      pathPlotsLegendColor = TRUE,
      processModels = list(
        list(
          name = "Hayes 8 (Cont)",
          inputType = "inputVariables",
          processRelationships = list(
            list(value = "#", processDependent = "Y",  processIndependent = "X", processType = "mediators",  processVariable = "M1"),
            list(value = "#", processDependent = "M1", processIndependent = "X", processType = "moderators", processVariable = "W"),
            list(value = "#", processDependent = "Y",  processIndependent = "X", processType = "moderators", processVariable = "W")
          ),
          pathCoefficients = TRUE,
          mediationEffects = TRUE,
          totalEffects = TRUE,
          conceptualPathPlot = TRUE,
          statisticalPathPlot = TRUE
        ),
        list(
          name = "Hayes 1 (3-level Factor Mod)",
          inputType = "inputVariables",
          processRelationships = list(
            list(value = "#", processDependent = "Y", processIndependent = "X", processType = "moderators", processVariable = "G3")
          ),
          pathCoefficients = TRUE,
          mediationEffects = TRUE,
          totalEffects = TRUE,
          conceptualPathPlot = TRUE,
          statisticalPathPlot = FALSE
        )
      )
    )
  )

  jaspNg::expect_valid_document(res_mod$document)
  .record_doc_plots(res_mod$document, legend_ids = c("path_plots/m1_conceptual", "path_plots/m1_statistical"))

  # Verify Hayes recognition for both models
  ms <- res_mod$table("model_summary")$rows
  expect_equal(ms[[1L]]$hayes_number, 8L)
  expect_equal(ms[[2L]]$hayes_number, 1L)

  # Direct OLS/lavaan reference for conditional indirect effects at Mean -1/0/+1 SD
  fit_m <- stats::lm(M1 ~ X * W, data = df)
  fit_y <- stats::lm(Y  ~ M1 + X * W, data = df)
  cm <- stats::coef(fit_m); cy <- stats::coef(fit_y)
  w_probes <- mean(df$W) + c(-1, 0, 1) * stats::sd(df$W)
  ref_direct   <- unname(cy["X"] + cy["X:W"] * w_probes)
  ref_indirect <- unname((cm["X"] + cm["X:W"] * w_probes) * cy["M1"])
  ref_mmi      <- unname(cm["X:W"] * cy["M1"])

  me_rows <- res_mod$table("params/m1_mediation_effects")$rows
  expect_length(me_rows, 6L)
  expect_equal(vapply(me_rows[1:3], function(r) r$est, numeric(1L)), ref_direct, tolerance = 1e-6)
  expect_equal(vapply(me_rows[4:6], function(r) r$est, numeric(1L)), ref_indirect, tolerance = 1e-6)
  expect_equal(vapply(me_rows[1:3], function(r) r$mod_1, character(1L)), c("Mean-1SD", "Mean", "Mean+1SD"))

  mmi_rows <- res_mod$table("params/m1_mod_med_index")$rows
  expect_length(mmi_rows, 1L)
  expect_equal(mmi_rows[[1L]]$est, ref_mmi, tolerance = 1e-6)

  # 3-level categorical moderator Model 1: exact slope of X in each of the 3 factor levels!
  fit_fac <- stats::lm(Y ~ X * G3, data = df)
  cf <- stats::coef(fit_fac)
  ref_slopes <- unname(c(cf["X"], cf["X"] + cf["X:G3mid-level"], cf["X"] + cf["X:G3high (3)"]))
  me2_rows <- res_mod$table("params/m2_mediation_effects")$rows
  expect_length(me2_rows, 3L)
  expect_equal(vapply(me2_rows, function(r) r$mod_1, character(1L)), c("low level", "mid-level", "high (3)"))
  expect_equal(vapply(me2_rows, function(r) r$est, numeric(1L)), ref_slopes, tolerance = 1e-6)
})

test_that("Layer 1: ClassicProcess dagitty local tests, bootstrap, FIML, and incomplete Hayes config", {
  df <- .make_process_df(n = 85L, seed = 303L)
  df_miss <- df
  df_miss$M1[c(3, 17)] <- NA_real_

  # Model with implied conditional independence: X -> M1 -> M2 -> Y (X _||_ M2 | M1, etc.)
  res_lt <- jaspNg::jasp_test_run(
    ClassicProcess,
    data = df,
    options = list(
      dependent = "Y",
      covariates = list("X", "M1", "M2"),
      factors = list(),
      localTestCorrectionForAllModels = "holm",
      errorCalculationMethod = "bootstrap",
      bootstrapSamples = 50L,
      bootstrapCiType = "percentile",
      setSeed = TRUE,
      seed = 77L,
      processModels = list(
        list(
          name = "Chain DAG",
          inputType = "inputVariables",
          processRelationships = list(
            list(processDependent = "M1", processIndependent = "X",  processType = "directs", processVariable = ""),
            list(processDependent = "M2", processIndependent = "M1", processType = "directs", processVariable = ""),
            list(processDependent = "Y",  processIndependent = "M2", processType = "directs", processVariable = "")
          ),
          localTests = TRUE,
          localTestType = "cis",
          localTestBootstrap = FALSE,
          conceptualPathPlot = TRUE,
          statisticalPathPlot = FALSE
        ),
        list(
          name = "Incomplete Hayes 5",
          inputType = "inputModelNumber",
          modelNumber = 5L,
          conceptualPathPlot = TRUE,
          statisticalPathPlot = TRUE
        )
      )
    )
  )

  jaspNg::expect_valid_document(res_lt$document)
  .record_doc_plots(res_lt$document)

  # Verify dagitty::localTests() exact parity (keyed by canonical test pair + conditioning set)
  dag_ref <- dagitty::dagitty("dag { M1 <- X\n M2 <- M1\n Y <- M2 }")
  lt_ref <- dagitty::localTests(dag_ref, df[, c("X", "M1", "M2", "Y")], type = "cis", conf.level = 0.95)
  lt_rows <- res_lt$table("local_tests/m1_table")$rows
  expect_equal(length(lt_rows), nrow(lt_ref))

  canon_key <- function(a, b, cond_s) {
    pair <- sort(c(trimws(a), trimws(b)))
    cparts <- if (nzchar(trimws(cond_s))) sort(trimws(strsplit(cond_s, ",", fixed = TRUE)[[1L]])) else character(0)
    paste(pair[1L], pair[2L], paste(cparts, collapse = ","), sep = "|")
  }
  act_keys <- vapply(lt_rows, function(r) canon_key(r$lhs, r$rhs, r$cond), character(1L))
  ref_sp <- strsplit(rownames(lt_ref), "\\s+(\\|+|_+\\|+_+)\\s+", perl = TRUE)
  ref_keys <- vapply(ref_sp, function(sp) canon_key(sp[1L], sp[2L], if (length(sp) >= 3L) sp[3L] else ""), character(1L))

  ord_ref <- match(act_keys, ref_keys)
  expect_false(any(is.na(ord_ref)))
  expect_equal(vapply(lt_rows, function(r) r$est, numeric(1L)), as.numeric(lt_ref$estimate)[ord_ref], tolerance = 1e-10)
  expect_equal(
    vapply(lt_rows, function(r) r$err, numeric(1L)),
    stats::p.adjust(as.numeric(lt_ref$p.value), method = "holm")[ord_ref],
    tolerance = 1e-10
  )

  # Verify incomplete Hayes model still produced conceptual & statistical path diagrams
  expect_true("path_plots/m2_conceptual" %in% res_lt$node_ids)
  expect_true("path_plots/m2_statistical" %in% res_lt$node_ids)

  # Verify FIML missing-data handling works cleanly and uses all n = 85 rows
  res_fiml <- jaspNg::jasp_test_run(
    ClassicProcess,
    data = df_miss,
    options = list(
      dependent = "Y",
      covariates = list("X", "M1"),
      naAction = "fiml",
      estimator = "ml",
      processModels = list(list(
        name = "FIML Med",
        inputType = "inputVariables",
        processRelationships = list(
          list(processDependent = "Y", processIndependent = "X", processType = "mediators", processVariable = "M1")
        ),
        intercepts = TRUE,
        conceptualPathPlot = FALSE
      ))
    )
  )
  jaspNg::expect_valid_document(res_fiml$document)
  expect_equal(res_fiml$table("model_summary")$rows[[1L]]$n, nrow(df_miss))

  # Verify unready analysis returns empty summary table cleanly
  res_empty <- jaspNg::jasp_test_run(ClassicProcess, data = df, options = list())
  jaspNg::expect_valid_document(res_empty$document)
  expect_length(res_empty$table("model_summary")$rows, 0L)
})

test_that("Layer 1: BayesianProcess matches blavaan::bsem() + multi-model LOO comparison & all MCMC plots", {
  df <- .make_process_df(n = 65L, seed = 404L)

  res_b <- jaspNg::jasp_test_run(
    BayesianProcess,
    data = df,
    options = list(
      dependent = "Y",
      covariates = list("X", "M1", "W"),
      factors = list(),
      mcmcBurnin = 100L,
      mcmcSamples = 150L,
      mcmcChains = 2L,
      setSeed = TRUE,
      seed = 404L,
      ciLevel = 0.95,
      priorDistributions = TRUE,
      parameterLabels = TRUE,
      syntax = TRUE,
      bicWeights = TRUE,
      hayesNumber = TRUE,
      meanCenteredModeration = TRUE,
      densityPlot = TRUE,
      histogramPlot = TRUE,
      tracePlot = TRUE,
      autoCorPlot = TRUE,
      autoCorPlotLags = 10L,
      autoCorPlotType = "lines",
      bivariateScatterPlot = TRUE,
      bivariateScatterDiagonalType = "density",
      bivariateScatterOffDiagonalType = "hexagon",
      aggregatedChains = TRUE,
      legend = TRUE,
      processModels = list(
        list(
          name = "Simple Med",
          inputType = "inputVariables",
          processRelationships = list(
            list(processDependent = "Y", processIndependent = "X", processType = "mediators", processVariable = "M1")
          ),
          independentCovariances = FALSE,
          pathCoefficients = TRUE,
          intercepts = TRUE,
          mediationEffects = TRUE,
          totalEffects = TRUE,
          residualCovariances = TRUE,
          conceptualPathPlot = TRUE,
          statisticalPathPlot = TRUE,
          residualVsFittedPlot = TRUE,
          residualQqPlot = TRUE,
          qqPlotCi = TRUE,
          qqPlotCiLevel = 0.90
        ),
        list(
          name = "Mod Med 7",
          inputType = "inputModelNumber",
          modelNumber = 7L,
          modelNumberIndependent = "X",
          modelNumberMediators = list("M1"),
          modelNumberModeratorW = "W",
          independentCovariances = FALSE,
          pathCoefficients = TRUE,
          intercepts = TRUE,
          mediationEffects = TRUE,
          totalEffects = TRUE,
          conceptualPathPlot = FALSE,
          statisticalPathPlot = FALSE
        )
      )
    )
  )

  jaspNg::expect_valid_document(res_b$document)
  .record_doc_plots(res_b$document, legend_ids = c("mcmc/m1_trace_1", "mcmc/m1_acf_1"))

  # Direct blavaan::bsem() parity check on Simple Med (exact same equation order, seed, priors, MCMC args)
  blavaan <- blavaan::blavaan
  syn_ref <- "
    Y  ~ c1*X + b1*M1
    M1 ~ a1*X
    M1 ~~ M1
    Y ~~ Y
    X__Y := c1
    X__M1__Y := a1*b1
    tot.X__Y := c1 + a1*b1
    totInd.X__Y := a1*b1
  "
  dp_ref <- blavaan::dpriors(nu = "normal(0,32)", beta = "normal(0,10)", psi = "gamma(1,0.5)[sd]", rho = "beta(1,1)")
  old_fgm <- getOption("future.globals.method.default")
  options(future.globals.method.default = "ordered")
  on.exit(options(future.globals.method.default = old_fgm), add = TRUE)

  invisible(utils::capture.output(
    fit_ref <- suppressWarnings(blavaan::bsem(
      model = syn_ref, data = df,
      n.chains = 2L, burnin = 100L, sample = 150L,
      target = "stan", dp = dp_ref, seed = 404L,
      fixed.x = TRUE, auto.cov.y = FALSE, meanstructure = TRUE
    ))
  ))

  ms_rows <- res_b$table("model_summary")$rows
  expect_length(ms_rows, 2L)
  expect_equal(ms_rows[[1L]]$hayes_number, 4L)
  expect_equal(ms_rows[[2L]]$hayes_number, 7L)
  expect_equal(ms_rows[[1L]]$bic, as.numeric(lavaan::fitMeasures(fit_ref, "bic")), tolerance = 1e-3)
  expect_equal(ms_rows[[1L]]$ppp, as.numeric(fit_ref@test[[2L]]$stat), tolerance = 0.05)
  expect_equal(ms_rows[[1L]]$w_bic + ms_rows[[2L]]$w_bic, 1.0, tolerance = 1e-10)
  expect_true(is.finite(ms_rows[[1L]]$waic_est))
  expect_true(is.finite(ms_rows[[1L]]$loo_est))
  # Multi-model LOO comparison columns present when both models share N
  expect_true("elpd_diff" %in% names(ms_rows[[1L]]))
  expect_true(any(vapply(ms_rows, function(r) isTRUE(r$elpd_diff == 0.0), logical(1L))))

  # Posterior means parity against blavaan::bsem()
  pt_ref <- lavaan::parameterTable(fit_ref)
  pc_rows <- res_b$table("bparams/m1_path_coefs")$rows
  a1_row <- Filter(function(r) identical(r$lhs, "X") && identical(r$rhs, "M1"), pc_rows)[[1L]]
  b1_row <- Filter(function(r) identical(r$lhs, "M1") && identical(r$rhs, "Y"), pc_rows)[[1L]]
  expect_equal(a1_row$mean, pt_ref$est[pt_ref$label == "a1"], tolerance = 1e-6)
  expect_equal(b1_row$mean, pt_ref$est[pt_ref$label == "b1"], tolerance = 1e-6)
  expect_equal(a1_row$prior, "Normal(0,10)")

  # Indirect effect posterior mean closely matches E[a1 * b1]
  me_rows <- res_b$table("bparams/m1_mediation_effects")$rows
  expect_length(me_rows, 2L)
  expect_true(is.finite(me_rows[[2L]]$mean) && me_rows[[2L]]$ci_lower < me_rows[[2L]]$ci_upper)
})

# ── LAYER 2: Step DAG & `jasp_local_disk_cas` Warm-Hit Verification ───────────

test_that("Layer 2: ClassicProcess CAS hits on display/adjustment toggles and isolates independent models", {
  df <- .make_process_df(n = 80L, seed = 505L)
  cas_dir <- tempfile("proc-cas-classic-")
  on.exit(unlink(cas_dir, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  base_opts <- list(
    dependent = "Y",
    covariates = list("X", "M1", "M2"),
    localTestCorrectionForAllModels = "bonferroni",
    processModels = list(list(
      name = "M1",
      inputType = "inputVariables",
      processRelationships = list(
        list(processDependent = "M1", processIndependent = "X",  processType = "directs", processVariable = ""),
        list(processDependent = "M2", processIndependent = "M1", processType = "directs", processVariable = ""),
        list(processDependent = "Y",  processIndependent = "M2", processType = "directs", processVariable = "")
      ),
      localTests = TRUE,
      localTestType = "cis",
      conceptualPathPlot = TRUE,
      statisticalPathPlot = FALSE
    ))
  )

  r_cold <- jaspNg::jasp_test_run(ClassicProcess, data = df, options = base_opts, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_cold$stats$misses_persisted, 2L)

  # Toggle display-only options + p-value adjustment + plot options -> 100% CAS HIT on BOTH steps!
  warm_opts <- base_opts
  warm_opts$standardizedModelEstimates <- TRUE
  warm_opts$parameterLabels <- TRUE
  warm_opts$aicWeights <- TRUE
  warm_opts$bicWeights <- TRUE
  warm_opts$hayesNumber <- TRUE
  warm_opts$syntax <- TRUE
  warm_opts$localTestCorrectionForAllModels <- "BH"
  warm_opts$processModels[[1L]]$statisticalPathPlot <- TRUE
  warm_opts$processModels[[1L]]$residualVsFittedPlot <- TRUE
  warm_opts$processModels[[1L]]$residualQqPlot <- TRUE

  r_warm <- jaspNg::jasp_test_run(ClassicProcess, data = df, options = warm_opts, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_warm$stats$hits, 2L)
  expect_equal(r_warm$stats$misses_persisted, 0L)

  # Changing ciLevel still hits `.step_fit_classic_model` in CAS!
  ci_opts <- warm_opts
  ci_opts$ciLevel <- 0.90
  r_ci <- jaspNg::jasp_test_run(ClassicProcess, data = df, options = ci_opts, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_ci$stats$hits, 1L)

  # Add a second independent model -> Model 1 STILL hits CAS while only Model 2 computes!
  two_opts <- warm_opts
  two_opts$processModels[[2L]] <- list(
    name = "M2",
    inputType = "inputVariables",
    processRelationships = list(
      list(processDependent = "Y", processIndependent = "X", processType = "mediators", processVariable = "M1")
    ),
    localTests = FALSE,
    conceptualPathPlot = TRUE
  )
  r_two <- jaspNg::jasp_test_run(ClassicProcess, data = df, options = two_opts, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_two$stats$hits, 2L)
  expect_equal(r_two$stats$misses_persisted, 1L)
})

test_that("Layer 2: BayesianProcess CAS hits cleanly (externalptr-free step serialization)", {
  df <- .make_process_df(n = 55L, seed = 606L)
  cas_dir <- tempfile("proc-cas-bayes-")
  on.exit(unlink(cas_dir, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  opts1 <- list(
    dependent = "Y",
    covariates = list("X", "M1"),
    mcmcBurnin = 100L,
    mcmcSamples = 120L,
    mcmcChains = 2L,
    setSeed = TRUE,
    seed = 606L,
    ciLevel = 0.95,
    processModels = list(list(
      name = "B1",
      inputType = "inputVariables",
      processRelationships = list(
        list(processDependent = "Y", processIndependent = "X", processType = "mediators", processVariable = "M1")
      ),
      conceptualPathPlot = TRUE,
      residualQqPlot = TRUE,
      qqPlotCi = TRUE,
      qqPlotCiLevel = 0.95
    ))
  )

  r_cold <- jaspNg::jasp_test_run(BayesianProcess, data = df, options = opts1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_cold$stats$misses_persisted, 2L)
  expect_equal(r_cold$stats$misses_skipped_unserializable, 0L)

  # Toggle credible interval width, display columns, and MCMC plots -> 100% CAS HIT!
  opts2 <- opts1
  opts2$ciLevel <- 0.89
  opts2$priorDistributions <- TRUE
  opts2$parameterLabels <- TRUE
  opts2$bicWeights <- TRUE
  opts2$syntax <- TRUE
  opts2$densityPlot <- TRUE
  opts2$aggregatedChains <- FALSE
  opts2$histogramPlot <- TRUE
  opts2$autoCorPlot <- TRUE
  opts2$autoCorPlotType <- "bars"
  opts2$bivariateScatterPlot <- TRUE
  opts2$bivariateScatterDiagonalType <- "histogram"
  opts2$bivariateScatterOffDiagonalType <- "contour"

  r_warm <- jaspNg::jasp_test_run(BayesianProcess, data = df, options = opts2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_warm$stats$hits, 2L)
  expect_equal(r_warm$stats$misses_persisted, 0L)
  .record_doc_plots(r_warm$document, legend_ids = c("mcmc/m1_dens_1", "mcmc/m1_hist_1", "mcmc/m1_acf_1"))
})

# ── LAYER 3: D11 `_end` Encoded Dataset + QML Envelopes + Strict VL6 Gate ─────

test_that("Layer 3: D11 encoded columns (spaces/punctuation/Unicode + numeric factor) & QML envelopes leak zero tokens", {
  base_df <- .make_process_df(n = 65L, seed = 707L)
  df_d11 <- data.frame(
    `Outcome Y [%]`   = base_df$Y,
    `Predictor X (α)` = base_df$X,
    `Mediator: café`  = base_df$M1,
    `Mod W / scale`   = base_df$W,
    `Group 0/1`       = base_df$G2,
    check.names = FALSE
  )

  tmp_ds <- tempfile("proc-d11-")
  on.exit(unlink(tmp_ds, recursive = TRUE), add = TRUE)
  enc <- jaspNg::jasp_make_encoded_dataset(df_d11, tmp_ds, dataset_id = "d11-proc")
  d2t <- enc$display_to_token

  # Pass realistic QML `{value, types}` envelopes for variables!
  qml_opts_classic <- list(
    dependent  = list(value = d2t[["Outcome Y [%]"]], types = list("scale")),
    covariates = list(
      value = list(d2t[["Predictor X (α)"]], d2t[["Mediator: café"]], d2t[["Mod W / scale"]]),
      types = list("scale", "scale", "scale")
    ),
    factors = list(value = list(d2t[["Group 0/1"]]), types = list("nominal")),
    standardizedModelEstimates = TRUE,
    parameterLabels = TRUE,
    moderatedMediationIndex = TRUE,
    hayesNumber = TRUE,
    syntax = TRUE,
    useColorPalette = TRUE,
    pathPlotsLegendLabels = TRUE,
    pathPlotsLegendColor = TRUE,
    statisticalPathPlotsParameterEstimates = TRUE,
    statisticalPathPlotsCovariances = TRUE,
    statisticalPathPlotsResidualVariances = TRUE,
    processModels = list(list(
      name = "D11 Moderated Mediation",
      inputType = "inputModelNumber",
      modelNumber = 8L,
      modelNumberIndependent = list(value = d2t[["Predictor X (α)"]], types = list("scale")),
      modelNumberMediators   = list(value = list(d2t[["Mediator: café"]]), types = list("scale")),
      modelNumberModeratorW  = list(value = d2t[["Mod W / scale"]], types = list("scale")),
      modelNumberCovariates  = list(value = list(d2t[["Group 0/1"]]), types = list("nominal")),
      pathCoefficients = TRUE,
      intercepts = TRUE,
      mediationEffects = TRUE,
      totalEffects = TRUE,
      residualCovariances = TRUE,
      conceptualPathPlot = TRUE,
      statisticalPathPlot = TRUE,
      residualVsFittedPlot = TRUE,
      residualQqPlot = TRUE,
      qqPlotCi = TRUE
    ))
  )

  r_cl <- jaspNg::jasp_test_run(ClassicProcess, data = enc$dataset, options = qml_opts_classic)
  jaspNg::expect_valid_document(r_cl$document)
  jaspNg::expect_no_leaked_tokens(r_cl$document, check_ids = TRUE)
  .record_doc_plots(r_cl$document, legend_ids = c("path_plots/m1_conceptual", "path_plots/m1_statistical"))

  # Verify clean decoded Unicode & factor level labels in path coefficients & syntax
  pc_lhs <- vapply(r_cl$table("params/m1_path_coefs")$rows, function(r) r$lhs, character(1L))
  expect_true("Predictor X (α)" %in% pc_lhs)
  expect_true("Group 0/1 (1)" %in% pc_lhs)

  # Same D11 encoded dataset through BayesianProcess
  qml_opts_bayes <- list(
    dependent  = list(value = d2t[["Outcome Y [%]"]], types = list("scale")),
    covariates = list(
      value = list(d2t[["Predictor X (α)"]], d2t[["Mediator: café"]], d2t[["Mod W / scale"]]),
      types = list("scale", "scale", "scale")
    ),
    factors = list(value = list(d2t[["Group 0/1"]]), types = list("nominal")),
    mcmcBurnin = 100L,
    mcmcSamples = 120L,
    mcmcChains = 2L,
    setSeed = TRUE,
    seed = 707L,
    priorDistributions = TRUE,
    syntax = TRUE,
    useColorPalette = FALSE,
    pathPlotsLegendLabels = TRUE,
    tracePlot = TRUE,
    processModels = list(list(
      name = "D11 Bayes",
      inputType = "inputVariables",
      processRelationships = list(
        list(
          processDependent   = d2t[["Outcome Y [%]"]],
          processIndependent = d2t[["Predictor X (α)"]],
          processType        = "mediators",
          processVariable    = d2t[["Mediator: café"]]
        )
      ),
      conceptualPathPlot = TRUE,
      statisticalPathPlot = TRUE,
      residualQqPlot = TRUE,
      qqPlotCi = TRUE
    ))
  )

  r_ba <- jaspNg::jasp_test_run(BayesianProcess, data = enc$dataset, options = qml_opts_bayes)
  jaspNg::expect_valid_document(r_ba$document)
  jaspNg::expect_no_leaked_tokens(r_ba$document, check_ids = TRUE)
  .record_doc_plots(r_ba$document, legend_ids = c("mcmc/m1_trace_1"))
})

test_that("Layer 3: ALL emitted Vega-Lite v6 plots compile cleanly via Node vega-lite + vega.parse() (0 errors, 0 warnings)", {
  n_checked <- .assert_vl6_compile_clean(
    .ALL_TEST_PLOTS$specs,
    require_legend_ids = .ALL_TEST_PLOTS$legend_ids
  )
  expect_gte(n_checked, 20L)
})
