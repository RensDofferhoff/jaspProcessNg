# Classical Conditional Process Analysis (`ClassicProcess`) + shared table/summary
# helpers reused by `BayesianProcess`.

# ── Shared Warning Suppression & Formatting Helpers ───────────────────────────

.proc_suppress_known_warnings <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl(
        "Bulk Effective Samples Size|Tail Effective Samples Size|largest R-hat|p_waic|missing argument ml forces meanstructure|automatically set meanstructure|not all elements of|some estimated .* variances are negative|fixed\\.x|Pareto k|Effective Samples Size|divergent transitions|BFMI|treedepth|deprecated|lavaan->lav_options_set|lavaan->lav_data_full|Casewise|automatically switched|Extreme order statistics used as endpoints",
        msg,
        ignore.case = TRUE
      )) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

.proc_ic_weights <- function(ic_vals) {
  ic_num <- as.numeric(ic_vals)
  out <- rep(NA_real_, length(ic_num))
  ok <- is.finite(ic_num)
  if (!any(ok)) return(out)
  out[ok] <- as.numeric(jaspBayesNg::jb_compute_php_from_log_bfs(-0.5 * ic_num[ok]))
  out
}

.proc_format_rhs_label <- function(rhs) {
  rhs <- as.character(rhs)
  gsub("-", "\u2212", gsub("\\+", " \uFF0B ", gsub("\\*", " \u273B ", rhs)), fixed = TRUE)
}

.proc_models_share_data <- function(fits) {
  if (length(fits) <= 1L) return(TRUE)
  mv0 <- fits[[1L]]$modeled_vars
  ci0 <- fits[[1L]]$case_idx
  all(vapply(fits, function(f) identical(f$modeled_vars, mv0) && identical(f$case_idx, ci0), logical(1L)))
}

.proc_extract_probe_cfg <- function(opts) {
  probe_type <- as.character(opts$moderation_probe_type %||% "percentile")[1L]
  pcts <- vapply(opts$moderation_probes %||% list(), function(r) as.numeric(r$probe_percentile %||% 50), numeric(1L))
  if (length(pcts) == 0L) pcts <- c(16.0, 50.0, 84.0)
  sds <- vapply(opts$moderation_probes_mean_sd %||% list(), function(r) as.numeric(r$probe_sd %||% 0), numeric(1L))
  if (length(sds) == 0L) sds <- c(-1.0, 0.0, 1.0)
  list(probe_type = probe_type, percentiles = pcts, sds = sds)
}

.proc_parse_defined_lhs <- function(lhs_vec, safe_to_display, fac_meta) {
  # Parse defined-effect lhs strings like:
  #   "p1__p2__p3.p4__16"
  #   "tot.p1__p3.p4__Mean_minus_1SD"
  #   "totInd.p1__p3.p1__L2"
  #   "modMedIndex.p1__p2__p3.p4"
  lapply(as.character(lhs_vec), function(s) {
    chunks <- strsplit(s, "\\.", perl = TRUE)[[1L]]
    if (length(chunks) == 0L) {
      return(list(kind = "effect", path_safe = character(0), path_disp = character(0),
                  cond_map = character(0), has_factor = FALSE))
    }
    first <- chunks[1L]
    if (first %in% c("tot", "totInd", "modMedIndex")) {
      kind <- first
      path_chunk <- chunks[2L]
      cond_chunks <- if (length(chunks) > 2L) chunks[-(1:2)] else character(0)
    } else {
      kind <- "effect"
      path_chunk <- first
      cond_chunks <- if (length(chunks) > 1L) chunks[-1L] else character(0)
    }
    path_safe <- strsplit(path_chunk, "__", fixed = TRUE)[[1L]]
    path_disp <- proc_decode_safe_term(path_safe, safe_to_display, fac_meta, sep = ":")

    cond_map <- character(0)
    for (cc in cond_chunks) {
      sp <- strsplit(cc, "__", fixed = TRUE)[[1L]]
      mod_var <- sp[1L]
      if (length(sp) >= 2L) {
        cond_map[[mod_var]] <- .proc_clean_probe_display_label(sp[2L], fac_meta = fac_meta, mod_var = mod_var)
      } else {
        cond_map[[mod_var]] <- "X"
      }
    }
    has_fac <- any(path_safe %in% names(fac_meta$levels_by_fac)) ||
      any(path_safe %in% names(fac_meta$dummy_to_fac))
    list(
      kind       = kind,
      path_safe  = path_safe,
      path_disp  = path_disp,
      cond_map   = cond_map,
      has_factor = has_fac
    )
  })
}

.proc_compute_classic_residuals <- function(fitted_model, row_ids_all) {
  pt <- lavaan::parameterTable(fitted_model)
  dat <- lavaan::lavInspect(fitted_model, "data")
  if (!is.matrix(dat)) dat <- as.matrix(dat)
  case_idx <- lavaan::lavInspect(fitted_model, "case.idx")
  rids_fit <- if (!is.null(case_idx) && length(case_idx) == nrow(dat)) {
    row_ids_all[as.integer(case_idx)]
  } else {
    seq.int(0L, length.out = nrow(dat))
  }

  regs <- pt[pt$op == "~", , drop = FALSE]
  deps <- unique(regs$lhs)
  res_list <- stats::setNames(vector("list", length(deps)), deps)

  for (dep in deps) {
    reg <- regs[regs$lhs == dep, , drop = FALSE]
    preds <- dat[, reg$rhs, drop = FALSE]
    int_val <- pt$est[pt$lhs == dep & pt$op == "~1"]
    if (length(int_val) == 0L) {
      int_val <- mean(dat[, dep], na.rm = TRUE) - sum(reg$est * colMeans(preds, na.rm = TRUE))
    } else {
      int_val <- int_val[1L]
    }
    pred <- drop(int_val + preds %*% reg$est)
    resid <- dat[, dep] - pred
    res_var <- pt$est[pt$lhs == dep & pt$op == "~~" & pt$rhs == dep]
    res_sd <- if (length(res_var) > 0L && is.finite(res_var[1L]) && res_var[1L] > 0) sqrt(res_var[1L]) else NA_real_
    ok <- is.finite(pred) & is.finite(resid)
    res_list[[dep]] <- data.frame(
      predicted    = as.numeric(pred[ok]),
      residual     = as.numeric(resid[ok]),
      standardized = if (is.finite(res_sd)) as.numeric(resid[ok] / res_sd) else rep(NA_real_, sum(ok)),
      row_id       = as.integer(rids_fit[ok])
    )
  }
  res_list
}

# ── Cached Compute Steps (Loop Outside Steps!) ────────────────────────────────

.step_fit_classic_model <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(view, dep_tok, cov_toks, fac_toks, alias_map, safe_to_display,
           mod_spec, est_cfg, probe_cfg) {
    df_raw <- view$to_data_frame(include_row_id = TRUE)
    dep_safe <- unname(alias_map$to_safe[[dep_tok]])
    cov_safe <- unname(alias_map$to_safe[cov_toks])
    cov_safe <- cov_safe[!is.na(cov_safe)]
    fac_safe <- unname(alias_map$to_safe[fac_toks])
    fac_safe <- fac_safe[!is.na(fac_safe)]

    safe_prep <- proc_build_safe_frame(df_raw, alias_map, safe_to_display, cov_safe, fac_safe, dep_safe)
    df_safe <- safe_prep$df
    row_ids <- safe_prep$row_ids
    fac_meta <- safe_prep$fac_meta

    proc_validate_dataset_inputs(df_safe, dep_safe, cov_safe, fac_safe, safe_to_display, list(mod_spec))

    # Build model graph
    graph_raw <- tryCatch(
      proc_build_model_graph(mod_spec, dep_safe, safe_to_display),
      error = function(e) structure(conditionMessage(e), class = "proc_model_error")
    )
    if (inherits(graph_raw, "proc_model_error")) {
      return(list(ok = FALSE, do_fit = FALSE, error = as.character(graph_raw)))
    }

    hayes_num <- proc_recognize_model_number(graph_raw)
    do_fit <- .proc_check_fit_model(graph_raw)

    expanded <- proc_expand_dummies_and_interactions(graph_raw, df_safe, fac_meta)
    graph <- proc_graph_add_par_names(expanded$graph)
    df_exp <- expanded$df
    contrasts_used <- expanded$contrasts

    df_fit <- if (do_fit) {
      proc_mean_center(graph, df_exp, cov_safe,
                       mean_centered_moderation = isTRUE(est_cfg$mean_centered_moderation),
                       na_action = est_cfg$na_action)
    } else {
      NULL
    }

    mod_units <- if (do_fit) {
      proc_compute_mod_probes(
        graph             = graph,
        df_centered       = df_fit,
        fac_meta          = fac_meta,
        contrasts_used    = contrasts_used,
        probe_type        = probe_cfg$probe_type,
        probe_percentiles = probe_cfg$percentiles,
        probe_sds         = probe_cfg$sds,
        na_action         = est_cfg$na_action
      )
    } else {
      list()
    }

    rcg <- proc_build_res_cov_graph(graph, mod_spec)
    syntax_raw <- proc_build_syntax(graph, rcg, mod_units, fac_meta)
    syntax_disp <- proc_decode_syntax_for_display(syntax_raw, safe_to_display, fac_meta)

    if (!do_fit) {
      lay_conc <- proc_extract_plot_layout(graph, rcg, NULL, safe_to_display, fac_meta, type = "conceptual")
      lay_stat <- proc_extract_plot_layout(graph, rcg, NULL, safe_to_display, fac_meta, type = "statistical")
      return(list(
        ok                = TRUE,
        do_fit            = FALSE,
        hayes_number      = hayes_num,
        syntax_raw        = syntax_raw,
        syntax_display    = syntax_disp,
        conceptual_layout = lay_conc,
        statistical_layout = lay_stat,
        fac_meta          = fac_meta,
        has_contrasts     = length(contrasts_used) > 0L
      ))
    }

    if (identical(est_cfg$na_action, "fiml") && !(est_cfg$estimator %in% c("default", "ml"))) {
      return(list(
        ok     = FALSE,
        do_fit = TRUE,
        error  = "Full Information Maximum Likelihood estimation is only available with 'ML' or 'Auto' estimators. Please choose a different estimator or option for missing value handling."
      ))
    }

    se_arg <- if (identical(est_cfg$error_calculation_method, "bootstrap")) "standard" else est_cfg$error_calculation_method
    fitted <- tryCatch(
      .proc_suppress_known_warnings(lavaan::sem(
        model         = syntax_raw,
        data          = df_fit,
        se            = se_arg,
        mimic         = est_cfg$emulation,
        estimator     = est_cfg$estimator,
        missing       = est_cfg$na_action,
        fixed.x       = !isTRUE(mod_spec$independent_covariances),
        auto.cov.y    = FALSE,
        meanstructure = isTRUE(mod_spec$intercepts),
        do.fit        = TRUE
      )),
      error = function(e) structure(conditionMessage(e), class = "proc_model_error")
    )

    if (inherits(fitted, "proc_model_error")) {
      return(list(ok = FALSE, do_fit = TRUE, error = paste("Estimation failed:", as.character(fitted))))
    }

    converged <- isTRUE(lavaan::lavInspect(fitted, "converged"))
    if (!converged) {
      return(list(ok = FALSE, do_fit = TRUE, error = "Model did not converge."))
    }

    vc <- tryCatch(lavaan::vcov(fitted), error = function(e) NULL)
    if (is.null(vc)) {
      imp_v <- tryCatch(diag(lavaan::lavInspect(fitted, "implied")$cov), error = function(e) numeric(0))
      reasons <- character(0)
      if (length(imp_v) > 0L && any(imp_v > 1e6, na.rm = TRUE)) {
        reasons <- c(reasons, "Some implied model variances are > 1,000,000.")
      }
      if (length(imp_v) > 1L && any(outer(imp_v, imp_v, "/") > 1000, na.rm = TRUE)) {
        reasons <- c(reasons, "Some implied model variances are at least 1,000 times larger than others.")
      }
      msg <- "The information matrix could not be inverted. This may be a symptom that the model is not identified."
      if (length(reasons) > 0L) msg <- paste(msg, paste(reasons, collapse = " "))
      return(list(ok = FALSE, do_fit = TRUE, error = msg))
    }

    boot_successful <- NA_integer_
    if (identical(est_cfg$error_calculation_method, "bootstrap")) {
      n_boot <- as.integer(est_cfg$bootstrap_samples)
      cb <- function(lav_obj) {
        jaspNg::jasp_check_cancelled()
        lavaan::coef(lav_obj)
      }
      boot_res <- jaspNg::jasp_with_optional_seed(
        est_cfg$set_seed,
        est_cfg$seed,
        .proc_suppress_known_warnings(lavaan::bootstrapLavaan(object = fitted, R = n_boot, FUN = cb))
      )
      fitted@boot <- list(coef = boot_res)
      fitted@Options$se <- "bootstrap"
      err_idx <- attr(boot_res, "error.idx")
      boot_successful <- as.integer(nrow(boot_res) - length(err_idx))
    }

    pt <- lavaan::parameterTable(fitted)
    est_std <- proc_compute_standardized_estimates(fitted, fac_meta, df_fallback = df_fit)
    lay_conc <- proc_extract_plot_layout(graph, rcg, pt, safe_to_display, fac_meta, type = "conceptual")
    lay_stat <- proc_extract_plot_layout(graph, rcg, pt, safe_to_display, fac_meta, type = "statistical")
    residuals_by_dep <- tryCatch(.proc_compute_classic_residuals(fitted, row_ids), error = function(e) list())

    # Extract DAG arrows for optional local tests (no interaction terms, free parameters only)
    pt_dag <- pt[pt$op %in% c("~", "~~") & pt$free > 0L &
                   !grepl(":|__", pt$rhs) & !grepl(":|__", pt$lhs), , drop = FALSE]
    dag_arrows <- if (nrow(pt_dag) > 0L) {
      vapply(seq_len(nrow(pt_dag)), function(ri) {
        op_s <- if (identical(pt_dag$op[ri], "~")) " <- " else " <-> "
        paste0(pt_dag$lhs[ri], op_s, pt_dag$rhs[ri])
      }, character(1L))
    } else {
      character(0)
    }

    ov_names <- lavaan::lavNames(fitted, "ov")
    what_mod <- if (isTRUE(fitted@Options[["fixed.x"]])) "ov.nox" else "ov"
    modeled_vars <- sort(lavaan::lavNames(fitted, what_mod))
    case_idx <- as.integer(lavaan::lavInspect(fitted, "case.idx"))

    is_ml_ic <- !(est_cfg$estimator %in% c("dwls", "gls", "wls", "uls"))
    aic_val <- if (is_ml_ic) tryCatch(as.numeric(stats::AIC(fitted)), error = function(e) NA_real_) else NA_real_
    bic_val <- if (is_ml_ic) tryCatch(as.numeric(stats::BIC(fitted)), error = function(e) NA_real_) else NA_real_
    ll_val  <- if (is_ml_ic) tryCatch(as.numeric(lavaan::logLik(fitted)), error = function(e) NA_real_) else NA_real_
    df_val  <- tryCatch(as.integer(round(as.numeric(lavaan::fitMeasures(fitted, "df")))), error = function(e) NA_integer_)
    nobs    <- as.integer(lavaan::lavInspect(fitted, "nobs"))
    r2_vec  <- tryCatch(lavaan::lavInspect(fitted, "r2"), error = function(e) numeric(0))

    # Strip data frame used by local tests to only ov_names (pure numeric/factor columns)
    df_local <- df_exp[, intersect(ov_names, names(df_exp)), drop = FALSE]
    if (nrow(df_local) > 0L && ncol(df_local) > 0L) {
      non_empty <- !apply(df_local, 1L, function(r) all(is.na(r)))
      df_local <- df_local[non_empty, , drop = FALSE]
    }

    list(
      ok                 = TRUE,
      do_fit             = TRUE,
      converged          = converged,
      fitted             = fitted,
      est_std            = est_std,
      hayes_number       = hayes_num,
      aic                = aic_val,
      bic                = bic_val,
      loglik             = ll_val,
      df                 = df_val,
      nobs               = nobs,
      r2                 = r2_vec,
      modeled_vars       = modeled_vars,
      case_idx           = case_idx,
      boot_successful    = boot_successful,
      syntax_raw         = syntax_raw,
      syntax_display     = syntax_disp,
      conceptual_layout  = lay_conc,
      statistical_layout = lay_stat,
      residuals_by_dep   = residuals_by_dep,
      dag_arrows         = dag_arrows,
      df_local           = df_local,
      fac_meta           = fac_meta,
      has_contrasts      = length(contrasts_used) > 0L
    )
  }

.step_classic_local_tests <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(fit_res, test_type, do_bootstrap, n_reps, ci_level, set_seed, seed) {
    if (identical(test_type, "cis") && isTRUE(fit_res$has_contrasts)) {
      return(list(
        ok    = FALSE,
        error = "Linear test type cannot be applied to factor variables. Choose a different test type or remove all factor variables from the model."
      ))
    }
    if (length(fit_res$dag_arrows) == 0L) {
      return(list(
        ok    = FALSE,
        error = "The specified model does not imply any (conditional) independencies that can be tested."
      ))
    }

    dag_str <- paste("dag {", paste(fit_res$dag_arrows, collapse = "\n"), "}")
    dag_obj <- dagitty::dagitty(dag_str)

    use_boot <- isTRUE(do_bootstrap) || identical(test_type, "cis.loess")
    r_arg <- if (use_boot) as.integer(n_reps) else NULL

    lt <- tryCatch(
      jaspNg::jasp_with_optional_seed(
        set_seed,
        seed,
        .proc_suppress_known_warnings(dagitty::localTests(
          x                = dag_obj,
          data             = fit_res$df_local,
          type             = test_type,
          conf.level       = ci_level,
          R                = r_arg,
          abbreviate.names = FALSE
        ))
      ),
      error = function(e) structure(conditionMessage(e), class = "proc_lt_error")
    )

    if (inherits(lt, "proc_lt_error")) {
      return(list(ok = FALSE, error = as.character(lt)))
    }
    if (!is.data.frame(lt) || nrow(lt) == 0L) {
      return(list(
        ok    = FALSE,
        error = "The specified model does not imply any (conditional) independencies that can be tested."
      ))
    }

    list(ok = TRUE, table = lt, row_names = rownames(lt), use_boot = use_boot, test_type = test_type)
  }

# ── Frequentist Parameter Table Builders ──────────────────────────────────────

.proc_classic_ci_type_arg <- function(bootstrap_ci_type) {
  switch(
    as.character(bootstrap_ci_type %||% "percentile")[1L],
    percentileBiasCorrected = "bca.simple",
    percentile              = "perc",
    "norm"
  )
}

.proc_classic_param_footnotes <- function(opts, fit_res, has_partial_std = FALSE) {
  fns <- character(0)
  if (isTRUE(has_partial_std)) {
    fns <- c(fns, "Partially standardized estimate because effect involves a categorical predictor.")
  }
  if (isTRUE(opts$mean_centered_moderation)) {
    fns <- c(fns, "Moderation effect estimates are based on mean-centered variables.")
  }
  if (identical(opts$error_calculation_method, "bootstrap")) {
    lbl <- switch(
      opts$bootstrap_ci_type,
      percentileBiasCorrected = "bias-corrected percentile",
      percentile              = "percentile",
      "normal theory"
    )
    fns <- c(fns, sprintf(
      "Confidence intervals are %s bootstrapped. Standard errors, z-values and p-values are not bootstrapped.",
      lbl
    ))
    if (!is.na(fit_res$boot_successful) && fit_res$boot_successful < opts$bootstrap_samples) {
      fns <- c(fns, sprintf(
        "Not all bootstrap samples were successful: CI based on %d samples.",
        fit_res$boot_successful
      ))
    }
  }
  fns
}

.proc_classic_stat_cols <- function(opts, include_std = TRUE) {
  ci_lbl <- sprintf("%g%% Confidence Interval", round(opts$ci_level * 100, 2))
  cols <- list(
    jaspNg::jasp_col("est",      "Estimate",   "number"),
    jaspNg::jasp_col("se",       "Std. Error", "number"),
    jaspNg::jasp_col("z",        "z-value",    "number"),
    jaspNg::jasp_col("pvalue",   "p",          "pvalue"),
    jaspNg::jasp_col("ci_lower", "Lower",      "number", overtitle = ci_lbl),
    jaspNg::jasp_col("ci_upper", "Upper",      "number", overtitle = ci_lbl)
  )
  if (isTRUE(include_std) && isTRUE(opts$standardized_model_estimates)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("est_std", "Std. Estimate", "number")
  }
  cols
}

.proc_classic_fill_stat_row <- function(row_list, df_row, include_std = TRUE, opts = NULL) {
  row_list$est      <- as.numeric(df_row$est)
  row_list$se       <- as.numeric(df_row$se)
  row_list$z        <- as.numeric(df_row$z)
  row_list$pvalue   <- as.numeric(df_row$pvalue)
  row_list$ci_lower <- as.numeric(df_row$ci.lower)
  row_list$ci_upper <- as.numeric(df_row$ci.upper)
  if (isTRUE(include_std) && isTRUE(opts$standardized_model_estimates)) {
    row_list$est_std <- as.numeric(df_row$est.std)
  }
  row_list
}

.proc_build_classic_model_tables <- function(fit_res, mod_opt, model_idx, model_name, opts, safe_to_display) {
  nodes <- list()
  id_prefix <- paste0("params/m", model_idx)

  if (!isTRUE(fit_res$ok)) {
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$callout(
      id      = paste0(id_prefix, "_error"),
      title   = model_name,
      content = fit_res$error %||% "Estimation failed.",
      level   = "error"
    )
    return(nodes)
  }
  if (!isTRUE(fit_res$do_fit)) {
    return(nodes)
  }

  boot_ci <- .proc_classic_ci_type_arg(opts$bootstrap_ci_type)
  pe <- .proc_suppress_known_warnings(
    lavaan::parameterEstimates(fit_res$fitted, boot.ci.type = boot_ci, level = opts$ci_level)
  )
  pe$est.std <- fit_res$est_std
  fac_meta <- fit_res$fac_meta

  # 1. Path coefficients table
  if (isTRUE(mod_opt$path_coefficients)) {
    ops <- if (isTRUE(mod_opt$intercepts)) c("~1", "~") else "~"
    sub <- pe[pe$op %in% ops & !is.na(pe$z), , drop = FALSE]
    if (nrow(sub) > 0L) {
      sub$rhs[sub$op == "~1"] <- "(Intercept)"
      sub <- sub[order(sub$op, decreasing = TRUE), , drop = FALSE]
    }
    cols <- list(
      jaspNg::jasp_col("lhs", "", "string"),
      jaspNg::jasp_col("op",  "", "string"),
      jaspNg::jasp_col("rhs", "", "string")
    )
    if (isTRUE(opts$parameter_labels)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("label", "Label", "string")
    }
    cols <- c(cols, .proc_classic_stat_cols(opts, include_std = TRUE))

    has_fac <- FALSE
    rows <- lapply(seq_len(nrow(sub)), function(ri) {
      r <- sub[ri, , drop = FALSE]
      rhs_parts <- strsplit(r$rhs, ":|__", perl = TRUE)[[1L]]
      if (any(rhs_parts %in% names(fac_meta$dummy_to_fac))) has_fac <<- TRUE
      entry <- list(
        lhs = proc_decode_safe_term(r$rhs, safe_to_display, fac_meta, sep = ":"),
        op  = "\u2192",
        rhs = proc_decode_safe_term(r$lhs, safe_to_display, fac_meta, sep = ":")
      )
      if (isTRUE(opts$parameter_labels)) entry$label <- as.character(r$label)
      .proc_classic_fill_stat_row(entry, r, include_std = TRUE, opts = opts)
    })

    fns <- .proc_classic_param_footnotes(opts, fit_res, has_partial_std = isTRUE(opts$standardized_model_estimates) && has_fac)
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id        = paste0(id_prefix, "_path_coefs"),
      title     = "Path coefficients",
      columns   = cols,
      rows      = rows,
      footnotes = fns
    )
  }

  # Defined effects subset (`:=`)
  def_pe <- pe[pe$op == ":=", , drop = FALSE]
  def_meta <- if (nrow(def_pe) > 0L) .proc_parse_defined_lhs(def_pe$lhs, safe_to_display, fac_meta) else list()

  # 2. Direct and indirect effects table
  if (isTRUE(mod_opt$mediation_effects)) {
    keep <- which(vapply(def_meta, function(m) identical(m$kind, "effect"), logical(1L)))
    if (length(keep) > 0L) {
      sub <- def_pe[keep, , drop = FALSE]
      m_sub <- def_meta[keep]
      lens <- vapply(m_sub, function(m) length(m$path_disp), integer(1L))
      ord <- order(lens)
      sub <- sub[ord, , drop = FALSE]
      m_sub <- m_sub[ord]
      max_len <- max(lens)

      cols <- list()
      for (k in seq_len(max_len)) {
        if (k > 1L) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("op_", k), "", "string")
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("lhs_", k), "", "string")
      }
      uniq_mods <- unique(unlist(lapply(m_sub, function(m) names(m$cond_map)), use.names = FALSE))
      for (mi in seq_along(uniq_mods)) {
        m_safe <- uniq_mods[mi]
        m_lbl <- safe_to_display[[m_safe]] %||% m_safe
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("mod_", mi), m_lbl, "string")
      }
      if (isTRUE(opts$parameter_labels)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col("label", "Label", "string")
      }
      cols <- c(cols, .proc_classic_stat_cols(opts, include_std = TRUE))

      has_fac <- any(vapply(m_sub, function(m) isTRUE(m$has_factor), logical(1L)))
      rows <- lapply(seq_len(nrow(sub)), function(ri) {
        r <- sub[ri, , drop = FALSE]
        ms <- m_sub[[ri]]
        entry <- list()
        for (k in seq_len(max_len)) {
          val_k <- if (length(ms$path_disp) >= k) ms$path_disp[k] else ""
          if (k > 1L) entry[[paste0("op_", k)]] <- if (nzchar(val_k)) "\u2192" else ""
          entry[[paste0("lhs_", k)]] <- val_k
        }
        for (mi in seq_along(uniq_mods)) {
          m_safe <- uniq_mods[mi]
          entry[[paste0("mod_", mi)]] <- if (m_safe %in% names(ms$cond_map)) unname(ms$cond_map[[m_safe]]) else ""
        }
        if (isTRUE(opts$parameter_labels)) entry$label <- .proc_format_rhs_label(r$rhs)
        .proc_classic_fill_stat_row(entry, r, include_std = TRUE, opts = opts)
      })

      fns <- .proc_classic_param_footnotes(opts, fit_res, has_partial_std = isTRUE(opts$standardized_model_estimates) && has_fac)
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_mediation_effects"),
        title     = "Direct and indirect effects",
        columns   = cols,
        rows      = rows,
        footnotes = fns
      )
    }
  }

  # 3. Moderated mediation index table
  if (isTRUE(opts$moderated_mediation_index)) {
    keep <- which(vapply(def_meta, function(m) identical(m$kind, "modMedIndex"), logical(1L)))
    if (length(keep) == 0L) {
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_mod_med_index"),
        title     = "Moderated mediation index",
        columns   = c(list(jaspNg::jasp_col("path", "Path", "string")), .proc_classic_stat_cols(opts, include_std = TRUE)),
        rows      = list(),
        footnotes = "Model does not contain moderated indirect effects for which the moderated mediation index can be calculated."
      )
    } else {
      sub <- def_pe[keep, , drop = FALSE]
      m_sub <- def_meta[keep]
      lens <- vapply(m_sub, function(m) length(m$path_disp), integer(1L))
      ord <- order(lens)
      sub <- sub[ord, , drop = FALSE]
      m_sub <- m_sub[ord]
      max_len <- max(lens)

      cols <- list()
      for (k in seq_len(max_len)) {
        if (k > 1L) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("op_", k), "", "string")
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("lhs_", k), "", "string")
      }
      uniq_mods <- unique(unlist(lapply(m_sub, function(m) names(m$cond_map)), use.names = FALSE))
      for (mi in seq_along(uniq_mods)) {
        m_safe <- uniq_mods[mi]
        m_lbl <- safe_to_display[[m_safe]] %||% m_safe
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("mod_", mi), m_lbl, "string")
      }
      if (isTRUE(opts$parameter_labels)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col("label", "Label", "string")
      }
      cols <- c(cols, .proc_classic_stat_cols(opts, include_std = TRUE))

      has_fac <- any(vapply(m_sub, function(m) isTRUE(m$has_factor), logical(1L)))
      rows <- lapply(seq_len(nrow(sub)), function(ri) {
        r <- sub[ri, , drop = FALSE]
        ms <- m_sub[[ri]]
        entry <- list()
        for (k in seq_len(max_len)) {
          val_k <- if (length(ms$path_disp) >= k) ms$path_disp[k] else ""
          if (k > 1L) entry[[paste0("op_", k)]] <- if (nzchar(val_k)) "\u2192" else ""
          entry[[paste0("lhs_", k)]] <- val_k
        }
        for (mi in seq_along(uniq_mods)) {
          m_safe <- uniq_mods[mi]
          entry[[paste0("mod_", mi)]] <- if (m_safe %in% names(ms$cond_map)) unname(ms$cond_map[[m_safe]]) else ""
        }
        if (isTRUE(opts$parameter_labels)) entry$label <- .proc_format_rhs_label(r$rhs)
        .proc_classic_fill_stat_row(entry, r, include_std = TRUE, opts = opts)
      })
      fns <- .proc_classic_param_footnotes(opts, fit_res, has_partial_std = isTRUE(opts$standardized_model_estimates) && has_fac)
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_mod_med_index"),
        title     = "Moderated mediation index",
        columns   = cols,
        rows      = rows,
        footnotes = fns
      )
    }
  }

  # 4. Total effects table
  if (isTRUE(mod_opt$total_effects)) {
    keep <- which(vapply(def_meta, function(m) m$kind %in% c("tot", "totInd"), logical(1L)))
    if (length(keep) > 0L) {
      sub <- def_pe[keep, , drop = FALSE]
      m_sub <- def_meta[keep]
      uniq_mods <- unique(unlist(lapply(m_sub, function(m) names(m$cond_map)), use.names = FALSE))

      cols <- list(
        jaspNg::jasp_col("lbl",   "", "string", combine_above = TRUE),
        jaspNg::jasp_col("lhs_1", "", "string"),
        jaspNg::jasp_col("op",    "", "string"),
        jaspNg::jasp_col("lhs_2", "", "string")
      )
      for (mi in seq_along(uniq_mods)) {
        m_safe <- uniq_mods[mi]
        m_lbl <- safe_to_display[[m_safe]] %||% m_safe
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("mod_", mi), m_lbl, "string")
      }
      if (isTRUE(opts$parameter_labels)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col("label", "Label", "string")
      }
      cols <- c(cols, .proc_classic_stat_cols(opts, include_std = TRUE))

      has_fac <- any(vapply(m_sub, function(m) isTRUE(m$has_factor), logical(1L)))
      rows <- lapply(seq_len(nrow(sub)), function(ri) {
        r <- sub[ri, , drop = FALSE]
        ms <- m_sub[[ri]]
        entry <- list(
          lbl   = if (identical(ms$kind, "tot")) "Total" else "Total indirect",
          lhs_1 = if (length(ms$path_disp) >= 1L) ms$path_disp[1L] else "",
          op    = "\u2192",
          lhs_2 = if (length(ms$path_disp) >= 2L) ms$path_disp[length(ms$path_disp)] else ""
        )
        for (mi in seq_along(uniq_mods)) {
          m_safe <- uniq_mods[mi]
          entry[[paste0("mod_", mi)]] <- if (m_safe %in% names(ms$cond_map)) unname(ms$cond_map[[m_safe]]) else ""
        }
        if (isTRUE(opts$parameter_labels)) entry$label <- .proc_format_rhs_label(r$rhs)
        .proc_classic_fill_stat_row(entry, r, include_std = TRUE, opts = opts)
      })
      fns <- .proc_classic_param_footnotes(opts, fit_res, has_partial_std = isTRUE(opts$standardized_model_estimates) && has_fac)
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_total_effects"),
        title     = "Total effects",
        columns   = cols,
        rows      = rows,
        footnotes = fns
      )
    }
  }

  # 5. Residual covariances table
  if (isTRUE(mod_opt$residual_covariances)) {
    sub <- pe[pe$op == "~~" & !is.na(pe$z), , drop = FALSE]
    cols <- c(
      list(
        jaspNg::jasp_col("lhs", "", "string"),
        jaspNg::jasp_col("op",  "", "string"),
        jaspNg::jasp_col("rhs", "", "string")
      ),
      .proc_classic_stat_cols(opts, include_std = FALSE)
    )
    rows <- lapply(seq_len(nrow(sub)), function(ri) {
      r <- sub[ri, , drop = FALSE]
      entry <- list(
        lhs = proc_decode_safe_term(r$rhs, safe_to_display, fac_meta, sep = ":"),
        op  = "\u2194",
        rhs = proc_decode_safe_term(r$lhs, safe_to_display, fac_meta, sep = ":")
      )
      .proc_classic_fill_stat_row(entry, r, include_std = FALSE, opts = opts)
    })
    fns <- .proc_classic_param_footnotes(opts, fit_res, has_partial_std = FALSE)
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id        = paste0(id_prefix, "_covariances"),
      title     = "Residual covariances",
      columns   = cols,
      rows      = rows,
      footnotes = fns
    )
  }

  nodes
}

# ── Main `ClassicProcess` Entry Point ─────────────────────────────────────────

#' Classical Conditional Process Analysis (`ClassicProcess`).
#' @export
ClassicProcess <- jaspNg::jasp_analysis(
  "ClassicProcess",
  options    = ClassicProcessOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (!proc_is_ready(opts)) {
    cols <- list(
      jaspNg::jasp_col("model",  "", "string"),
      jaspNg::jasp_col("aic",    "AIC", "number"),
      jaspNg::jasp_col("bic",    "BIC", "number"),
      jaspNg::jasp_col("loglik", "Log-likelihood", "number"),
      jaspNg::jasp_col("n",      "n", "int"),
      jaspNg::jasp_col("df",     "df", "int")
    )
    report$table(
      "model_summary",
      "Model summary",
      columns   = cols,
      rows      = list(),
      footnotes = "At least one model is incomplete or no model is specified. Please add at least one model and complete specified models."
    )
    return(report)
  }

  all_cols <- proc_collect_model_columns(opts)
  alias_map <- jaspNg::jasp_alias_map(all_cols, prefix = "p")
  safe_to_display <- stats::setNames(
    vapply(alias_map$cols, function(tok) data$display_name(tok), character(1L)),
    unname(alias_map$to_safe[alias_map$cols])
  )

  probe_cfg <- .proc_extract_probe_cfg(opts)
  est_cfg <- list(
    mean_centered_moderation = isTRUE(opts$mean_centered_moderation),
    error_calculation_method = opts$error_calculation_method,
    bootstrap_samples        = opts$bootstrap_samples,
    na_action                = opts$na_action,
    emulation                = opts$emulation,
    estimator                = opts$estimator,
    set_seed                 = isTRUE(opts$set_seed),
    seed                     = opts$seed
  )

  # Loop OUTSIDE the cached step for independent models!
  models <- opts$process_models
  n_models <- length(models)
  model_names <- vapply(seq_len(n_models), function(i) {
    nm <- models[[i]]$name
    if (!is.character(nm) || !nzchar(trimws(nm))) paste("Model", i) else nm
  }, character(1L))

  fits <- vector("list", n_models)
  for (i in seq_len(n_models)) {
    jaspNg::jasp_check_cancelled()
    mod_i <- models[[i]]
    mod_cols <- unique(c(opts$dependent, opts$covariates, opts$factors, proc_collect_model_columns(opts, mod_i)))
    view_i <- data$select(mod_cols)
    mod_spec_core <- proc_alias_model_spec(mod_i, alias_map)
    fits[[i]] <- .step_fit_classic_model(
      view            = view_i,
      dep_tok         = opts$dependent,
      cov_toks        = opts$covariates,
      fac_toks        = opts$factors,
      alias_map       = alias_map,
      safe_to_display = safe_to_display,
      mod_spec        = mod_spec_core,
      est_cfg         = est_cfg,
      probe_cfg       = probe_cfg
    )
  }

  # If ALL models failed with errors, raise validation error cleanly
  if (all(vapply(fits, function(f) !isTRUE(f$ok), logical(1L)))) {
    jaspNg::jasp_validation_error(fits[[1L]]$error %||% "Estimation failed because of an internal error.")
  }

  # 1. Model summary table
  valid_fit_idx <- which(vapply(fits, function(f) isTRUE(f$ok) && isTRUE(f$do_fit), logical(1L)))
  sum_cols <- list(jaspNg::jasp_col("model", "", "string"))
  if (isTRUE(opts$hayes_number)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("hayes_number", "Hayes number", "int")
  }
  sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("aic", "AIC", "number")
  if (isTRUE(opts$aic_weights)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("w_aic", "AIC weight", "number")
  }
  sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("bic", "BIC", "number")
  if (isTRUE(opts$bic_weights)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("w_bic", "BIC weight", "number")
  }
  sum_cols <- c(sum_cols, list(
    jaspNg::jasp_col("loglik", "Log-likelihood", "number"),
    jaspNg::jasp_col("n",      "n", "int"),
    jaspNg::jasp_col("df",     "df", "int")
  ))

  sum_fns <- character(0)
  if (isTRUE(opts$hayes_number)) {
    sum_fns <- c(sum_fns, "Model configuration number defined by Hayes (2022).")
  }
  if (length(valid_fit_idx) == 0L) {
    sum_fns <- c(sum_fns, "At least one model is incomplete or no model is specified. Please add at least one model and complete specified models.")
  }
  if (length(valid_fit_idx) > 1L && !.proc_models_share_data(fits[valid_fit_idx])) {
    sum_fns <- c(sum_fns, "The models differ in the variables they describe or in the cases used, so their information criteria and log-likelihoods cannot be compared. With 'Independent variables' selected under 'Residual Covariances', a model also describes its independent variables, moderators, and covariates; otherwise only its mediators and dependent variables.")
  }
  if (opts$estimator %in% c("dwls", "gls", "wls", "uls")) {
    sum_fns <- c(sum_fns, "The AIC, BIC and additional information criteria are only available with ML-type estimators.")
  }

  aic_vec <- vapply(valid_fit_idx, function(i) fits[[i]]$aic, numeric(1L))
  bic_vec <- vapply(valid_fit_idx, function(i) fits[[i]]$bic, numeric(1L))
  w_aic <- if (isTRUE(opts$aic_weights)) .proc_ic_weights(aic_vec) else NULL
  w_bic <- if (isTRUE(opts$bic_weights)) .proc_ic_weights(bic_vec) else NULL

  sum_rows <- lapply(seq_along(valid_fit_idx), function(pos) {
    idx <- valid_fit_idx[pos]
    f <- fits[[idx]]
    r <- list(model = model_names[idx])
    if (isTRUE(opts$hayes_number)) r$hayes_number <- f$hayes_number
    r$aic <- f$aic
    if (isTRUE(opts$aic_weights)) r$w_aic <- w_aic[pos]
    r$bic <- f$bic
    if (isTRUE(opts$bic_weights)) r$w_bic <- w_bic[pos]
    r$loglik <- f$loglik
    r$n      <- f$nobs
    r$df     <- f$df
    r
  })
  report$table("model_summary", "Model summary", columns = sum_cols, rows = sum_rows, footnotes = sum_fns)

  # 2. R-squared table
  if (isTRUE(opts$r_squared) && length(valid_fit_idx) > 0L) {
    r2_list <- lapply(valid_fit_idx, function(i) fits[[i]]$r2)
    all_vars <- unique(unlist(lapply(r2_list, names), use.names = FALSE))
    if (length(all_vars) > 0L) {
      r2_cols <- c(
        list(jaspNg::jasp_col("variable", "", "string")),
        lapply(seq_along(valid_fit_idx), function(pos) {
          jaspNg::jasp_col(paste0("rsq_", pos), model_names[valid_fit_idx[pos]], "number", overtitle = "R\u00B2")
        })
      )
      r2_rows <- lapply(all_vars, function(vs) {
        row <- list(variable = proc_decode_safe_term(vs, safe_to_display, fits[[valid_fit_idx[1L]]]$fac_meta, sep = ":"))
        for (pos in seq_along(valid_fit_idx)) {
          rv <- r2_list[[pos]]
          row[[paste0("rsq_", pos)]] <- if (vs %in% names(rv)) as.numeric(rv[[vs]]) else NA_real_
        }
        row
      })
      report$table("r_squared", "R-squared", columns = r2_cols, rows = r2_rows)
    }
  }

  # 3. Parameter estimates section
  par_children <- list()
  if (length(valid_fit_idx) > 0L) {
    par_children[[length(par_children) + 1L]] <- jaspNg::jasp_report()$callout(
      id      = "params/causal_assumptions",
      title   = "Important",
      content = "Parameter estimates can only be interpreted as causal effects if all confounding effects are accounted for and if the causal effect directions are correctly specified.",
      level   = "info"
    )
  }
  for (i in seq_len(n_models)) {
    m_nodes <- .proc_build_classic_model_tables(fits[[i]], models[[i]], i, model_names[i], opts, safe_to_display)
    if (length(m_nodes) > 0L) {
      par_children[[length(par_children) + 1L]] <- jaspNg::jasp_report()$section(
        id       = paste0("params/model_", i),
        title    = model_names[i],
        children = m_nodes
      )
    }
  }
  if (length(par_children) > 0L) {
    report$section("parameter_estimates", "Parameter estimates", par_children)
  }

  # 4. Local tests section (separate cached step per model + post-step p-value adjustment!)
  lt_children <- list()
  adj_ref <- c(
    none       = "None",
    holm       = "Holm",
    hochberg   = "Hochberg",
    hommel     = "Hommel",
    bonferroni = "Bonferroni",
    BH         = "Benjamini-Hochberg",
    BY         = "Benjamini-Yekuteli"
  )
  for (i in seq_len(n_models)) {
    mod_i <- models[[i]]
    if (!isTRUE(mod_i$local_tests) || !isTRUE(fits[[i]]$ok) || !isTRUE(fits[[i]]$do_fit)) next
    lt_res <- .step_classic_local_tests(
      fit_res      = fits[[i]],
      test_type    = mod_i$local_test_type,
      do_bootstrap = isTRUE(mod_i$local_test_bootstrap),
      n_reps       = as.integer(mod_i$local_test_bootstrap_samples),
      ci_level     = opts$ci_level,
      set_seed     = isTRUE(opts$set_seed),
      seed         = opts$seed
    )
    if (!isTRUE(lt_res$ok)) {
      lt_children[[length(lt_children) + 1L]] <- jaspNg::jasp_report()$callout(
        id      = paste0("local_tests/m", i, "_err"),
        title   = paste(model_names[i], "- Conditional independence tests"),
        content = lt_res$error,
        level   = "warning"
      )
      next
    }

    lt_df <- lt_res$table
    ttype <- lt_res$test_type
    use_boot <- isTRUE(lt_res$use_boot)
    ci_lbl <- sprintf("%g%% Confidence Interval", round(opts$ci_level * 100, 2))
    lo_pct <- paste0(((1 - opts$ci_level) / 2) * 100, "%")
    hi_pct <- paste0((1 - (1 - opts$ci_level) / 2) * 100, "%")

    lt_cols <- list(
      jaspNg::jasp_col("lhs",  "", "string"),
      jaspNg::jasp_col("op1",  "", "string"),
      jaspNg::jasp_col("rhs",  "", "string"),
      jaspNg::jasp_col("op2",  "", "string"),
      jaspNg::jasp_col("cond", "", "string")
    )
    if (identical(ttype, "cis.chisq")) {
      lt_cols <- c(lt_cols, list(
        jaspNg::jasp_col("est", "RMSEA", "number"),
        jaspNg::jasp_col("x2",  "\u03C7\u00B2", "number"),
        jaspNg::jasp_col("df",  "df", "int")
      ))
    } else {
      lt_cols[[length(lt_cols) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
    }
    if (use_boot) {
      lt_cols[[length(lt_cols) + 1L]] <- jaspNg::jasp_col("err", "Std. error", "number")
    } else {
      lt_cols[[length(lt_cols) + 1L]] <- jaspNg::jasp_col("err", "p", "pvalue")
    }
    lt_cols <- c(lt_cols, list(
      jaspNg::jasp_col("ci_lower", "Lower", "number", overtitle = ci_lbl),
      jaspNg::jasp_col("ci_upper", "Upper", "number", overtitle = ci_lbl)
    ))

    adj_method <- if (use_boot) "none" else opts$local_test_correction_for_all_models
    est_col <- if (identical(ttype, "cis.chisq")) "rmsea" else "estimate"
    err_col <- if (use_boot) "std.error" else "p.value"
    lo_col <- if (identical(ttype, "cis.chisq")) paste("rmsea", lo_pct) else lo_pct
    hi_col <- if (identical(ttype, "cis.chisq")) paste("rmsea", hi_pct) else hi_pct

    err_vals <- as.numeric(lt_df[[err_col]])
    if (!use_boot && !identical(adj_method, "none")) {
      err_vals <- jaspStatsNg::js_p_adjust(err_vals, method = adj_method)
    }

    dec_cond_list <- function(s) {
      if (!nzchar(s)) return("")
      parts <- trimws(strsplit(s, ",", fixed = TRUE)[[1L]])
      paste(proc_decode_safe_term(parts, safe_to_display, fits[[i]]$fac_meta, sep = ":"), collapse = ", ")
    }

    imp_split <- strsplit(lt_res$row_names, "\\s+(\\|+|_+\\|+_+)\\s+", perl = TRUE)
    lt_rows <- lapply(seq_len(nrow(lt_df)), function(ri) {
      sp <- imp_split[[ri]]
      cond_raw <- if (length(sp) >= 3L) sp[3L] else ""
      row <- list(
        lhs      = proc_decode_safe_term(sp[1L], safe_to_display, fits[[i]]$fac_meta, sep = ":"),
        op1      = "\u2AEB",
        rhs      = proc_decode_safe_term(sp[2L], safe_to_display, fits[[i]]$fac_meta, sep = ":"),
        op2      = if (nzchar(cond_raw)) "\u2223" else "",
        cond     = dec_cond_list(cond_raw),
        est      = as.numeric(lt_df[[est_col]][ri]),
        err      = err_vals[ri],
        ci_lower = if (lo_col %in% names(lt_df)) as.numeric(lt_df[[lo_col]][ri]) else NA_real_,
        ci_upper = if (hi_col %in% names(lt_df)) as.numeric(lt_df[[hi_col]][ri]) else NA_real_
      )
      if (identical(ttype, "cis.chisq")) {
        row$x2 <- as.numeric(lt_df[["x2"]][ri])
        row$df <- as.integer(lt_df[["df"]][ri])
      }
      row
    })

    lt_fns <- character(0)
    if (!use_boot && !identical(adj_method, "none")) {
      lt_fns <- c(lt_fns, sprintf("p-values adjusted for multiple comparisons with the %s method.", adj_ref[[adj_method]]))
    }

    lt_children[[length(lt_children) + 1L]] <- jaspNg::jasp_report()$section(
      id       = paste0("local_tests/model_", i),
      title    = model_names[i],
      children = list(
        jaspNg::jasp_report()$table(
          id        = paste0("local_tests/m", i, "_table"),
          title     = "Conditional independence tests",
          columns   = lt_cols,
          rows      = lt_rows,
          footnotes = lt_fns
        )
      )
    )
  }
  if (length(lt_children) > 0L) {
    report$section("local_tests", "Local tests", lt_children)
  }

  # 5. Path plots section (pure Vega-Lite v6)
  path_children <- list()
  for (i in seq_len(n_models)) {
    mod_i <- models[[i]]
    if (!isTRUE(fits[[i]]$ok)) next
    p_nodes <- list()
    if (isTRUE(mod_i$conceptual_path_plot)) {
      res_p <- proc_plot_path_diagram(
        layout            = fits[[i]]$conceptual_layout,
        type              = "conceptual",
        legend_labels     = isTRUE(opts$path_plots_legend_labels),
        legend_color      = isTRUE(opts$path_plots_legend_color),
        label_length      = opts$path_plots_label_length,
        use_color_palette = isTRUE(opts$use_color_palette),
        color_palette     = opts$color_palette
      )
      p_nodes[[length(p_nodes) + 1L]] <- jaspNg::jasp_report()$plot(
        id      = paste0("path_plots/m", i, "_conceptual"),
        title   = "Conceptual path plot",
        spec_or_chart = res_p$spec,
        caption = res_p$caption,
        width   = res_p$width,
        height  = res_p$height
      )
    }
    if (isTRUE(mod_i$statistical_path_plot)) {
      res_p <- proc_plot_path_diagram(
        layout                  = fits[[i]]$statistical_layout,
        type                    = "statistical",
        show_estimates          = isTRUE(opts$statistical_path_plots_parameter_estimates),
        show_covariances        = isTRUE(opts$statistical_path_plots_covariances),
        show_residual_variances = isTRUE(opts$statistical_path_plots_residual_variances),
        legend_labels           = isTRUE(opts$path_plots_legend_labels),
        legend_color            = isTRUE(opts$path_plots_legend_color),
        label_length            = opts$path_plots_label_length,
        use_color_palette       = isTRUE(opts$use_color_palette),
        color_palette           = opts$color_palette
      )
      p_nodes[[length(p_nodes) + 1L]] <- jaspNg::jasp_report()$plot(
        id      = paste0("path_plots/m", i, "_statistical"),
        title   = "Statistical path plot",
        spec_or_chart = res_p$spec,
        caption = res_p$caption,
        width   = res_p$width,
        height  = res_p$height
      )
    }
    if (length(p_nodes) > 0L) {
      path_children[[length(path_children) + 1L]] <- jaspNg::jasp_report()$section(
        id       = paste0("path_plots/model_", i),
        title    = model_names[i],
        children = p_nodes
      )
    }
  }
  if (length(path_children) > 0L) {
    report$section("path_plots", "Path plots", path_children)
  }

  # 6. Residual plots section (pure Vega-Lite v6)
  res_children <- list()
  for (i in seq_len(n_models)) {
    mod_i <- models[[i]]
    if (!(isTRUE(mod_i$residual_vs_fitted_plot) || isTRUE(mod_i$residual_qq_plot))) next
    if (!isTRUE(fits[[i]]$ok) || !isTRUE(fits[[i]]$do_fit)) next
    res_map <- fits[[i]]$residuals_by_dep
    if (length(res_map) == 0L) next

    m_nodes <- list()
    for (vi in seq_along(res_map)) {
      v_safe <- names(res_map)[vi]
      v_disp <- safe_to_display[[v_safe]] %||% v_safe
      rdf <- res_map[[vi]]
      v_plots <- list()
      if (isTRUE(mod_i$residual_vs_fitted_plot) && nrow(rdf) >= 1L) {
        spec_rvf <- proc_plot_residual_vs_fitted(rdf$predicted, rdf$residual, row_ids = rdf$row_id)
        v_plots[[length(v_plots) + 1L]] <- jaspNg::jasp_report()$plot(
          id            = paste0("residual_plots/m", i, "_v", vi, "_rvf"),
          title         = "Residuals vs. Predicted",
          spec_or_chart = spec_rvf,
          width         = 500L,
          height        = 360L
        )
      }
      if (isTRUE(mod_i$residual_qq_plot) && sum(is.finite(rdf$standardized)) >= 2L) {
        ci_lvl <- if (isTRUE(mod_i$qq_plot_ci)) mod_i$qq_plot_ci_level else NULL
        spec_qq <- proc_plot_residual_qq_classic(rdf$standardized, row_ids = rdf$row_id, ci_level = ci_lvl)
        v_plots[[length(v_plots) + 1L]] <- jaspNg::jasp_report()$plot(
          id            = paste0("residual_plots/m", i, "_v", vi, "_qq"),
          title         = "Q-Q Plot Standardized Residuals",
          spec_or_chart = spec_qq,
          width         = 420L,
          height        = 380L
        )
      }
      if (length(v_plots) > 0L) {
        m_nodes[[length(m_nodes) + 1L]] <- jaspNg::jasp_report()$section(
          id       = paste0("residual_plots/m", i, "_v", vi),
          title    = v_disp,
          children = v_plots
        )
      }
    }
    if (length(m_nodes) > 0L) {
      res_children[[length(res_children) + 1L]] <- jaspNg::jasp_report()$section(
        id       = paste0("residual_plots/model_", i),
        title    = model_names[i],
        children = m_nodes
      )
    }
  }
  if (length(res_children) > 0L) {
    report$section("residual_plots", "Residual plots", res_children)
  }

  # 7. Lavaan syntax section
  if (isTRUE(opts$syntax)) {
    syn_nodes <- list()
    for (i in seq_len(n_models)) {
      if (isTRUE(fits[[i]]$ok) && nzchar(fits[[i]]$syntax_display %||% "")) {
        syn_nodes[[length(syn_nodes) + 1L]] <- jaspNg::jasp_report()$code(
          id       = paste0("syntax/m", i),
          content  = fits[[i]]$syntax_display,
          language = "r",
          title    = model_names[i]
        )
      }
    }
    if (length(syn_nodes) > 0L) {
      report$section("model_syntax", "Model syntax", syn_nodes)
    }
  }

  report
}
