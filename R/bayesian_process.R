# Bayesian Conditional Process Analysis (`BayesianProcess`) via CRAN `blavaan`
# (Stan NUTS backend, matching Classic `jaspProcess`), with externalptr-free CAS
# caching via `jaspBayesNg::jb_extract_draws_array()`, sandbox guards, pure
# Vega-Lite v6 plots, and exact WAIC/PSIS-LOO via `loo`.

# ── Exact WAIC & PSIS-LOO (CRAN `loo`, single-core sandbox guarded) ───────────

.proc_compute_waic_and_loo <- function(log_lik, n_chains) {
  if (!is.matrix(log_lik) || nrow(log_lik) == 0L || ncol(log_lik) == 0L || any(!is.finite(log_lik))) {
    return(list(valid = FALSE))
  }
  S <- nrow(log_lik)
  N <- ncol(log_lik)
  n_iter <- as.integer(S / n_chains)
  chain_id <- rep(seq_len(n_chains), each = n_iter)

  # 1. WAIC via `loo::waic` (exact `jaspStatsNg::js_log_sum_exp` fallback if needed)
  waic_obj <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(.proc_suppress_known_warnings(loo::waic(log_lik)),
                                     single_core = TRUE, null_device = TRUE),
    error = function(e) NULL
  )
  if (!is.null(waic_obj)) {
    waic_est   <- as.numeric(waic_obj$estimates["waic", "Estimate"])
    waic_se    <- as.numeric(waic_obj$estimates["waic", "SE"])
    n_bad_waic <- as.integer(sum(waic_obj$pointwise[, "p_waic"] > 0.4, na.rm = TRUE))
  } else {
    lppd_i     <- apply(log_lik, 2L, function(col) jaspStatsNg::js_log_sum_exp(col) - log(S))
    p_waic_i   <- apply(log_lik, 2L, jaspStatsNg::js_safe_var)
    elpd_w_i   <- lppd_i - p_waic_i
    waic_est   <- -2.0 * sum(elpd_w_i)
    waic_se    <- 2.0 * sqrt(N * jaspStatsNg::js_safe_var(elpd_w_i))
    n_bad_waic <- as.integer(sum(p_waic_i > 0.4, na.rm = TRUE))
  }

  # 2. PSIS-LOO via `loo::loo` (single-core guarded; shift-safe relative_eff fallback via `jb_mcmc_diagnostics`)
  r_eff <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      suppressWarnings(loo::relative_eff(exp(log_lik), chain_id = chain_id, cores = 1L)),
      single_core = TRUE, null_device = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(r_eff) || any(!is.finite(r_eff))) {
    ll_shifted <- sweep(log_lik, 2L, apply(log_lik, 2L, max), "-")
    r_eff <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        suppressWarnings(loo::relative_eff(exp(ll_shifted), chain_id = chain_id, cores = 1L)),
        single_core = TRUE, null_device = TRUE
      ),
      error = function(e) {
        vapply(seq_len(N), function(i) {
          mat <- matrix(exp(ll_shifted[, i]), nrow = n_iter, ncol = n_chains)
          ess <- tryCatch(jaspBayesNg::jb_mcmc_diagnostics(mat, max_lag = 0L)$summary$ess[1L], error = function(e2) NA_real_)
          if (is.finite(ess) && ess > 0) ess / S else 1.0
        }, numeric(1L))
      }
    )
    if (any(!is.finite(r_eff))) r_eff <- NA
  }

  loo_obj <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      .proc_suppress_known_warnings(loo::loo(log_lik, r_eff = r_eff, cores = 1L)),
      single_core = TRUE, null_device = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(loo_obj)) return(list(valid = FALSE))

  elpd_loo_i <- as.numeric(loo_obj$pointwise[, "elpd_loo"])
  list(
    valid        = TRUE,
    n_obs        = N,
    waic_est     = waic_est,
    waic_se      = waic_se,
    n_bad_waic   = n_bad_waic,
    loo_est      = as.numeric(loo_obj$estimates["looic", "Estimate"]),
    loo_se       = as.numeric(loo_obj$estimates["looic", "SE"]),
    n_bad_loo    = as.integer(sum(as.numeric(loo_obj$diagnostics$pareto_k) > 0.7, na.rm = TRUE)),
    elpd_loo_vec = elpd_loo_i,
    elpd_loo_sum = sum(elpd_loo_i)
  )
}

.proc_compare_loo_models <- function(loo_list) {
  # Exact equivalent of `loo::loo_compare()` on CAS-cached pointwise `elpd_loo_vec`
  k <- length(loo_list)
  best_i <- which.max(vapply(loo_list, function(x) x$elpd_loo_sum, numeric(1L)))
  best_vec <- loo_list[[best_i]]$elpd_loo_vec
  N <- length(best_vec)

  elpd_diff <- numeric(k)
  se_diff   <- numeric(k)
  ratio     <- rep(NA_real_, k)

  for (i in seq_len(k)) {
    if (i == best_i) next
    d <- loo_list[[i]]$elpd_loo_vec - best_vec
    elpd_diff[i] <- sum(d)
    se_diff[i]   <- sqrt(N * jaspStatsNg::js_safe_var(d))
    r <- abs(elpd_diff[i] / se_diff[i])
    ratio[i] <- if (is.finite(r)) r else NA_real_
  }
  list(elpd_diff = elpd_diff, se_diff = se_diff, ratio = ratio)
}

# ── Prior Construction & Posterior Monitoring Helpers ─────────────────────────

.proc_bayes_get_priors <- function(prior_cfg) {
  blavaan::dpriors(
    nu   = sprintf("normal(%s,%s)", prior_cfg$nu_mu, prior_cfg$nu_sigma),
    beta = sprintf("normal(%s,%s)", prior_cfg$beta_mu, prior_cfg$beta_sigma),
    psi  = sprintf("gamma(%s,%s)[sd]", prior_cfg$psi_alpha, prior_cfg$psi_beta),
    rho  = sprintf("beta(%s,%s)", prior_cfg$rho_alpha, prior_cfg$rho_beta)
  )
}

.proc_bayes_compute_defined_draws <- function(mcmc_array, par_table) {
  def_rows <- par_table[par_table$op == ":=", , drop = FALSE]
  if (nrow(def_rows) == 0L) return(NULL)
  reg_rows <- par_table[par_table$op == "~", , drop = FALSE]

  n_iter <- dim(mcmc_array)[1L]
  n_chains <- dim(mcmc_array)[2L]
  pnames <- dimnames(mcmc_array)[[3L]]

  env_draws <- new.env(parent = baseenv())
  for (i in seq_len(nrow(reg_rows))) {
    lbl <- reg_rows$label[i]
    px  <- reg_rows$pxnames[i]
    if (!is.na(lbl) && nzchar(lbl)) {
      env_draws[[lbl]] <- if (!is.na(px) && px %in% pnames) {
        mcmc_array[, , px, drop = TRUE]
      } else {
        matrix(as.numeric(reg_rows$est[i]), nrow = n_iter, ncol = n_chains)
      }
    }
  }

  out <- array(NA_real_, dim = c(n_iter, n_chains, nrow(def_rows)),
               dimnames = list(NULL, NULL, def_rows$lhs))
  for (i in seq_len(nrow(def_rows))) {
    val <- eval(str2lang(def_rows$rhs[i]), envir = env_draws)
    if (length(val) == 1L) val <- matrix(as.numeric(val), nrow = n_iter, ncol = n_chains)
    out[, , i] <- as.numeric(val)
  }
  out
}

.proc_bayes_monitor_table <- function(draws_array, param_keys, par_table, ci_level) {
  ci_probs <- c((1.0 - ci_level) / 2.0, 1.0 - (1.0 - ci_level) / 2.0)
  n_rows <- nrow(par_table)
  res <- data.frame(
    mean = rep(NA_real_, n_rows), median = rep(NA_real_, n_rows), sd = rep(NA_real_, n_rows),
    ci_lower = rep(NA_real_, n_rows), ci_upper = rep(NA_real_, n_rows),
    rhat = rep(NA_real_, n_rows), bulk_ess = rep(NA_integer_, n_rows), tail_ess = rep(NA_integer_, n_rows),
    prior = if ("prior" %in% names(par_table)) as.character(par_table$prior) else rep("", n_rows),
    stringsAsFactors = FALSE
  )
  if (n_rows == 0L) return(res)

  avail <- dimnames(draws_array)[[3L]]
  is_est <- !is.na(param_keys) & (param_keys %in% avail) &
    (par_table$op == ":=" | par_table$free > 0L | par_table$start != par_table$est)

  if (any(is_est)) {
    sub_arr <- draws_array[, , param_keys[is_est], drop = FALSE]
    mon_df <- as.data.frame(.proc_suppress_known_warnings(
      rstan::monitor(sub_arr, probs = c(0.5, ci_probs), warmup = 0, print = FALSE)
    ))
    pct_cols <- grep("%$", names(mon_df), value = TRUE)
    res$mean[is_est]     <- as.numeric(mon_df$mean)
    res$median[is_est]   <- as.numeric(mon_df[["50%"]])
    res$sd[is_est]       <- as.numeric(mon_df$sd)
    res$ci_lower[is_est] <- as.numeric(mon_df[[pct_cols[1L]]])
    res$ci_upper[is_est] <- as.numeric(mon_df[[pct_cols[length(pct_cols)]]])
    res$rhat[is_est]     <- as.numeric(mon_df$Rhat)
    res$bulk_ess[is_est] <- as.integer(round(as.numeric(mon_df$Bulk_ESS)))
    res$tail_ess[is_est] <- as.integer(round(as.numeric(mon_df$Tail_ESS)))
  }

  if (any(!is_est)) {
    res$mean[!is_est]   <- as.numeric(par_table$est[!is_est])
    res$median[!is_est] <- as.numeric(par_table$est[!is_est])
    res$sd[!is_est]     <- 0.0
  }
  res
}

.proc_bayes_diag_footnotes <- function(stan_diag, par_stats) {
  fns <- character(0)
  if (is.null(stan_diag)) return(fns)
  if (isTRUE(stan_diag$divergent > 0L)) {
    fns <- c(fns, sprintf("Warning: Estimates might be biased -- %d divergent transitions after warmup.", stan_diag$divergent))
  }
  if (length(stan_diag$low_bfmi_chains) > 0L) {
    fns <- c(fns, sprintf("Warning: Bayesian Fraction of Missing Information (BFMI) was too low in %d chain(s) -- the posterior distribution was not explored efficiently.", length(stan_diag$low_bfmi_chains)))
  }
  if (isTRUE(stan_diag$max_treedepth > 0L)) {
    fns <- c(fns, sprintf("Warning: The Hamiltonian Monte Carlo procedure might be inefficient -- %d transition(s) exceeded the maximum tree depth.", stan_diag$max_treedepth))
  }

  ess_thresh <- 100.0 * as.numeric(stan_diag$n_chains %||% 1L)
  bulk_vals <- par_stats$bulk_ess[!is.na(par_stats$bulk_ess)]
  tail_vals <- par_stats$tail_ess[!is.na(par_stats$tail_ess)]
  rhat_vals <- par_stats$rhat[!is.na(par_stats$rhat)]

  if (length(bulk_vals) > 0L && (!is.finite(min(bulk_vals)) || min(bulk_vals) < ess_thresh)) {
    fns <- c(fns, sprintf("Warning: Low estimation accuracy for bulk quantities -- the smallest Effective Sample Size (ESS) is %.2f < %.0f.", min(bulk_vals), ess_thresh))
  }
  if (length(tail_vals) > 0L && (!is.finite(min(tail_vals)) || min(tail_vals) < ess_thresh)) {
    fns <- c(fns, sprintf("Warning: Low estimation accuracy for tail quantities -- the smallest Effective Sample Size (ESS) is %.2f < %.0f.", min(tail_vals), ess_thresh))
  }
  if (length(rhat_vals) > 0L) {
    max_r <- if (any(is.infinite(rhat_vals))) Inf else max(rhat_vals)
    if (!is.finite(max_r) || max_r > 1.05) {
      fns <- c(fns, sprintf("Warning: Inference possibly unreliable -- MCMC chains might not have converged; the largest R-hat is %.3f > 1.05.", max_r))
    }
  }
  fns
}

.proc_sentence_case <- function(x) {
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) "" else paste0(toupper(substr(s, 1L, 1L)), substring(s, 2L))
  }, character(1L), USE.NAMES = FALSE)
}

# ── Cached Compute Steps (Externalptr-Free Plain R Objects!) ──────────────────

.step_fit_bayesian_model <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(view, dep_tok, cov_toks, fac_toks, alias_map, safe_to_display,
           mod_spec, mcmc_cfg, prior_cfg, probe_cfg) {
    old_fgm <- getOption("future.globals.method.default")
    options(future.globals.method.default = "ordered")
    on.exit(options(future.globals.method.default = old_fgm), add = TRUE)

    prep <- proc_prepare_model_inputs(
      view = view, dep_tok = dep_tok, cov_toks = cov_toks, fac_toks = fac_toks,
      alias_map = alias_map, safe_to_display = safe_to_display, mod_spec = mod_spec,
      mean_centered_moderation = isTRUE(mcmc_cfg$mean_centered_moderation),
      na_action = "listwise", probe_cfg = probe_cfg
    )
    if (!isTRUE(prep$ok) || !isTRUE(prep$do_fit)) return(prep)

    # Required so blavaan::bsem() finds `blavaan()` when namespace is not attached
    blavaan <- blavaan::blavaan
    seed_arg <- if (isTRUE(mcmc_cfg$set_seed)) as.integer(mcmc_cfg$seed) else NULL

    fitted <- jaspNg::jasp_with_sandbox_guards(
      tryCatch(
        .proc_suppress_known_warnings(blavaan::bsem(
          model         = prep$syntax_raw,
          data          = prep$df_fit,
          n.chains      = as.integer(mcmc_cfg$n_chains),
          burnin        = as.integer(mcmc_cfg$burnin),
          sample        = as.integer(mcmc_cfg$samples),
          target        = "stan",
          dp            = .proc_bayes_get_priors(prior_cfg),
          seed          = seed_arg,
          fixed.x       = !isTRUE(mod_spec$independent_covariances),
          auto.cov.y    = FALSE,
          meanstructure = isTRUE(mod_spec$intercepts)
        )),
        error = function(e) structure(conditionMessage(e), class = "proc_model_error")
      ),
      single_core = TRUE,
      null_device = TRUE,
      quiet       = TRUE
    )

    if (inherits(fitted, "proc_model_error") || !inherits(fitted, "blavaan")) {
      err_msg <- if (inherits(fitted, "proc_model_error")) as.character(fitted) else "internal blavaan error."
      return(list(ok = FALSE, do_fit = TRUE, error = paste("Estimation failed:", err_msg)))
    }

    # Extract 100% pure-R pointer-free CAS-serializable draws (ZERO stanfit retained!)
    pt <- as.data.frame(lavaan::parameterTable(fitted), stringsAsFactors = FALSE)
    sf <- fitted@external$mcmcout
    keep_px <- unique(stats::na.omit(as.character(pt$pxnames)))
    keep_px <- keep_px[nzchar(keep_px)]
    mcmc_arr <- if (length(keep_px) > 0L) {
      tryCatch(
        jaspBayesNg::jb_extract_draws_array(sf, pars = keep_px),
        error = function(e) jaspBayesNg::jb_extract_draws_array(sf)[, , character(0), drop = FALSE]
      )
    } else {
      jaspBayesNg::jb_extract_draws_array(sf)[, , character(0), drop = FALSE]
    }
    def_arr <- .proc_bayes_compute_defined_draws(mcmc_arr, pt)

    stan_diag <- list(
      divergent       = as.integer(rstan::get_num_divergent(sf)),
      low_bfmi_chains = as.integer(rstan::get_low_bfmi_chains(sf)),
      max_treedepth   = as.integer(rstan::get_num_max_treedepth(sf)),
      n_chains        = as.integer(mcmc_cfg$n_chains)
    )

    ll_mat <- tryCatch({
      lavopt <- blavaan::blavInspect(fitted, "Options")
      if (identical(lavopt$target, "stan") && isTRUE(blavaan::blavInspect(fitted, "meanstructure"))) {
        loo::extract_log_lik(sf)
      } else {
        blavaan:::case_lls(sf, blavaan:::make_mcmc(sf), fitted)
      }
    }, error = function(e) {
      tryCatch(loo::extract_log_lik(sf), error = function(e2) NULL)
    })
    waic_loo <- .proc_compute_waic_and_loo(ll_mat, n_chains = as.integer(mcmc_cfg$n_chains))

    bic_val  <- tryCatch(as.numeric(lavaan::fitMeasures(fitted, "bic")), error = function(e) NA_real_)
    ppp_val  <- tryCatch(as.numeric(fitted@test[[2L]]$stat), error = function(e) NA_real_)
    nobs     <- as.integer(lavaan::lavInspect(fitted, "nobs"))
    what_mod <- if (isTRUE(fitted@Options[["fixed.x"]])) "ov.nox" else "ov"
    modeled_vars <- sort(lavaan::lavNames(fitted, what_mod))
    case_idx <- as.integer(lavaan::lavInspect(fitted, "case.idx"))

    dat_mat <- lavaan::lavInspect(fitted, "data")
    if (!is.matrix(dat_mat)) dat_mat <- as.matrix(dat_mat)
    rids_fit <- if (length(case_idx) == nrow(dat_mat)) prep$row_ids[case_idx] else seq.int(0L, length.out = nrow(dat_mat))

    list(
      ok                 = TRUE,
      do_fit             = TRUE,
      par_table          = pt,
      mcmc_array         = mcmc_arr,
      def_array          = def_arr,
      stan_diag          = stan_diag,
      waic_loo           = waic_loo,
      bic                = bic_val,
      ppp                = ppp_val,
      nobs               = nobs,
      hayes_number       = prep$hayes_number,
      modeled_vars       = modeled_vars,
      case_idx           = case_idx,
      data_mat           = dat_mat,
      row_ids_fit        = rids_fit,
      residuals_by_dep   = tryCatch(.proc_compute_classic_residuals(fitted, prep$row_ids), error = function(e) list()),
      syntax_raw         = prep$syntax_raw,
      syntax_display     = prep$syntax_display,
      conceptual_layout  = proc_extract_plot_layout(prep$graph, prep$rcg, pt, safe_to_display, prep$fac_meta, type = "conceptual"),
      statistical_layout = proc_extract_plot_layout(prep$graph, prep$rcg, pt, safe_to_display, prep$fac_meta, type = "statistical"),
      fac_meta           = prep$fac_meta
    )
  }

.step_bayes_std_residuals <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(fit_res, dep_safe, ci_level = NULL) {
    pt <- fit_res$par_table
    dat <- fit_res$data_mat
    arr <- fit_res$mcmc_array
    n_draws <- dim(arr)[1L] * dim(arr)[2L]
    pnames <- dimnames(arr)[[3L]]

    draws_mat <- matrix(as.numeric(arr), nrow = n_draws, ncol = length(pnames))
    colnames(draws_mat) <- pnames

    par_draws <- function(row_idxs) {
      matrix(vapply(row_idxs, function(r) {
        px <- pt$pxnames[r]
        if (is.na(px) || !(px %in% pnames)) rep(as.numeric(pt$est[r]), n_draws) else draws_mat[, px]
      }, numeric(n_draws)), nrow = n_draws)
    }

    reg_rows <- which(pt$lhs == dep_safe & pt$op == "~")
    preds <- dat[, pt$rhs[reg_rows], drop = FALSE]
    beta <- par_draws(reg_rows)
    int_row <- which(pt$lhs == dep_safe & pt$op == "~1")
    intercept <- if (length(int_row) == 0L) {
      mean(dat[, dep_safe], na.rm = TRUE) - drop(beta %*% colMeans(preds, na.rm = TRUE))
    } else {
      drop(par_draws(int_row[1L]))
    }

    var_row <- which(pt$lhs == dep_safe & pt$op == "~~" & pt$rhs == dep_safe)[1L]
    res_sd <- sqrt(pmax(drop(par_draws(var_row)), 1e-12))

    complete <- which(stats::complete.cases(dat[, dep_safe], preds))
    blocks <- split(complete, ceiling(seq_along(complete) / 1000L))

    parts <- lapply(blocks, function(obs) {
      pred <- preds[obs, , drop = FALSE] %*% t(beta) + rep(intercept, each = length(obs))
      std_m <- (dat[obs, dep_safe] - pred) / rep(res_sd, each = length(obs))
      df_b <- data.frame(mean = rowMeans(std_m), row_id = as.integer(fit_res$row_ids_fit[obs]))
      if (!is.null(ci_level)) {
        bnds <- apply(std_m, 1L, jaspBayesNg::jb_equal_tailed_interval, prob = ci_level)
        df_b$lower <- as.numeric(bnds[1L, ])
        df_b$upper <- as.numeric(bnds[2L, ])
      }
      df_b
    })
    do.call(rbind, unname(parts))
  }

# ── Bayesian Parameter Table Builders ─────────────────────────────────────────

.proc_bayes_stat_cols <- function(opts) {
  ci_lbl <- sprintf("%g%% Credible Interval", round(opts$ci_level * 100, 2))
  list(
    jaspNg::jasp_col("mean",     "Mean",       "number", overtitle = "Posterior"),
    jaspNg::jasp_col("median",   "Median",     "number", overtitle = "Posterior"),
    jaspNg::jasp_col("sd",       "SD",         "number", overtitle = "Posterior"),
    jaspNg::jasp_col("ci_lower", "Lower",      "number", overtitle = ci_lbl),
    jaspNg::jasp_col("ci_upper", "Upper",      "number", overtitle = ci_lbl),
    jaspNg::jasp_col("rhat",     "R-hat",      "number"),
    jaspNg::jasp_col("bulk_ess", "ESS (bulk)", "int"),
    jaspNg::jasp_col("tail_ess", "ESS (tail)", "int")
  )
}

.proc_bayes_fill_stat_row <- function(row_list, ps_row) {
  row_list <- .proc_set_cell(row_list, "mean",     jaspNg::jasp_cell_num(ps_row$mean))
  row_list <- .proc_set_cell(row_list, "median",   jaspNg::jasp_cell_num(ps_row$median))
  row_list <- .proc_set_cell(row_list, "sd",       jaspNg::jasp_cell_num(ps_row$sd))
  row_list <- .proc_set_cell(row_list, "ci_lower", jaspNg::jasp_cell_num(ps_row$ci_lower))
  row_list <- .proc_set_cell(row_list, "ci_upper", jaspNg::jasp_cell_num(ps_row$ci_upper))
  row_list <- .proc_set_cell(row_list, "rhat",     jaspNg::jasp_cell_num(ps_row$rhat))
  row_list <- .proc_set_cell(row_list, "bulk_ess", jaspNg::jasp_cell_int(ps_row$bulk_ess))
  .proc_set_cell(row_list, "tail_ess", jaspNg::jasp_cell_int(ps_row$tail_ess))
}

.proc_build_bayes_model_tables <- function(fit_res, mod_opt, model_idx, model_name, opts, safe_to_display) {
  nodes <- list()
  id_prefix <- paste0("bparams/m", model_idx)

  if (!isTRUE(fit_res$ok)) {
    nodes[[1L]] <- jaspNg::jasp_report()$callout(
      id      = paste0(id_prefix, "_error"),
      title   = model_name,
      content = fit_res$error %||% "Estimation failed.",
      level   = "error"
    )
    return(nodes)
  }
  if (!isTRUE(fit_res$do_fit)) return(nodes)

  pt <- fit_res$par_table
  fac_meta <- fit_res$fac_meta
  mcmc_arr <- fit_res$mcmc_array
  def_arr <- fit_res$def_array
  stat_cols <- .proc_bayes_stat_cols(opts)

  # 1. Path coefficients table
  if (isTRUE(mod_opt$path_coefficients)) {
    ops <- if (isTRUE(mod_opt$intercepts)) c("~1", "~") else "~"
    sub <- pt[pt$op %in% ops, , drop = FALSE]
    if (nrow(sub) > 0L) {
      sub$rhs[sub$op == "~1"] <- "(Intercept)"
      sub <- sub[order(sub$op, decreasing = TRUE), , drop = FALSE]
    }
    ps <- .proc_bayes_monitor_table(mcmc_arr, sub$pxnames, sub, opts$ci_level)
    fns <- .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
    if (isTRUE(opts$mean_centered_moderation)) {
      fns <- c("Moderation effect estimates are based on mean-centered variables.", fns)
    }
    extra_cols <- if (isTRUE(opts$prior_distributions)) list(jaspNg::jasp_col("prior", "Prior", "string")) else list()
    nodes[[length(nodes) + 1L]] <- .proc_build_pair_table(
      sub = sub, op_symbol = "\u2192", stat_cols = stat_cols,
      fill_row_fn = function(entry, ri) {
        entry <- .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE])
        if (isTRUE(opts$prior_distributions)) entry$prior <- .proc_sentence_case(ps$prior[ri])
        entry
      },
      id = paste0(id_prefix, "_path_coefs"), title = "Path coefficients",
      safe_to_display = safe_to_display, fac_meta = fac_meta,
      include_label = isTRUE(opts$parameter_labels), extra_cols = extra_cols, footnotes = fns
    )
  }

  # Defined effects (`:=`)
  def_pt <- pt[pt$op == ":=", , drop = FALSE]
  def_meta <- if (nrow(def_pt) > 0L) .proc_parse_defined_lhs(def_pt$lhs, safe_to_display, fac_meta) else list()

  # 2. Direct and indirect effects table
  if (isTRUE(mod_opt$mediation_effects) && !is.null(def_arr) && nrow(def_pt) > 0L) {
    keep <- which(vapply(def_meta, function(m) identical(m$kind, "effect"), logical(1L)))
    if (length(keep) > 0L) {
      m_sub <- def_meta[keep]
      ord <- order(vapply(m_sub, function(m) length(m$path_disp), integer(1L)))
      sub <- def_pt[keep[ord], , drop = FALSE]
      m_sub <- m_sub[ord]
      ps <- .proc_bayes_monitor_table(def_arr, sub$lhs, sub, opts$ci_level)
      nodes[[length(nodes) + 1L]] <- .proc_build_effect_path_table(
        sub = sub, m_sub = m_sub, stat_cols = stat_cols,
        fill_row_fn = function(entry, ri) .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE]),
        id = paste0(id_prefix, "_mediation_effects"), title = "Direct and indirect effects",
        opts = opts, safe_to_display = safe_to_display,
        footnotes = .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
      )
    }
  }

  # 3. Total effects table
  if (isTRUE(mod_opt$total_effects) && !is.null(def_arr) && nrow(def_pt) > 0L) {
    keep <- which(vapply(def_meta, function(m) m$kind %in% c("tot", "totInd"), logical(1L)))
    if (length(keep) > 0L) {
      sub <- def_pt[keep, , drop = FALSE]
      m_sub <- def_meta[keep]
      ps <- .proc_bayes_monitor_table(def_arr, sub$lhs, sub, opts$ci_level)
      nodes[[length(nodes) + 1L]] <- .proc_build_total_effects_table(
        sub = sub, m_sub = m_sub, stat_cols = stat_cols,
        fill_row_fn = function(entry, ri) .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE]),
        id = paste0(id_prefix, "_total_effects"), opts = opts, safe_to_display = safe_to_display,
        footnotes = .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
      )
    }
  }

  # 4. Residual covariances table
  if (isTRUE(mod_opt$residual_covariances)) {
    sub <- pt[pt$op == "~~" & pt$free > 0L & pt$start != pt$est, , drop = FALSE]
    ps <- .proc_bayes_monitor_table(mcmc_arr, sub$pxnames, sub, opts$ci_level)
    nodes[[length(nodes) + 1L]] <- .proc_build_pair_table(
      sub = sub, op_symbol = "\u2194", stat_cols = stat_cols,
      fill_row_fn = function(entry, ri) .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE]),
      id = paste0(id_prefix, "_covariances"), title = "Residual covariances",
      safe_to_display = safe_to_display, fac_meta = fac_meta, include_label = FALSE,
      footnotes = .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
    )
  }

  nodes
}

.proc_mcmc_param_section <- function(disp_params, sec_id, sec_title, plot_prefix, width, height, plot_fn) {
  children <- lapply(seq_along(disp_params), function(pi) {
    p_nm <- disp_params[pi]
    jaspNg::jasp_report()$plot(
      id = paste0(plot_prefix, pi), title = p_nm,
      spec_or_chart = plot_fn(p_nm), width = width, height = height
    )
  })
  jaspNg::jasp_report()$section(id = sec_id, title = sec_title, children = children)
}

# ── Main `BayesianProcess` Entry Point ────────────────────────────────────────

#' Bayesian Conditional Process Analysis (`BayesianProcess`).
#' @export
BayesianProcess <- jaspNg::jasp_analysis(
  "BayesianProcess",
  options    = BayesianProcessOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (!proc_is_ready(opts)) {
    cols <- list(
      jaspNg::jasp_col("model",    "", "string"),
      jaspNg::jasp_col("ppp",      "PPP", "number"),
      jaspNg::jasp_col("bic",      "BIC", "number"),
      jaspNg::jasp_col("waic_est", "Estimate", "number", overtitle = "WAIC"),
      jaspNg::jasp_col("waic_se",  "SE", "number", overtitle = "WAIC"),
      jaspNg::jasp_col("loo_est",  "Estimate", "number", overtitle = "LOOIC"),
      jaspNg::jasp_col("loo_se",   "SE", "number", overtitle = "LOOIC"),
      jaspNg::jasp_col("n",        "n", "int")
    )
    report$table(
      "model_summary", "Model summary", columns = cols, rows = list(),
      footnotes = "At least one model is incomplete or no model is specified. Please add at least one model and complete specified models."
    )
    return(report)
  }

  rc <- .proc_prepare_run_context(data, opts)
  mcmc_cfg <- list(
    n_chains                 = as.integer(opts$mcmc_chains),
    burnin                   = as.integer(opts$mcmc_burnin),
    samples                  = as.integer(opts$mcmc_samples),
    set_seed                 = isTRUE(opts$set_seed),
    seed                     = as.integer(opts$seed),
    mean_centered_moderation = isTRUE(opts$mean_centered_moderation)
  )
  prior_cfg <- list(
    nu_mu = opts$nu_prior_mu, nu_sigma = opts$nu_prior_sigma,
    beta_mu = opts$beta_prior_mu, beta_sigma = opts$beta_prior_sigma,
    psi_alpha = opts$psi_prior_alpha, psi_beta = opts$psi_prior_beta,
    rho_alpha = opts$rho_prior_alpha, rho_beta = opts$rho_prior_beta
  )

  # Loop OUTSIDE the cached step for independent models!
  fits <- vector("list", rc$n_models)
  for (i in seq_len(rc$n_models)) {
    jaspNg::jasp_check_cancelled()
    mod_i <- rc$models[[i]]
    mod_cols <- unique(c(opts$dependent, opts$covariates, opts$factors, proc_collect_model_columns(opts, mod_i)))
    fits[[i]] <- .step_fit_bayesian_model(
      view            = data$select(mod_cols),
      dep_tok         = opts$dependent,
      cov_toks        = opts$covariates,
      fac_toks        = opts$factors,
      alias_map       = rc$alias_map,
      safe_to_display = rc$safe_to_display,
      mod_spec        = proc_alias_model_spec(mod_i, rc$alias_map),
      mcmc_cfg        = mcmc_cfg,
      prior_cfg       = prior_cfg,
      probe_cfg       = rc$probe_cfg
    )
  }

  if (all(vapply(fits, function(f) !isTRUE(f$ok), logical(1L)))) {
    jaspNg::jasp_validation_error(fits[[1L]]$error %||% "Estimation failed because of an internal error.")
  }

  # 1. Bayesian Model Summary Table
  valid_fit_idx <- which(vapply(fits, function(f) isTRUE(f$ok) && isTRUE(f$do_fit), logical(1L)))
  loo_valid_mask <- vapply(valid_fit_idx, function(i) isTRUE(fits[[i]]$waic_loo$valid), logical(1L))
  loo_nobs <- vapply(valid_fit_idx[loo_valid_mask], function(i) as.integer(fits[[i]]$waic_loo$n_obs), integer(1L))
  do_loo_compare <- length(loo_nobs) > 1L && all(loo_nobs == loo_nobs[1L])
  loo_cmp <- if (do_loo_compare) .proc_compare_loo_models(lapply(valid_fit_idx[loo_valid_mask], function(i) fits[[i]]$waic_loo)) else NULL

  sum_cols <- list(jaspNg::jasp_col("model", "", "string"))
  if (isTRUE(opts$hayes_number)) sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("hayes_number", "Hayes number", "int")
  sum_cols <- c(sum_cols, list(jaspNg::jasp_col("ppp", "PPP", "number"), jaspNg::jasp_col("bic", "BIC", "number")))
  if (isTRUE(opts$bic_weights)) sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("w_bic", "BIC weight", "number")
  sum_cols <- c(sum_cols, list(
    jaspNg::jasp_col("waic_est", "Estimate", "number", overtitle = "WAIC"),
    jaspNg::jasp_col("waic_se",  "SE", "number", overtitle = "WAIC"),
    jaspNg::jasp_col("loo_est",  "Estimate", "number", overtitle = "LOOIC"),
    jaspNg::jasp_col("loo_se",   "SE", "number", overtitle = "LOOIC")
  ))
  if (do_loo_compare) {
    sum_cols <- c(sum_cols, list(
      jaspNg::jasp_col("elpd_diff",  "ELPD",  "number", overtitle = "LOO Difference"),
      jaspNg::jasp_col("se_diff",    "SE",    "number", overtitle = "LOO Difference"),
      jaspNg::jasp_col("ratio_diff", "Ratio", "number", overtitle = "LOO Difference")
    ))
  }
  sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("n", "n", "int")

  bic_vec <- vapply(valid_fit_idx, function(i) fits[[i]]$bic, numeric(1L))
  w_bic <- if (isTRUE(opts$bic_weights)) jaspStatsNg::js_ic_weights(bic_vec) else NULL

  sum_fns <- character(0)
  if (isTRUE(opts$hayes_number)) sum_fns <- c(sum_fns, "Model configuration number defined by Hayes (2022).")
  if (length(valid_fit_idx) == 0L) {
    sum_fns <- c(sum_fns, "At least one model is incomplete or no model is specified. Please add at least one model and complete specified models.")
  }
  if (length(valid_fit_idx) > 1L && !.proc_models_share_data(fits[valid_fit_idx])) {
    sum_fns <- c(sum_fns, "The models differ in the variables they describe or in the cases used, so their information criteria and log-likelihoods cannot be compared.")
  }
  if (any(!loo_valid_mask)) {
    sum_fns <- c(sum_fns, "WAIC and LOO cannot be calculated if no covariances are estimated for independent variables with missing data.")
  }
  if (any(vapply(valid_fit_idx[loo_valid_mask], function(i) isTRUE(fits[[i]]$waic_loo$n_bad_waic > 0L), logical(1L)))) {
    sum_fns <- c(sum_fns, "Warning: WAIC estimate unreliable -- at least one effective parameter estimate (p_waic) larger than 0.4. We recommend using LOO instead.")
  }
  if (any(vapply(valid_fit_idx[loo_valid_mask], function(i) isTRUE(fits[[i]]$waic_loo$n_bad_loo > 0L), logical(1L)))) {
    sum_fns <- c(sum_fns, "Warning: LOO estimate unreliable -- at least one observation with shape parameter (k) of the generalized Pareto distribution higher than 0.7.")
  }

  cmp_pos <- 0L
  sum_rows <- lapply(seq_along(valid_fit_idx), function(pos) {
    idx <- valid_fit_idx[pos]
    f <- fits[[idx]]
    wl <- f$waic_loo
    r <- list(model = rc$model_names[idx])
    if (isTRUE(opts$hayes_number)) r <- .proc_set_cell(r, "hayes_number", jaspNg::jasp_cell_int(f$hayes_number))
    r <- .proc_set_cell(r, "ppp", jaspNg::jasp_cell_num(f$ppp))
    r <- .proc_set_cell(r, "bic", jaspNg::jasp_cell_num(f$bic))
    if (isTRUE(opts$bic_weights)) r <- .proc_set_cell(r, "w_bic", jaspNg::jasp_cell_num(w_bic[pos]))
    r <- .proc_set_cell(r, "waic_est", jaspNg::jasp_cell_num(if (isTRUE(wl$valid)) wl$waic_est else NA_real_))
    r <- .proc_set_cell(r, "waic_se",  jaspNg::jasp_cell_num(if (isTRUE(wl$valid)) wl$waic_se  else NA_real_))
    r <- .proc_set_cell(r, "loo_est",  jaspNg::jasp_cell_num(if (isTRUE(wl$valid)) wl$loo_est  else NA_real_))
    r <- .proc_set_cell(r, "loo_se",   jaspNg::jasp_cell_num(if (isTRUE(wl$valid)) wl$loo_se   else NA_real_))
    if (do_loo_compare) {
      if (isTRUE(wl$valid)) {
        cmp_pos <<- cmp_pos + 1L
        r <- .proc_set_cell(r, "elpd_diff",  jaspNg::jasp_cell_num(loo_cmp$elpd_diff[cmp_pos]))
        r <- .proc_set_cell(r, "se_diff",    jaspNg::jasp_cell_num(loo_cmp$se_diff[cmp_pos]))
        r <- .proc_set_cell(r, "ratio_diff", jaspNg::jasp_cell_num(loo_cmp$ratio[cmp_pos]))
      } else {
        r <- .proc_set_cell(r, "elpd_diff",  NULL)
        r <- .proc_set_cell(r, "se_diff",    NULL)
        r <- .proc_set_cell(r, "ratio_diff", NULL)
      }
    }
    .proc_set_cell(r, "n", jaspNg::jasp_cell_int(f$nobs))
  })
  report$table("model_summary", "Model summary", columns = sum_cols, rows = sum_rows, footnotes = sum_fns)

  # 2 & 3. Parameter estimates & Path plots (shared builders)
  .proc_append_params_section(
    report, fits, rc$models, rc$model_names, valid_fit_idx, "bparams",
    function(f, m, i, nm) .proc_build_bayes_model_tables(f, m, i, nm, opts, rc$safe_to_display)
  )
  .proc_append_path_plots_section(report, fits, rc$models, rc$model_names, opts)

  # 4. MCMC Diagnostic Plots section (pure `jaspGraphsNg` Vega-Lite v6)
  any_mcmc <- isTRUE(opts$density_plot) || isTRUE(opts$histogram_plot) ||
    isTRUE(opts$trace_plot) || isTRUE(opts$auto_cor_plot) || isTRUE(opts$bivariate_scatter_plot)

  if (any_mcmc && length(valid_fit_idx) > 0L) {
    pal_mcmc <- if (isTRUE(opts$use_color_palette)) opts$color_palette else "gray"
    mcmc_children <- list()

    for (i in valid_fit_idx) {
      f <- fits[[i]]
      pt <- f$par_table
      free_pt <- pt[pt$free > 0L & !is.na(pt$pxnames) & (pt$pxnames %in% dimnames(f$mcmc_array)[[3L]]), , drop = FALSE]
      if (nrow(free_pt) == 0L) next

      disp_params <- make.unique(vapply(seq_len(nrow(free_pt)), function(ri) {
        r <- free_pt[ri, , drop = FALSE]
        if (identical(r$op, "~1")) {
          sprintf("(Intercept) \u2192 %s", proc_decode_safe_term(r$lhs, rc$safe_to_display, f$fac_meta, sep = ":"))
        } else {
          op_s <- if (identical(r$op, "~")) "\u2192" else "\u2194"
          sprintf("%s %s %s",
                  proc_decode_safe_term(r$rhs, rc$safe_to_display, f$fac_meta, sep = ":"),
                  op_s,
                  proc_decode_safe_term(r$lhs, rc$safe_to_display, f$fac_meta, sep = ":"))
        }
      }, character(1L)), sep = " #")

      px_cols <- as.character(free_pt$pxnames)
      chain_mats <- lapply(seq_len(dim(f$mcmc_array)[2L]), function(ch) {
        mat <- f$mcmc_array[, ch, px_cols, drop = FALSE]
        dim(mat) <- c(dim(f$mcmc_array)[1L], length(px_cols))
        colnames(mat) <- disp_params
        mat
      })

      m_sections <- list()
      if (isTRUE(opts$density_plot)) {
        m_sections[[length(m_sections) + 1L]] <- .proc_mcmc_param_section(
          disp_params, paste0("mcmc/m", i, "_density"), "Marginal Density",
          paste0("mcmc/m", i, "_dens_"), 460L, 300L,
          function(p_nm) proc_plot_mcmc_density(chain_mats, p_nm, isTRUE(opts$aggregated_chains), pal_mcmc, isTRUE(opts$legend))
        )
      }
      if (isTRUE(opts$histogram_plot)) {
        m_sections[[length(m_sections) + 1L]] <- .proc_mcmc_param_section(
          disp_params, paste0("mcmc/m", i, "_histogram"), "Marginal Histogram",
          paste0("mcmc/m", i, "_hist_"), 460L, 300L,
          function(p_nm) proc_plot_mcmc_histogram(chain_mats, p_nm, isTRUE(opts$aggregated_chains), pal_mcmc, isTRUE(opts$legend))
        )
      }
      if (isTRUE(opts$trace_plot)) {
        m_sections[[length(m_sections) + 1L]] <- .proc_mcmc_param_section(
          disp_params, paste0("mcmc/m", i, "_trace"), "Trace Plots",
          paste0("mcmc/m", i, "_trace_"), 480L, 280L,
          function(p_nm) proc_plot_mcmc_trace(chain_mats, p_nm, pal_mcmc, isTRUE(opts$legend))
        )
      }
      if (isTRUE(opts$auto_cor_plot)) {
        m_sections[[length(m_sections) + 1L]] <- .proc_mcmc_param_section(
          disp_params, paste0("mcmc/m", i, "_autocor"), "Autocorrelation Plots",
          paste0("mcmc/m", i, "_acf_"), 480L, 300L,
          function(p_nm) proc_plot_mcmc_autocor(chain_mats, p_nm, opts$auto_cor_plot_lags, opts$auto_cor_plot_type, pal_mcmc, isTRUE(opts$legend))
        )
      }
      if (isTRUE(opts$bivariate_scatter_plot) && length(disp_params) >= 2L) {
        biv <- proc_plot_mcmc_bivariate(
          chain_mats, disp_params,
          diag_type     = opts$bivariate_scatter_diagonal_type,
          offdiag_type  = opts$bivariate_scatter_off_diagonal_type,
          color_palette = pal_mcmc
        )
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$plot(
          id = paste0("mcmc/m", i, "_bivariate"), title = "Bivariate Scatter Plot",
          spec_or_chart = biv$spec, width = biv$width, height = biv$height
        )
      }

      if (length(m_sections) > 0L) {
        mcmc_children[[length(mcmc_children) + 1L]] <- jaspNg::jasp_report()$section(
          id = paste0("mcmc/model_", i), title = rc$model_names[i],
          children = m_sections, collapsed_by_default = TRUE
        )
      }
    }
    if (length(mcmc_children) > 0L) report$section("mcmc_plots", "MCMC Plots", mcmc_children)
  }

  # 5 & 6. Residual plots (Bayesian CrI Q-Q) & Lavaan syntax (shared builders)
  .proc_append_residual_plots_section(
    report, fits, rc$models, rc$model_names, rc$safe_to_display,
    function(f, mod_i, v_safe, rdf) {
      ci_lvl <- if (isTRUE(mod_i$qq_plot_ci)) mod_i$qq_plot_ci_level else NULL
      std_b <- .step_bayes_std_residuals(f, v_safe, ci_level = ci_lvl)
      proc_plot_residual_qq_bayes(mean_res = std_b$mean, lower = std_b$lower, upper = std_b$upper, row_ids = std_b$row_id)
    }
  )
  .proc_append_syntax_section(report, fits, rc$model_names, opts)

  report
}
