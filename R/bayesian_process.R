# Bayesian Conditional Process Analysis (`BayesianProcess`) via CRAN `blavaan`
# (Stan NUTS backend, matching Classic `jaspProcess`), with externalptr-free CAS
# caching, pure Vega-Lite v6 path/residual/MCMC plots, and exact WAIC/PSIS-LOO.

# ── Exact WAIC & PSIS-LOO (Primary `loo` + Pure-R Vehtari-Gelman-Gabry Fallback) ─

.proc_logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

.proc_gpdfit_zs <- function(x) {
  # Zhang & Stephens (2009) empirical Bayes GPD estimator (matches `loo::gpdfit`)
  x <- sort(as.numeric(x))
  n <- length(x)
  if (n < 5L || x[n] <= 0) return(list(k = 0.0, sigma = 1e-6))
  m <- 30L + floor(sqrt(n))
  x_star <- x[max(1L, floor(n / 4 + 0.5))]
  if (!is.finite(x_star) || x_star <= 0) x_star <- max(x[1L], 1e-12)
  prior <- 3.0
  j <- seq_len(m)
  theta <- (1.0 / x[n]) + (1.0 - sqrt(m / (j - 0.5))) / (prior * x_star)
  # Profile log-likelihood over theta
  lx <- vapply(theta, function(th) {
    tx <- 1.0 - th * x
    if (any(tx <= 0)) return(-Inf)
    k_val <- mean(log(tx))
    if (!is.finite(k_val) || k_val == 0) return(-Inf)
    n * (log(-th / k_val) - k_val - 1.0)
  }, numeric(1L))
  ok <- is.finite(lx)
  if (!any(ok)) return(list(k = 0.0, sigma = mean(x)))
  w <- exp(lx[ok] - .proc_logsumexp(lx[ok]))
  th_hat <- sum(theta[ok] * w)
  k_hat <- -mean(log(pmax(1.0 - th_hat * x, 1e-300)))
  sigma_hat <- -k_hat / th_hat
  if (!is.finite(k_hat)) k_hat <- 0.0
  if (!is.finite(sigma_hat) || sigma_hat <= 0) sigma_hat <- mean(x)
  # Vehtari-Gelman-Gabry weak prior regularization on k_hat
  k_reg <- (n * k_hat + 10.0 * 0.5) / (n + 10.0)
  list(k = k_reg, sigma = sigma_hat)
}

.proc_compute_waic_and_loo <- function(log_lik, n_chains) {
  if (!is.matrix(log_lik) || nrow(log_lik) == 0L || ncol(log_lik) == 0L || any(!is.finite(log_lik))) {
    return(list(valid = FALSE))
  }
  S <- nrow(log_lik)
  N <- ncol(log_lik)
  n_iter <- as.integer(S / n_chains)
  chain_id <- rep(seq_len(n_chains), each = n_iter)

  # 1. WAIC (use `loo::waic` primarily; exact fallback if needed)
  waic_obj <- tryCatch(.proc_suppress_known_warnings(loo::waic(log_lik)), error = function(e) NULL)
  if (!is.null(waic_obj)) {
    waic_est <- as.numeric(waic_obj$estimates["waic", "Estimate"])
    waic_se  <- as.numeric(waic_obj$estimates["waic", "SE"])
    n_bad_waic <- as.integer(sum(waic_obj$pointwise[, "p_waic"] > 0.4, na.rm = TRUE))
  } else {
    lppd_i <- apply(log_lik, 2L, function(col) .proc_logsumexp(col) - log(S))
    p_waic_i <- apply(log_lik, 2L, stats::var)
    elpd_w_i <- lppd_i - p_waic_i
    waic_est <- -2.0 * sum(elpd_w_i)
    waic_se  <- 2.0 * sqrt(N * stats::var(elpd_w_i))
    n_bad_waic <- as.integer(sum(p_waic_i > 0.4, na.rm = TRUE))
  }

  # 2. PSIS-LOO (use `loo::loo` primarily; exact Vehtari-Gelman-Gabry fallback when checkmate/posterior unavailable)
  loo_obj <- tryCatch({
    r_eff <- suppressWarnings(loo::relative_eff(exp(log_lik), chain_id = chain_id))
    .proc_suppress_known_warnings(loo::loo(log_lik, r_eff = r_eff))
  }, error = function(e) NULL)

  if (!is.null(loo_obj)) {
    loo_est <- as.numeric(loo_obj$estimates["looic", "Estimate"])
    loo_se  <- as.numeric(loo_obj$estimates["looic", "SE"])
    elpd_loo_i <- as.numeric(loo_obj$pointwise[, "elpd_loo"])
    pareto_k <- as.numeric(loo_obj$diagnostics$pareto_k)
    n_bad_loo <- as.integer(sum(pareto_k > 0.7, na.rm = TRUE))
  } else {
    elpd_loo_i <- numeric(N)
    pareto_k <- numeric(N)
    for (i in seq_len(N)) {
      ll_i <- log_lik[, i]
      # Relative efficiency of likelihood draws via rstan::ess_bulk (fallback coda::effectiveSize)
      lik_i <- exp(ll_i - max(ll_i))
      r_eff_i <- tryCatch({
        mat <- matrix(lik_i, nrow = n_iter, ncol = n_chains)
        as.numeric(rstan::ess_bulk(mat)) / S
      }, error = function(e) {
        ml <- coda::mcmc.list(lapply(seq_len(n_chains), function(ch) {
          idx <- ((ch - 1L) * n_iter + 1L):(ch * n_iter)
          coda::mcmc(lik_i[idx])
        }))
        as.numeric(coda::effectiveSize(ml)) / S
      })
      if (!is.finite(r_eff_i) || r_eff_i <= 0) r_eff_i <- 1.0

      lw <- -ll_i
      lw_max <- max(lw)
      lw_s <- lw - lw_max
      ord <- order(lw_s)
      lw_sorted <- lw_s[ord]

      M <- as.integer(min(floor(0.2 * S), ceiling(3.0 * sqrt(S / r_eff_i))))
      M <- max(5L, min(M, S - 2L))
      cutoff <- lw_sorted[S - M]
      tail_idx <- (S - M + 1L):S
      # Shift by cutoff before expm1 for numerical stability even when cutoff << 0
      excess <- expm1(lw_sorted[tail_idx] - cutoff)
      excess <- pmax(excess, 1e-300)

      gpd <- .proc_gpdfit_zs(excess)
      pareto_k[i] <- gpd$k

      # Replace upper M weights with GPD expected order-statistic quantiles
      p_tail <- (seq_len(M) - 0.5) / M
      q_excess <- if (abs(gpd$k) < 1e-6) {
        -gpd$sigma * log(1.0 - p_tail)
      } else {
        gpd$sigma * ((1.0 - p_tail)^(-gpd$k) - 1.0) / gpd$k
      }
      lw_tail_new <- cutoff + log1p(pmax(q_excess, 0.0))
      # Truncate smoothed log-weights at max raw log-weight (0.0) for stability
      lw_tail_new <- pmin(lw_tail_new, 0.0)

      lw_smooth <- lw_sorted
      lw_smooth[tail_idx] <- lw_tail_new
      # Map back to original draw order
      lw_orig <- numeric(S)
      lw_orig[ord] <- lw_smooth
      elpd_loo_i[i] <- .proc_logsumexp(lw_orig + ll_i) - .proc_logsumexp(lw_orig)
    }
    loo_est <- -2.0 * sum(elpd_loo_i)
    loo_se  <- 2.0 * sqrt(N * stats::var(elpd_loo_i))
    n_bad_loo <- as.integer(sum(pareto_k > 0.7, na.rm = TRUE))
  }

  list(
    valid        = TRUE,
    n_obs        = N,
    waic_est     = waic_est,
    waic_se      = waic_se,
    n_bad_waic   = n_bad_waic,
    loo_est      = loo_est,
    loo_se       = loo_se,
    n_bad_loo    = n_bad_loo,
    elpd_loo_vec = elpd_loo_i,
    elpd_loo_sum = sum(elpd_loo_i)
  )
}

.proc_compare_loo_models <- function(loo_list) {
  # Exact equivalent of `loo::loo_compare()` on pointwise `elpd_loo_vec`
  k <- length(loo_list)
  totals <- vapply(loo_list, function(x) x$elpd_loo_sum, numeric(1L))
  best_i <- which.max(totals)
  best_vec <- loo_list[[best_i]]$elpd_loo_vec
  N <- length(best_vec)

  elpd_diff <- numeric(k)
  se_diff   <- numeric(k)
  ratio     <- rep(NA_real_, k)

  for (i in seq_len(k)) {
    if (i == best_i) {
      elpd_diff[i] <- 0.0
      se_diff[i]   <- 0.0
      ratio[i]     <- NA_real_
    } else {
      d <- loo_list[[i]]$elpd_loo_vec - best_vec
      elpd_diff[i] <- sum(d)
      se_diff[i]   <- sqrt(N * stats::var(d))
      r <- abs(elpd_diff[i] / se_diff[i])
      ratio[i] <- if (is.finite(r)) r else NA_real_
    }
  }
  list(elpd_diff = elpd_diff, se_diff = se_diff, ratio = ratio)
}

# ── Prior Construction & Posterior Monitoring Helpers ─────────────────────────

.proc_bayes_get_priors <- function(prior_cfg) {
  nu_p   <- sprintf("normal(%s,%s)", prior_cfg$nu_mu, prior_cfg$nu_sigma)
  beta_p <- sprintf("normal(%s,%s)", prior_cfg$beta_mu, prior_cfg$beta_sigma)
  psi_p  <- sprintf("gamma(%s,%s)[sd]", prior_cfg$psi_alpha, prior_cfg$psi_beta)
  rho_p  <- sprintf("beta(%s,%s)", prior_cfg$rho_alpha, prior_cfg$rho_beta)
  blavaan::dpriors(nu = nu_p, beta = beta_p, psi = psi_p, rho = rho_p)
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
      if (!is.na(px) && px %in% pnames) {
        env_draws[[lbl]] <- mcmc_array[, , px, drop = TRUE]
      } else {
        env_draws[[lbl]] <- matrix(as.numeric(reg_rows$est[i]), nrow = n_iter, ncol = n_chains)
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
    mean     = rep(NA_real_, n_rows),
    median   = rep(NA_real_, n_rows),
    sd       = rep(NA_real_, n_rows),
    ci_lower = rep(NA_real_, n_rows),
    ci_upper = rep(NA_real_, n_rows),
    rhat     = rep(NA_real_, n_rows),
    bulk_ess = rep(NA_integer_, n_rows),
    tail_ess = rep(NA_integer_, n_rows),
    prior    = if ("prior" %in% names(par_table)) as.character(par_table$prior) else rep("", n_rows),
    stringsAsFactors = FALSE
  )
  if (n_rows == 0L) return(res)

  avail <- dimnames(draws_array)[[3L]]
  is_est <- !is.na(param_keys) & (param_keys %in% avail) &
    (par_table$op == ":=" | par_table$free > 0L | par_table$start != par_table$est)

  if (any(is_est)) {
    sub_keys <- param_keys[is_est]
    sub_arr <- draws_array[, , sub_keys, drop = FALSE]
    mon <- .proc_suppress_known_warnings(
      rstan::monitor(sub_arr, probs = c(0.5, ci_probs), warmup = 0, print = FALSE)
    )
    mon_df <- as.data.frame(mon)
    # Identify the exact lower & upper quantile column names produced by rstan::monitor
    pct_cols <- grep("%$", names(mon_df), value = TRUE)
    # probs = c(0.5, lo, hi) -> monitor sorts quantile columns ascending: lo, 50%, hi
    lo_col <- pct_cols[1L]
    med_col <- "50%"
    hi_col <- pct_cols[length(pct_cols)]

    res$mean[is_est]     <- as.numeric(mon_df$mean)
    res$median[is_est]   <- as.numeric(mon_df[[med_col]])
    res$sd[is_est]       <- as.numeric(mon_df$sd)
    res$ci_lower[is_est] <- as.numeric(mon_df[[lo_col]])
    res$ci_upper[is_est] <- as.numeric(mon_df[[hi_col]])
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
    fns <- c(fns, sprintf(
      "Warning: Estimates might be biased -- %d divergent transitions after warmup.",
      stan_diag$divergent
    ))
  }
  if (length(stan_diag$low_bfmi_chains) > 0L) {
    fns <- c(fns, sprintf(
      "Warning: Bayesian Fraction of Missing Information (BFMI) was too low in %d chain(s) -- the posterior distribution was not explored efficiently.",
      length(stan_diag$low_bfmi_chains)
    ))
  }
  if (isTRUE(stan_diag$max_treedepth > 0L)) {
    fns <- c(fns, sprintf(
      "Warning: The Hamiltonian Monte Carlo procedure might be inefficient -- %d transition(s) exceeded the maximum tree depth.",
      stan_diag$max_treedepth
    ))
  }

  ess_thresh <- 100.0 * as.numeric(stan_diag$n_chains %||% 1L)
  bulk_vals <- par_stats$bulk_ess[!is.na(par_stats$bulk_ess)]
  tail_vals <- par_stats$tail_ess[!is.na(par_stats$tail_ess)]
  rhat_vals <- par_stats$rhat[!is.na(par_stats$rhat)]

  if (length(bulk_vals) > 0L) {
    min_b <- min(bulk_vals)
    if (!is.finite(min_b) || min_b < ess_thresh) {
      fns <- c(fns, sprintf(
        "Warning: Low estimation accuracy for bulk quantities -- the smallest Effective Sample Size (ESS) is %.2f < %.0f.",
        min_b, ess_thresh
      ))
    }
  }
  if (length(tail_vals) > 0L) {
    min_t <- min(tail_vals)
    if (!is.finite(min_t) || min_t < ess_thresh) {
      fns <- c(fns, sprintf(
        "Warning: Low estimation accuracy for tail quantities -- the smallest Effective Sample Size (ESS) is %.2f < %.0f.",
        min_t, ess_thresh
      ))
    }
  }
  if (length(rhat_vals) > 0L) {
    max_r <- if (any(is.infinite(rhat_vals))) Inf else max(rhat_vals)
    if (!is.finite(max_r) || max_r > 1.05) {
      fns <- c(fns, sprintf(
        "Warning: Inference possibly unreliable -- MCMC chains might not have converged; the largest R-hat is %.3f > 1.05.",
        max_r
      ))
    }
  }
  fns
}

.proc_sentence_case <- function(x) {
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return("")
    paste0(toupper(substr(s, 1L, 1L)), substring(s, 2L))
  }, character(1L), USE.NAMES = FALSE)
}

# ── Cached Compute Steps (Externalptr-Free Plain R Objects!) ──────────────────

.step_fit_bayesian_model <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(view, dep_tok, cov_toks, fac_toks, alias_map, safe_to_display,
           mod_spec, mcmc_cfg, prior_cfg, probe_cfg) {
    # Guard future.apply option quirk from blavaan
    old_fgm <- getOption("future.globals.method.default")
    options(future.globals.method.default = "ordered")
    on.exit(options(future.globals.method.default = old_fgm), add = TRUE)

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
                       mean_centered_moderation = isTRUE(mcmc_cfg$mean_centered_moderation),
                       na_action = "listwise")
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
        na_action         = "listwise"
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
        ok                 = TRUE,
        do_fit             = FALSE,
        hayes_number       = hayes_num,
        syntax_raw         = syntax_raw,
        syntax_display     = syntax_disp,
        conceptual_layout  = lay_conc,
        statistical_layout = lay_stat,
        fac_meta           = fac_meta
      ))
    }

    # Required so blavaan::bsem() finds `blavaan()` when namespace is not attached
    blavaan <- blavaan::blavaan
    seed_arg <- if (isTRUE(mcmc_cfg$set_seed)) as.integer(mcmc_cfg$seed) else NULL

    fitted <- NULL
    err_msg <- NULL
    invisible(utils::capture.output(
      fitted <- tryCatch(
        .proc_suppress_known_warnings(blavaan::bsem(
          model         = syntax_raw,
          data          = df_fit,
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
        error = function(e) {
          err_msg <<- conditionMessage(e)
          NULL
        }
      )
    ))

    if (is.null(fitted) || !inherits(fitted, "blavaan")) {
      return(list(
        ok     = FALSE,
        do_fit = TRUE,
        error  = paste("Estimation failed:", err_msg %||% "internal blavaan error.")
      ))
    }

    # Extract 100% pure-R CAS-serializable data (ZERO stanfit / externalptr retained!)
    pt <- as.data.frame(lavaan::parameterTable(fitted), stringsAsFactors = FALSE)
    sf <- fitted@external$mcmcout
    full_arr <- as.array(sf)

    # Keep ONLY model parameter slices (drop per-case log_lik/ypred slices to keep CAS tiny!)
    keep_px <- unique(stats::na.omit(as.character(pt$pxnames)))
    keep_px <- intersect(keep_px, dimnames(full_arr)[[3L]])
    mcmc_arr <- full_arr[, , keep_px, drop = FALSE]

    # Compute defined mediation/total effect draws (iter x chains x n_def)
    def_arr <- .proc_bayes_compute_defined_draws(mcmc_arr, pt)

    # Extract Stan HMC diagnostics
    stan_diag <- list(
      divergent       = as.integer(rstan::get_num_divergent(sf)),
      low_bfmi_chains = as.integer(rstan::get_low_bfmi_chains(sf)),
      max_treedepth   = as.integer(rstan::get_num_max_treedepth(sf)),
      n_chains        = as.integer(mcmc_cfg$n_chains)
    )

    # Extract case-wise log-likelihood -> WAIC & PSIS-LOO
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

    bic_val <- tryCatch(as.numeric(lavaan::fitMeasures(fitted, "bic")), error = function(e) NA_real_)
    ppp_val <- tryCatch(as.numeric(fitted@test[[2L]]$stat), error = function(e) NA_real_)
    nobs    <- as.integer(lavaan::lavInspect(fitted, "nobs"))
    what_mod <- if (isTRUE(fitted@Options[["fixed.x"]])) "ov.nox" else "ov"
    modeled_vars <- sort(lavaan::lavNames(fitted, what_mod))
    case_idx <- as.integer(lavaan::lavInspect(fitted, "case.idx"))

    # Pure-R residuals inputs (point residuals + data matrix for Bayesian posterior residual CIs)
    dat_mat <- lavaan::lavInspect(fitted, "data")
    if (!is.matrix(dat_mat)) dat_mat <- as.matrix(dat_mat)
    rids_fit <- if (length(case_idx) == nrow(dat_mat)) row_ids[case_idx] else seq.int(0L, length.out = nrow(dat_mat))
    point_res <- tryCatch(.proc_compute_classic_residuals(fitted, row_ids), error = function(e) list())

    lay_conc <- proc_extract_plot_layout(graph, rcg, pt, safe_to_display, fac_meta, type = "conceptual")
    lay_stat <- proc_extract_plot_layout(graph, rcg, pt, safe_to_display, fac_meta, type = "statistical")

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
      hayes_number       = hayes_num,
      modeled_vars       = modeled_vars,
      case_idx           = case_idx,
      data_mat           = dat_mat,
      row_ids_fit        = rids_fit,
      residuals_by_dep   = point_res,
      syntax_raw         = syntax_raw,
      syntax_display     = syntax_disp,
      conceptual_layout  = lay_conc,
      statistical_layout = lay_stat,
      fac_meta           = fac_meta
    )
  }

.step_bayes_std_residuals <- jaspNg::jasp_step(cache = "auto", version = 1L) %jasp%
  function(fit_res, dep_safe, ci_level = NULL) {
    pt <- fit_res$par_table
    dat <- fit_res$data_mat
    arr <- fit_res$mcmc_array
    n_iter <- dim(arr)[1L]
    n_chains <- dim(arr)[2L]
    n_draws <- n_iter * n_chains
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
    if (length(int_row) == 0L) {
      intercept <- mean(dat[, dep_safe], na.rm = TRUE) - drop(beta %*% colMeans(preds, na.rm = TRUE))
    } else {
      intercept <- drop(par_draws(int_row[1L]))
    }

    var_row <- which(pt$lhs == dep_safe & pt$op == "~~" & pt$rhs == dep_safe)[1L]
    res_sd <- sqrt(pmax(drop(par_draws(var_row)), 1e-12))

    complete <- which(stats::complete.cases(dat[, dep_safe], preds))
    probs <- if (!is.null(ci_level)) c((1.0 - ci_level) / 2.0, (1.0 + ci_level) / 2.0) else NULL
    blocks <- split(complete, ceiling(seq_along(complete) / 1000L))

    parts <- lapply(blocks, function(obs) {
      pred <- preds[obs, , drop = FALSE] %*% t(beta) + rep(intercept, each = length(obs))
      std_m <- (dat[obs, dep_safe] - pred) / rep(res_sd, each = length(obs))
      df_b <- data.frame(
        mean   = rowMeans(std_m),
        row_id = as.integer(fit_res$row_ids_fit[obs])
      )
      if (!is.null(probs)) {
        bnds <- apply(std_m, 1L, stats::quantile, probs = probs, names = FALSE)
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
  row_list$mean     <- as.numeric(ps_row$mean)
  row_list$median   <- as.numeric(ps_row$median)
  row_list$sd       <- as.numeric(ps_row$sd)
  row_list$ci_lower <- as.numeric(ps_row$ci_lower)
  row_list$ci_upper <- as.numeric(ps_row$ci_upper)
  row_list$rhat     <- as.numeric(ps_row$rhat)
  row_list$bulk_ess <- ps_row$bulk_ess
  row_list$tail_ess <- ps_row$tail_ess
  row_list
}

.proc_build_bayes_model_tables <- function(fit_res, mod_opt, model_idx, model_name, opts, safe_to_display) {
  nodes <- list()
  id_prefix <- paste0("bparams/m", model_idx)

  if (!isTRUE(fit_res$ok)) {
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$callout(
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

  # 1. Path coefficients table
  if (isTRUE(mod_opt$path_coefficients)) {
    ops <- if (isTRUE(mod_opt$intercepts)) c("~1", "~") else "~"
    sub <- pt[pt$op %in% ops, , drop = FALSE]
    if (nrow(sub) > 0L) {
      sub$rhs[sub$op == "~1"] <- "(Intercept)"
      sub <- sub[order(sub$op, decreasing = TRUE), , drop = FALSE]
    }
    ps <- .proc_bayes_monitor_table(mcmc_arr, sub$pxnames, sub, opts$ci_level)

    cols <- list(
      jaspNg::jasp_col("lhs", "", "string"),
      jaspNg::jasp_col("op",  "", "string"),
      jaspNg::jasp_col("rhs", "", "string")
    )
    if (isTRUE(opts$parameter_labels)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("label", "Label", "string")
    }
    cols <- c(cols, .proc_bayes_stat_cols(opts))
    if (isTRUE(opts$prior_distributions)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("prior", "Prior", "string")
    }

    rows <- lapply(seq_len(nrow(sub)), function(ri) {
      r <- sub[ri, , drop = FALSE]
      entry <- list(
        lhs = proc_decode_safe_term(r$rhs, safe_to_display, fac_meta, sep = ":"),
        op  = "\u2192",
        rhs = proc_decode_safe_term(r$lhs, safe_to_display, fac_meta, sep = ":")
      )
      if (isTRUE(opts$parameter_labels)) entry$label <- as.character(r$label)
      entry <- .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE])
      if (isTRUE(opts$prior_distributions)) entry$prior <- .proc_sentence_case(ps$prior[ri])
      entry
    })

    fns <- .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
    if (isTRUE(opts$mean_centered_moderation)) {
      fns <- c("Moderation effect estimates are based on mean-centered variables.", fns)
    }
    nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
      id        = paste0(id_prefix, "_path_coefs"),
      title     = "Path coefficients",
      columns   = cols,
      rows      = rows,
      footnotes = fns
    )
  }

  # Defined effects (`:=`)
  def_pt <- pt[pt$op == ":=", , drop = FALSE]
  def_meta <- if (nrow(def_pt) > 0L) .proc_parse_defined_lhs(def_pt$lhs, safe_to_display, fac_meta) else list()

  # 2. Direct and indirect effects table
  if (isTRUE(mod_opt$mediation_effects) && !is.null(def_arr) && nrow(def_pt) > 0L) {
    keep <- which(vapply(def_meta, function(m) identical(m$kind, "effect"), logical(1L)))
    if (length(keep) > 0L) {
      sub <- def_pt[keep, , drop = FALSE]
      m_sub <- def_meta[keep]
      lens <- vapply(m_sub, function(m) length(m$path_disp), integer(1L))
      ord <- order(lens)
      sub <- sub[ord, , drop = FALSE]
      m_sub <- m_sub[ord]
      max_len <- max(lens)

      ps <- .proc_bayes_monitor_table(def_arr, sub$lhs, sub, opts$ci_level)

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
      cols <- c(cols, .proc_bayes_stat_cols(opts))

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
        .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE])
      })

      fns <- .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_mediation_effects"),
        title     = "Direct and indirect effects",
        columns   = cols,
        rows      = rows,
        footnotes = fns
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
      cols <- c(cols, .proc_bayes_stat_cols(opts))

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
        .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE])
      })

      fns <- .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
      nodes[[length(nodes) + 1L]] <- jaspNg::jasp_report()$table(
        id        = paste0(id_prefix, "_total_effects"),
        title     = "Total effects",
        columns   = cols,
        rows      = rows,
        footnotes = fns
      )
    }
  }

  # 4. Residual covariances table
  if (isTRUE(mod_opt$residual_covariances)) {
    sub <- pt[pt$op == "~~" & pt$free > 0L & pt$start != pt$est, , drop = FALSE]
    ps <- .proc_bayes_monitor_table(mcmc_arr, sub$pxnames, sub, opts$ci_level)
    cols <- c(
      list(
        jaspNg::jasp_col("lhs", "", "string"),
        jaspNg::jasp_col("op",  "", "string"),
        jaspNg::jasp_col("rhs", "", "string")
      ),
      .proc_bayes_stat_cols(opts)
    )
    rows <- lapply(seq_len(nrow(sub)), function(ri) {
      r <- sub[ri, , drop = FALSE]
      entry <- list(
        lhs = proc_decode_safe_term(r$rhs, safe_to_display, fac_meta, sep = ":"),
        op  = "\u2194",
        rhs = proc_decode_safe_term(r$lhs, safe_to_display, fac_meta, sep = ":")
      )
      .proc_bayes_fill_stat_row(entry, ps[ri, , drop = FALSE])
    })
    fns <- .proc_bayes_diag_footnotes(fit_res$stan_diag, ps)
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
  mcmc_cfg <- list(
    n_chains                 = as.integer(opts$mcmc_chains),
    burnin                   = as.integer(opts$mcmc_burnin),
    samples                  = as.integer(opts$mcmc_samples),
    set_seed                 = isTRUE(opts$set_seed),
    seed                     = as.integer(opts$seed),
    mean_centered_moderation = isTRUE(opts$mean_centered_moderation)
  )
  prior_cfg <- list(
    nu_mu     = opts$nu_prior_mu,
    nu_sigma  = opts$nu_prior_sigma,
    beta_mu   = opts$beta_prior_mu,
    beta_sigma = opts$beta_prior_sigma,
    psi_alpha = opts$psi_prior_alpha,
    psi_beta  = opts$psi_prior_beta,
    rho_alpha = opts$rho_prior_alpha,
    rho_beta  = opts$rho_prior_beta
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
    fits[[i]] <- .step_fit_bayesian_model(
      view            = view_i,
      dep_tok         = opts$dependent,
      cov_toks        = opts$covariates,
      fac_toks        = opts$factors,
      alias_map       = alias_map,
      safe_to_display = safe_to_display,
      mod_spec        = mod_spec_core,
      mcmc_cfg        = mcmc_cfg,
      prior_cfg       = prior_cfg,
      probe_cfg       = probe_cfg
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

  loo_cmp <- if (do_loo_compare) {
    .proc_compare_loo_models(lapply(valid_fit_idx[loo_valid_mask], function(i) fits[[i]]$waic_loo))
  } else {
    NULL
  }

  sum_cols <- list(jaspNg::jasp_col("model", "", "string"))
  if (isTRUE(opts$hayes_number)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("hayes_number", "Hayes number", "int")
  }
  sum_cols <- c(sum_cols, list(
    jaspNg::jasp_col("ppp", "PPP", "number"),
    jaspNg::jasp_col("bic", "BIC", "number")
  ))
  if (isTRUE(opts$bic_weights)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("w_bic", "BIC weight", "number")
  }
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
  w_bic <- if (isTRUE(opts$bic_weights)) .proc_ic_weights(bic_vec) else NULL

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
    r <- list(model = model_names[idx])
    if (isTRUE(opts$hayes_number)) r$hayes_number <- f$hayes_number
    r$ppp <- f$ppp
    r$bic <- f$bic
    if (isTRUE(opts$bic_weights)) r$w_bic <- w_bic[pos]
    r$waic_est <- if (isTRUE(wl$valid)) wl$waic_est else NA_real_
    r$waic_se  <- if (isTRUE(wl$valid)) wl$waic_se  else NA_real_
    r$loo_est  <- if (isTRUE(wl$valid)) wl$loo_est  else NA_real_
    r$loo_se   <- if (isTRUE(wl$valid)) wl$loo_se   else NA_real_
    if (do_loo_compare) {
      if (isTRUE(wl$valid)) {
        cmp_pos <<- cmp_pos + 1L
        r$elpd_diff  <- loo_cmp$elpd_diff[cmp_pos]
        r$se_diff    <- loo_cmp$se_diff[cmp_pos]
        r$ratio_diff <- loo_cmp$ratio[cmp_pos]
      } else {
        r$elpd_diff <- NA_real_; r$se_diff <- NA_real_; r$ratio_diff <- NA_real_
      }
    }
    r$n <- f$nobs
    r
  })
  report$table("model_summary", "Model summary", columns = sum_cols, rows = sum_rows, footnotes = sum_fns)

  # 2. Parameter estimates section
  par_children <- list()
  if (length(valid_fit_idx) > 0L) {
    par_children[[length(par_children) + 1L]] <- jaspNg::jasp_report()$callout(
      id      = "bparams/causal_assumptions",
      title   = "Important",
      content = "Parameter estimates can only be interpreted as causal effects if all confounding effects are accounted for and if the causal effect directions are correctly specified.",
      level   = "info"
    )
  }
  for (i in seq_len(n_models)) {
    m_nodes <- .proc_build_bayes_model_tables(fits[[i]], models[[i]], i, model_names[i], opts, safe_to_display)
    if (length(m_nodes) > 0L) {
      par_children[[length(par_children) + 1L]] <- jaspNg::jasp_report()$section(
        id       = paste0("bparams/model_", i),
        title    = model_names[i],
        children = m_nodes
      )
    }
  }
  if (length(par_children) > 0L) {
    report$section("parameter_estimates", "Parameter estimates", par_children)
  }

  # 3. Path plots section (pure Vega-Lite v6)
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
        id            = paste0("path_plots/m", i, "_conceptual"),
        title         = "Conceptual path plot",
        spec_or_chart = res_p$spec,
        caption       = res_p$caption,
        width         = res_p$width,
        height        = res_p$height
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
        id            = paste0("path_plots/m", i, "_statistical"),
        title         = "Statistical path plot",
        spec_or_chart = res_p$spec,
        caption       = res_p$caption,
        width         = res_p$width,
        height        = res_p$height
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

  # 4. MCMC Diagnostic Plots section (pure Vega-Lite v6!)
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

      disp_params <- vapply(seq_len(nrow(free_pt)), function(ri) {
        r <- free_pt[ri, , drop = FALSE]
        if (identical(r$op, "~1")) {
          sprintf("(Intercept) \u2192 %s", proc_decode_safe_term(r$lhs, safe_to_display, f$fac_meta, sep = ":"))
        } else {
          op_s <- if (identical(r$op, "~")) "\u2192" else "\u2194"
          sprintf("%s %s %s",
                  proc_decode_safe_term(r$rhs, safe_to_display, f$fac_meta, sep = ":"),
                  op_s,
                  proc_decode_safe_term(r$lhs, safe_to_display, f$fac_meta, sep = ":"))
        }
      }, character(1L))
      disp_params <- make.unique(disp_params, sep = " #")

      # Build list of per-chain matrices with display parameter column names
      n_ch <- dim(f$mcmc_array)[2L]
      px_cols <- as.character(free_pt$pxnames)
      chain_mats <- lapply(seq_len(n_ch), function(ch) {
        mat <- f$mcmc_array[, ch, px_cols, drop = FALSE]
        dim(mat) <- c(dim(f$mcmc_array)[1L], length(px_cols))
        colnames(mat) <- disp_params
        mat
      })

      m_sections <- list()
      if (isTRUE(opts$density_plot)) {
        d_nodes <- lapply(seq_along(disp_params), function(pi) {
          p_nm <- disp_params[pi]
          sp <- proc_plot_mcmc_density(
            chain_mats, p_nm,
            aggregated = isTRUE(opts$aggregated_chains),
            color_palette = pal_mcmc, show_legend = isTRUE(opts$legend)
          )
          jaspNg::jasp_report()$plot(
            id = paste0("mcmc/m", i, "_dens_", pi), title = p_nm,
            spec_or_chart = sp, width = 460L, height = 300L
          )
        })
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$section(
          id = paste0("mcmc/m", i, "_density"), title = "Marginal Density", children = d_nodes
        )
      }
      if (isTRUE(opts$histogram_plot)) {
        h_nodes <- lapply(seq_along(disp_params), function(pi) {
          p_nm <- disp_params[pi]
          sp <- proc_plot_mcmc_histogram(
            chain_mats, p_nm,
            aggregated = isTRUE(opts$aggregated_chains),
            color_palette = pal_mcmc, show_legend = isTRUE(opts$legend)
          )
          jaspNg::jasp_report()$plot(
            id = paste0("mcmc/m", i, "_hist_", pi), title = p_nm,
            spec_or_chart = sp, width = 460L, height = 300L
          )
        })
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$section(
          id = paste0("mcmc/m", i, "_histogram"), title = "Marginal Histogram", children = h_nodes
        )
      }
      if (isTRUE(opts$trace_plot)) {
        t_nodes <- lapply(seq_along(disp_params), function(pi) {
          p_nm <- disp_params[pi]
          sp <- proc_plot_mcmc_trace(
            chain_mats, p_nm,
            color_palette = pal_mcmc, show_legend = isTRUE(opts$legend)
          )
          jaspNg::jasp_report()$plot(
            id = paste0("mcmc/m", i, "_trace_", pi), title = p_nm,
            spec_or_chart = sp, width = 480L, height = 280L
          )
        })
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$section(
          id = paste0("mcmc/m", i, "_trace"), title = "Trace Plots", children = t_nodes
        )
      }
      if (isTRUE(opts$auto_cor_plot)) {
        a_nodes <- lapply(seq_along(disp_params), function(pi) {
          p_nm <- disp_params[pi]
          sp <- proc_plot_mcmc_autocor(
            chain_mats, p_nm,
            max_lags = opts$auto_cor_plot_lags,
            plot_type = opts$auto_cor_plot_type,
            color_palette = pal_mcmc, show_legend = isTRUE(opts$legend)
          )
          jaspNg::jasp_report()$plot(
            id = paste0("mcmc/m", i, "_acf_", pi), title = p_nm,
            spec_or_chart = sp, width = 480L, height = 300L
          )
        })
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$section(
          id = paste0("mcmc/m", i, "_autocor"), title = "Autocorrelation Plots", children = a_nodes
        )
      }
      if (isTRUE(opts$bivariate_scatter_plot) && length(disp_params) >= 2L) {
        biv <- proc_plot_mcmc_bivariate(
          chain_mats, disp_params,
          diag_type    = opts$bivariate_scatter_diagonal_type,
          offdiag_type = opts$bivariate_scatter_off_diagonal_type,
          color_palette = pal_mcmc
        )
        m_sections[[length(m_sections) + 1L]] <- jaspNg::jasp_report()$plot(
          id = paste0("mcmc/m", i, "_bivariate"), title = "Bivariate Scatter Plot",
          spec_or_chart = biv$spec, width = biv$width, height = biv$height
        )
      }

      if (length(m_sections) > 0L) {
        mcmc_children[[length(mcmc_children) + 1L]] <- jaspNg::jasp_report()$section(
          id                   = paste0("mcmc/model_", i),
          title                = model_names[i],
          children             = m_sections,
          collapsed_by_default = TRUE
        )
      }
    }
    if (length(mcmc_children) > 0L) {
      report$section("mcmc_plots", "MCMC Plots", mcmc_children)
    }
  }

  # 5. Residual plots section (pure Vega-Lite v6, with Bayesian CrI Q-Q error bars!)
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
      if (isTRUE(mod_i$residual_qq_plot)) {
        ci_lvl <- if (isTRUE(mod_i$qq_plot_ci)) mod_i$qq_plot_ci_level else NULL
        std_b <- .step_bayes_std_residuals(fits[[i]], v_safe, ci_level = ci_lvl)
        spec_qq <- proc_plot_residual_qq_bayes(
          mean_res = std_b$mean,
          lower    = std_b$lower,
          upper    = std_b$upper,
          row_ids  = std_b$row_id
        )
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

  # 6. Lavaan syntax section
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
