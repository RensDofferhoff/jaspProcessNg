# Process DAG construction, factor dummy & interaction expansion, mean-centering,
# moderator probing, lavaan syntax generation, Hayes configuration recognition,
# standardized estimates, and CAS-safe (externalptr-free) path diagram layouts.

# ── Readiness & Input Validation ──────────────────────────────────────────────

.proc_nonempty_str <- function(x) {
  !is.null(jaspNg::jasp_cell_str(x))
}

proc_model_is_complete <- function(mod) {
  if (identical(mod$input_type, "inputVariables")) {
    rels <- mod$process_relationships
    if (length(rels) == 0L) return(FALSE)
    all(vapply(rels, function(row) {
      indep <- row$process_independent %||% ""
      dep   <- row$process_dependent %||% ""
      ptype <- row$process_type %||% ""
      pvar  <- row$process_variable %||% ""
      nzchar(indep) && nzchar(dep) && nzchar(ptype) && (
        (identical(ptype, "directs") && !nzchar(pvar)) ||
        (!identical(ptype, "directs") && nzchar(pvar))
      )
    }, logical(1L)))
  } else {
    TRUE
  }
}

proc_is_ready <- function(opts) {
  if (!.proc_nonempty_str(opts$dependent)) return(FALSE)
  if (length(opts$covariates) == 0L && length(opts$factors) == 0L) return(FALSE)
  if (length(opts$process_models) == 0L) return(FALSE)
  all(vapply(opts$process_models, proc_model_is_complete, logical(1L)))
}

proc_collect_model_columns <- function(opts, mod = NULL) {
  cols <- c(opts$dependent, opts$covariates, opts$factors)
  models <- if (is.null(mod)) opts$process_models else list(mod)
  for (m in models) {
    if (identical(m$input_type, "inputVariables")) {
      for (r in m$process_relationships) {
        cols <- c(cols, r$process_independent, r$process_dependent, r$process_variable)
      }
    } else {
      cols <- c(
        cols,
        m$model_number_independent,
        m$model_number_mediators,
        m$model_number_moderator_w,
        m$model_number_moderator_z,
        m$model_number_covariates
      )
    }
  }
  cols <- as.character(unlist(cols, use.names = FALSE))
  unique(cols[!is.na(cols) & nzchar(cols)])
}

proc_validate_dataset_inputs <- function(df, dep_safe, cov_safe, fac_safe, safe_to_display,
                                         models_safe) {
  check_vars <- unique(c(dep_safe, cov_safe, fac_safe))
  for (v in check_vars) {
    if (!(v %in% names(df))) next
    n_obs <- sum(!is.na(df[[v]]))
    if (n_obs < 2L) {
      jaspNg::jasp_validation_error(sprintf(
        "Variable '%s' has fewer than 2 non-missing observations.",
        safe_to_display[[v]] %||% v
      ))
    }
  }
  cont_vars <- unique(c(dep_safe, cov_safe))
  for (v in cont_vars) {
    if (!(v %in% names(df))) next
    vv <- jaspStatsNg::js_safe_var(df[[v]], na.rm = TRUE)
    if (is.na(vv) || vv <= 0) {
      jaspNg::jasp_validation_error(sprintf(
        "Variable '%s' has zero variance.",
        safe_to_display[[v]] %||% v
      ))
    }
  }
  # Check that dependent variables in Paths mode are continuous (not factors)
  for (mod in models_safe) {
    if (identical(mod$input_type, "inputVariables")) {
      for (row in mod$process_relationships) {
        if ((row$process_dependent %in% fac_safe) ||
            (row$process_independent %in% fac_safe && identical(row$process_type, "confounders"))) {
          jaspNg::jasp_validation_error("Dependent variables must be continuous.")
        }
      }
    }
  }
  invisible(TRUE)
}

# ── Safe Aliasing & Factor Metadata ───────────────────────────────────────────

proc_build_safe_frame <- function(df_raw, alias_map, safe_to_display, cov_safe, fac_safe, dep_safe) {
  df <- jaspNg::jasp_rename_to_safe(df_raw, alias_map)
  row_ids <- if ("__row_id" %in% names(df)) as.integer(df[["__row_id"]]) else seq.int(0L, length.out = nrow(df))
  df[["__row_id"]] <- NULL

  for (v in unique(c(dep_safe, cov_safe))) {
    if (v %in% names(df)) {
      df[[v]] <- jaspNg::jasp_coerce_numeric(
        df[[v]],
        label     = safe_to_display[[v]] %||% v,
        allow_na  = TRUE,
        allow_inf = FALSE
      )
    }
  }

  fac_meta <- list(
    levels_by_fac     = list(),
    safe_to_orig_lvl  = list(),
    orig_to_safe_lvl  = list(),
    dummy_to_fac      = character(0),
    dummy_to_safe_lvl = character(0),
    dummy_to_orig_lvl = character(0),
    dummy_to_display  = character(0),
    contrasts         = list()
  )

  for (f in unique(fac_safe)) {
    if (!(f %in% names(df))) next
    fac_col <- jaspNg::jasp_to_factor(df[[f]])
    orig_lvls <- jaspNg::jasp_factor_levels(fac_col)
    if (length(orig_lvls) < 2L) {
      jaspNg::jasp_validation_error(sprintf(
        "Categorical predictor '%s' must have at least 2 observed levels.",
        safe_to_display[[f]] %||% f
      ))
    }
    safe_lvls <- paste0("L", seq_along(orig_lvls))
    levels(fac_col) <- safe_lvls
    df[[f]] <- fac_col

    cmat <- stats::contr.treatment(safe_lvls)
    rownames(cmat) <- safe_lvls
    colnames(cmat) <- safe_lvls[-1L]

    fac_meta$levels_by_fac[[f]]    <- orig_lvls
    fac_meta$safe_to_orig_lvl[[f]] <- stats::setNames(orig_lvls, safe_lvls)
    fac_meta$orig_to_safe_lvl[[f]] <- stats::setNames(safe_lvls, orig_lvls)
    fac_meta$contrasts[[f]]        <- cmat

    disp_f <- safe_to_display[[f]] %||% f
    for (k in seq.int(2L, length(safe_lvls))) {
      dname <- paste0(f, safe_lvls[k])
      fac_meta$dummy_to_fac[[dname]]      <- f
      fac_meta$dummy_to_safe_lvl[[dname]] <- safe_lvls[k]
      fac_meta$dummy_to_orig_lvl[[dname]] <- orig_lvls[k]
      fac_meta$dummy_to_display[[dname]]  <- sprintf("%s (%s)", disp_f, orig_lvls[k])
    }
  }

  list(df = df, row_ids = row_ids, fac_meta = fac_meta)
}

proc_alias_model_spec <- function(mod, alias_map) {
  map_one <- function(tok) {
    if (is.null(tok) || length(tok) == 0L || is.na(tok[1L]) || !nzchar(tok[1L])) return("")
    jaspNg::jasp_safe_lookup(alias_map$to_safe, tok[1L], default = tok[1L])
  }
  map_vec <- function(toks) {
    if (is.null(toks) || length(toks) == 0L) return(character(0))
    vapply(as.character(toks), map_one, character(1L), USE.NAMES = FALSE)
  }
  rels <- lapply(mod$process_relationships %||% list(), function(r) {
    list(
      process_dependent   = map_one(r$process_dependent),
      process_independent = map_one(r$process_independent),
      process_type        = as.character(r$process_type %||% "")[1L],
      process_variable    = map_one(r$process_variable)
    )
  })
  list(
    input_type               = as.character(mod$input_type %||% "inputVariables")[1L],
    process_relationships    = rels,
    model_number             = as.integer(mod$model_number %||% 1L),
    model_number_independent = map_one(mod$model_number_independent),
    model_number_mediators   = map_vec(mod$model_number_mediators),
    model_number_moderator_w = map_one(mod$model_number_moderator_w),
    model_number_moderator_z = map_one(mod$model_number_moderator_z),
    model_number_covariates  = map_vec(mod$model_number_covariates),
    independent_covariances  = isTRUE(mod$independent_covariances),
    mediator_covariances     = isTRUE(mod$mediator_covariances),
    dependent_covariances    = isTRUE(mod$dependent_covariances),
    intercepts               = isTRUE(mod$intercepts)
  )
}

proc_decode_safe_term <- function(term, safe_to_display, fac_meta = NULL, sep = ":") {
  if (is.null(term) || length(term) == 0L) return(character(0))
  dec_map <- safe_to_display
  if (!is.null(fac_meta) && length(fac_meta$dummy_to_display) > 0L) {
    dec_map <- c(fac_meta$dummy_to_display, dec_map)
  }
  s <- gsub("__", ":", as.character(term), fixed = TRUE)
  out <- jaspNg::jasp_decode_model_term(s, alias_map = dec_map, sep = sep)
  out[is.na(out)] <- ""
  .proc_decode_placeholder_names(out)
}

proc_decode_syntax_for_display <- function(syntax, safe_to_display, fac_meta = NULL) {
  if (is.null(syntax) || !nzchar(syntax)) return("")
  # Map dummy tokens + base safe aliases longest-first, boundary-safe
  tok_map <- safe_to_display
  if (!is.null(fac_meta) && length(fac_meta$dummy_to_display) > 0L) {
    # Replace dummy tokens cleanly using Factor_Level style in code display
    for (dn in names(fac_meta$dummy_to_fac)) {
      fn <- fac_meta$dummy_to_fac[[dn]]
      ol <- fac_meta$dummy_to_orig_lvl[[dn]]
      df_disp <- safe_to_display[[fn]] %||% fn
      tok_map[[dn]] <- paste0(df_disp, "[", ol, "]")
    }
  }
  out <- jaspNg::jasp_decode_aliases(syntax, tok_map)
  .proc_decode_placeholder_names(out)
}

# ── Graph Construction & Attributes ───────────────────────────────────────────

.proc_graph_add_attributes <- function(graph) {
  vnames <- igraph::V(graph)$name
  if (length(vnames) == 0L) return(graph)

  is_int <- grepl("__", vnames, fixed = TRUE)
  int_vars <- strsplit(vnames, "__", fixed = TRUE)
  int_len <- vapply(int_vars, length, integer(1L))
  is_nested <- is_int & vapply(int_vars, function(v1) {
    any(vapply(int_vars, function(v2) {
      length(v1) < length(v2) && all(v1 %in% v2)
    }, logical(1L)))
  }, logical(1L))
  is_higher <- is_int & !is_nested
  is_dep <- igraph::degree(graph, mode = "out") == 0
  is_exo <- igraph::degree(graph, mode = "in") == 0
  is_med <- !is_dep & !is_exo
  is_part_int <- vapply(vnames, function(v) {
    any(vapply(int_vars, function(vars) length(vars) > 1L && (v %in% vars[-1L]), logical(1L)))
  }, logical(1L))
  is_part_three <- vapply(vnames, function(v) {
    any(vapply(int_vars, function(vars) length(vars) > 2L && (v %in% vars), logical(1L)))
  }, logical(1L))
  covs <- igraph::graph_attr(graph, "covariates")
  is_cov <- if (is.null(covs)) rep(FALSE, length(vnames)) else vnames %in% covs
  is_treat <- is_exo & !is_int & !is_part_int & !is_cov

  igraph::V(graph)$isInt                <- is_int
  igraph::V(graph)$intVars              <- int_vars
  igraph::V(graph)$intLength            <- int_len
  igraph::V(graph)$isNestedInt          <- is_nested
  igraph::V(graph)$isHigherOrderInt     <- is_higher
  igraph::V(graph)$isDep                <- is_dep
  igraph::V(graph)$isExo                <- is_exo
  igraph::V(graph)$isMed                <- is_med
  igraph::V(graph)$isPartOfInt          <- is_part_int
  igraph::V(graph)$isPartOfThreewayInt  <- is_part_three
  igraph::V(graph)$isCov                <- is_cov
  igraph::V(graph)$isTreat              <- is_treat

  n_e <- igraph::ecount(graph)
  is_mod <- rep(FALSE, n_e)
  mod_vars <- vector("list", n_e)
  for (i in seq_len(n_e)) mod_vars[[i]] <- NA_character_

  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target

  for (i in seq_len(n_e)) {
    src_idx <- match(e_src[i], vnames)
    if (!is.na(src_idx) && is_int[src_idx]) {
      src_int_vars <- int_vars[[src_idx]]
      tgt_i <- e_tgt[i]
      for (v in src_int_vars) {
        edge_idx <- which(e_src == v & e_tgt == tgt_i)
        if (length(edge_idx) == 0L) next
        is_mod[edge_idx] <- TRUE
        valid_v <- src_int_vars[src_int_vars != v]
        valid_v <- valid_v[paste(v, valid_v, sep = "__") %in% vnames]
        if (length(valid_v) > 0L) {
          for (ei in edge_idx) {
            cur <- mod_vars[[ei]]
            if (all(is.na(cur))) {
              mod_vars[[ei]] <- valid_v
            } else {
              mod_vars[[ei]] <- unique(c(cur, valid_v))
            }
          }
        }
      }
    }
  }

  igraph::E(graph)$isMod   <- is_mod
  igraph::E(graph)$modVars <- mod_vars
  graph
}

.proc_relationships_to_graph <- function(rels) {
  graph <- igraph::make_empty_graph(directed = TRUE)
  if (is.null(rels) || length(rels) == 0L) return(graph)

  for (path in rels) {
    dep   <- path$process_dependent
    indep <- path$process_independent
    ptype <- path$process_type
    pvar  <- path$process_variable

    v_add <- c(indep, dep)
    e_add <- c(indep, dep)

    if (!identical(ptype, "directs")) {
      v_add <- c(v_add, pvar)
      e_add <- c(e_add, pvar, dep)
    }

    existing <- igraph::V(graph)$name
    v_new <- unique(v_add[!(v_add %in% existing)])
    if (length(v_new) > 0L) {
      graph <- igraph::add_vertices(graph, length(v_new), name = v_new)
    }
    graph <- igraph::add_edges(
      graph,
      edges  = e_add,
      source = e_add[seq.int(1L, length(e_add), by = 2L)],
      target = e_add[seq.int(2L, length(e_add), by = 2L)]
    )

    if (identical(ptype, "mediators")) {
      graph <- igraph::add_edges(graph, edges = c(indep, pvar), source = indep, target = pvar)
    } else if (identical(ptype, "confounders")) {
      graph <- igraph::add_edges(graph, edges = c(pvar, indep), source = pvar, target = indep)
    } else if (identical(ptype, "moderators")) {
      e_tgt <- igraph::E(graph)$target
      e_src <- igraph::E(graph)$source
      src_to_dep <- unique(e_src[e_tgt == dep])
      is_int_src <- grepl("__", src_to_dep, fixed = TRUE)
      if (any(is_int_src)) {
        for (v_parts in strsplit(src_to_dep[is_int_src], "__", fixed = TRUE)) {
          if (identical(v_parts[length(v_parts)], indep)) {
            inter3 <- paste(c(v_parts, pvar), collapse = "__")
            inter2 <- paste(c(v_parts[1L], pvar), collapse = "__")
            v_int <- setdiff(c(inter2, inter3), igraph::V(graph)$name)
            if (length(v_int) > 0L) {
              graph <- igraph::add_vertices(graph, length(v_int), name = v_int)
            }
            graph <- igraph::add_edges(
              graph,
              edges  = c(inter2, dep, inter3, dep),
              source = c(inter2, inter3),
              target = c(dep, dep)
            )
          }
        }
      }
      inter <- paste(indep, pvar, sep = "__")
      if (!(inter %in% igraph::V(graph)$name)) {
        graph <- igraph::add_vertices(graph, 1L, name = inter)
      }
      graph <- igraph::add_edges(graph, edges = c(inter, dep), source = inter, target = dep)
    }
  }

  graph <- igraph::simplify(graph, edge.attr.comb = "first")
  .proc_graph_add_attributes(graph)
}

.proc_replace_placeholder_vars <- function(vars, mod_spec, dep_safe) {
  enc <- .proc_var_encoding()
  out <- as.character(vars)

  indep <- mod_spec$model_number_independent %||% ""
  meds  <- mod_spec$model_number_mediators %||% character(0)
  mod_w <- mod_spec$model_number_moderator_w %||% ""
  mod_z <- mod_spec$model_number_moderator_z %||% ""

  if (nzchar(indep) && any(grepl(enc$X, out, fixed = TRUE))) {
    out <- gsub(enc$X, indep, out, fixed = TRUE)
  }
  if (nzchar(mod_w) && any(grepl(enc$W, out, fixed = TRUE))) {
    out <- gsub(enc$W, mod_w, out, fixed = TRUE)
  }
  if (nzchar(mod_z) && any(grepl(enc$Z, out, fixed = TRUE))) {
    out <- gsub(enc$Z, mod_z, out, fixed = TRUE)
  }
  if (length(meds) > 0L && any(grepl(enc$M, out, fixed = TRUE))) {
    # Match numbered mediators first (M1, M2, ...) then plain M
    for (k in rev(seq_along(meds))) {
      out <- gsub(paste0(enc$M, k), meds[k], out, fixed = TRUE)
    }
    out <- gsub(enc$M, meds[1L], out, fixed = TRUE)
  }
  if (nzchar(dep_safe) && any(grepl(enc$Y, out, fixed = TRUE))) {
    out <- gsub(enc$Y, dep_safe, out, fixed = TRUE)
  }
  out
}

.proc_graph_replace_placeholders <- function(graph, mod_spec, dep_safe) {
  igraph::V(graph)$name   <- .proc_replace_placeholder_vars(igraph::V(graph)$name, mod_spec, dep_safe)
  igraph::E(graph)$source <- .proc_replace_placeholder_vars(igraph::E(graph)$source, mod_spec, dep_safe)
  igraph::E(graph)$target <- .proc_replace_placeholder_vars(igraph::E(graph)$target, mod_spec, dep_safe)
  if (!is.null(igraph::E(graph)$modVars)) {
    igraph::E(graph)$modVars <- lapply(igraph::E(graph)$modVars, function(x) {
      if (all(is.na(x))) return(NA_character_)
      .proc_replace_placeholder_vars(x, mod_spec, dep_safe)
    })
  }
  igraph::V(graph)$intVars <- lapply(igraph::V(graph)$intVars, function(x) {
    .proc_replace_placeholder_vars(x, mod_spec, dep_safe)
  })
  if (any(igraph::V(graph)$isInt)) {
    igraph::V(graph)[igraph::V(graph)$isInt]$name <- vapply(
      igraph::V(graph)[igraph::V(graph)$isInt]$intVars,
      paste, character(1L), collapse = "__"
    )
  }
  .proc_graph_add_attributes(graph)
}

.proc_graph_add_covariates <- function(graph, covariates, safe_to_display) {
  covariates <- unique(covariates[nzchar(covariates)])
  if (length(covariates) == 0L) return(graph)
  vnames <- igraph::V(graph)$name
  in_model <- covariates[covariates %in% vnames]
  if (length(in_model) > 0L) {
    disp <- vapply(in_model, function(v) safe_to_display[[v]] %||% v, character(1L))
    stop(sprintf(
      "Covariates must not also be the independent variable, a mediator, a moderator, or the dependent variable. Remove %s from the covariates.",
      paste(disp, collapse = ", ")
    ), call. = FALSE)
  }
  targets <- vnames[!igraph::V(graph)$isExo & !igraph::V(graph)$isInt]
  if (length(targets) == 0L) return(graph)
  graph <- igraph::add_vertices(graph, length(covariates), name = covariates)
  e_src <- rep(covariates, each = length(targets))
  e_tgt <- rep(targets, times = length(covariates))
  graph <- igraph::add_edges(
    graph,
    edges  = as.vector(rbind(e_src, e_tgt)),
    source = e_src,
    target = e_tgt
  )
  igraph::graph_attr(graph, "covariates") <- covariates
  .proc_graph_add_attributes(graph)
}

.proc_check_fit_model <- function(graph) {
  if (!igraph::is_igraph(graph) || igraph::ecount(graph) == 0L) return(FALSE)
  enc <- unlist(.proc_var_encoding(), use.names = FALSE)
  all_vars <- unique(c(igraph::E(graph)$source, igraph::E(graph)$target))
  !any(vapply(enc, function(tok) any(grepl(tok, all_vars, fixed = TRUE)), logical(1L)))
}

proc_build_model_graph <- function(mod_spec, dep_safe, safe_to_display) {
  if (identical(mod_spec$input_type, "inputModelNumber")) {
    num <- as.integer(mod_spec$model_number)
    if (!(num %in% .proc_hardcoded_model_numbers())) {
      stop(sprintf("Hayes configuration %d is not implemented.", num), call. = FALSE)
    }
    rels <- .proc_get_hardcoded_model(num, length(mod_spec$model_number_mediators))
    graph <- .proc_relationships_to_graph(rels)
    graph <- .proc_graph_replace_placeholders(graph, mod_spec, dep_safe)
    if (length(mod_spec$model_number_covariates) > 0L) {
      graph <- .proc_graph_add_covariates(graph, mod_spec$model_number_covariates, safe_to_display)
    }
  } else {
    graph <- .proc_relationships_to_graph(mod_spec$process_relationships)
  }

  if (!igraph::is_dag(graph)) {
    stop("Model must be a directed acyclic graph -- it must not contain loops.", call. = FALSE)
  }
  graph
}

# ── Hayes Model Recognition ───────────────────────────────────────────────────

.proc_is_model_number_graph <- function(model_number, graph, mod_dummy, dep_safe) {
  rels <- .proc_get_hardcoded_model(model_number, length(mod_dummy$model_number_mediators))
  if (is.null(rels)) return(FALSE)
  cand <- tryCatch({
    g <- .proc_relationships_to_graph(rels)
    .proc_graph_replace_placeholders(g, mod_dummy, dep_safe)
  }, error = function(e) NULL)
  if (is.null(cand) || !igraph::is_igraph(cand)) return(FALSE)
  if (igraph::vcount(cand) != igraph::vcount(graph) || igraph::ecount(cand) != igraph::ecount(graph)) {
    return(FALSE)
  }
  isTRUE(igraph::is_isomorphic_to(cand, graph))
}

proc_recognize_model_number <- function(graph) {
  if (!igraph::is_igraph(graph) || igraph::vcount(graph) == 0L) return(NA_integer_)
  g <- graph
  if (any(igraph::V(g)$isCov %in% TRUE)) {
    g <- igraph::delete_vertices(g, igraph::V(g)[igraph::V(g)$isCov %in% TRUE])
    if ("covariates" %in% igraph::graph_attr_names(g)) {
      g <- igraph::delete_graph_attr(g, "covariates")
    }
    g <- .proc_graph_add_attributes(g)
  }
  dep_names <- igraph::V(g)$name[igraph::V(g)$isDep]
  if (length(dep_names) != 1L) return(NA_integer_)
  med_names <- igraph::V(g)$name[igraph::V(g)$isMed]
  int_idx <- which(igraph::V(g)$isInt)
  mod_names <- if (length(int_idx) > 0L) {
    unique(vapply(igraph::V(g)$intVars[int_idx], function(v) v[length(v)], character(1L)))
  } else {
    character(0)
  }
  mod_w <- if (length(mod_names) >= 1L) mod_names[1L] else ""
  mod_z <- if (length(mod_names) >= 2L) mod_names[2L] else ""
  treat_names <- igraph::V(g)$name[igraph::V(g)$isTreat]
  indep <- if (length(treat_names) >= 1L) treat_names[1L] else igraph::V(g)$name[igraph::V(g)$isExo][1L]
  if (is.null(indep) || is.na(indep)) return(NA_integer_)

  mod_dummy <- list(
    model_number_independent = indep,
    model_number_mediators   = med_names,
    model_number_moderator_w = mod_w,
    model_number_moderator_z = mod_z
  )

  nums <- .proc_hardcoded_model_numbers()
  hits <- nums[vapply(nums, .proc_is_model_number_graph, logical(1L),
                      graph = g, mod_dummy = mod_dummy, dep_safe = dep_names[1L])]
  if (length(hits) == 0L && nzchar(mod_z)) {
    mod_dummy$model_number_moderator_w <- mod_z
    mod_dummy$model_number_moderator_z <- mod_w
    hits <- nums[vapply(nums, .proc_is_model_number_graph, logical(1L),
                        graph = g, mod_dummy = mod_dummy, dep_safe = dep_names[1L])]
  }
  if (length(hits) >= 1L) as.integer(hits[1L]) else NA_integer_
}

# ── Factor Dummy & Interaction Expansion + Mean Centering ─────────────────────

.proc_paste_grid <- function(char_list, sep = "__") {
  if (length(char_list) == 0L) return(character(0))
  g <- expand.grid(char_list, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  apply(g, 1L, paste, collapse = sep)
}

proc_expand_dummies_and_interactions <- function(graph, df, fac_meta) {
  if (!.proc_check_fit_model(graph)) {
    return(list(graph = graph, df = df, contrasts = list()))
  }

  # 1. Create interaction & factor dummy columns on df (preserving NAs, no duplicates)
  v_int_idx <- which(igraph::V(graph)$intLength >= 2L)
  src_vars <- unique(igraph::E(graph)$source)

  for (idx in v_int_idx) {
    v_terms <- igraph::V(graph)$intVars[[idx]]
    f_int <- stats::as.formula(paste("~", paste(v_terms, collapse = "*")), env = baseenv())
    mf <- stats::model.frame(f_int, data = df, na.action = stats::na.pass)
    mm <- stats::model.matrix(f_int, data = mf)
    cn <- gsub(":", "__", colnames(mm), fixed = TRUE)
    colnames(mm) <- cn
    for (cname in cn[-1L]) {
      df[[cname]] <- as.numeric(mm[, cname])
    }
    src_vars <- setdiff(src_vars, paste(v_terms, collapse = "__"))
  }

  if (length(src_vars) > 0L) {
    f_src <- stats::as.formula(paste("~", paste(src_vars, collapse = "+")), env = baseenv())
    mf_src <- stats::model.frame(f_src, data = df, na.action = stats::na.pass)
    mm_src <- stats::model.matrix(f_src, data = mf_src)
    for (cname in colnames(mm_src)[-1L]) {
      if (!(cname %in% names(df))) {
        df[[cname]] <- as.numeric(mm_src[, cname])
      }
    }
  }

  # Which factors actually appear in this model's predictors?
  all_base_sources <- unique(unlist(strsplit(unique(igraph::E(graph)$source), "__", fixed = TRUE)))
  used_facs <- intersect(names(fac_meta$contrasts), all_base_sources)
  contrasts_used <- fac_meta$contrasts[used_facs]

  # 2. Rebuild graph replacing factor vertices with their dummy vertices
  fac_graph <- igraph::make_empty_graph(directed = TRUE)
  covariates <- igraph::graph_attr(graph, "covariates")
  fac_covariates <- character(0)

  unique_sources <- unique(igraph::E(graph)$source)
  for (src_name in unique_sources) {
    parts <- strsplit(src_name, "__", fixed = TRUE)[[1L]]
    expanded_parts <- lapply(parts, function(p) {
      if (p %in% names(contrasts_used)) {
        paste0(p, colnames(contrasts_used[[p]]))
      } else {
        p
      }
    })
    contr_names <- .proc_paste_grid(expanded_parts, sep = "__")
    if (!is.null(covariates) && src_name %in% covariates) {
      fac_covariates <- c(fac_covariates, contr_names)
    }

    new_v <- setdiff(contr_names, igraph::V(fac_graph)$name)
    if (length(new_v) > 0L) {
      fac_graph <- igraph::add_vertices(fac_graph, length(new_v), name = new_v)
    }

    targets <- unique(igraph::E(graph)$target[igraph::E(graph)$source == src_name])
    new_t <- setdiff(targets, igraph::V(fac_graph)$name)
    if (length(new_t) > 0L) {
      fac_graph <- igraph::add_vertices(fac_graph, length(new_t), name = new_t)
    }
    for (tgt in targets) {
      fac_graph <- igraph::add_edges(
        fac_graph,
        edges  = as.vector(rbind(contr_names, tgt)),
        source = contr_names,
        target = rep(tgt, length(contr_names))
      )
    }
  }

  if (length(fac_covariates) > 0L) {
    igraph::graph_attr(fac_graph, "covariates") <- unique(fac_covariates)
  }
  fac_graph <- .proc_graph_add_attributes(igraph::simplify(fac_graph, edge.attr.comb = "first"))

  list(graph = fac_graph, df = df, contrasts = contrasts_used)
}

proc_graph_add_par_names <- function(graph) {
  if (!igraph::is_igraph(graph) || igraph::ecount(graph) == 0L) return(graph)
  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target
  vnames <- igraph::V(graph)$name
  src_i <- match(e_src, vnames)
  tgt_i <- match(e_tgt, vnames)

  is_cov <- igraph::V(graph)$isCov[src_i] %in% TRUE
  is_med <- igraph::V(graph)$isMed[src_i] %in% TRUE
  is_exo <- igraph::V(graph)$isExo[src_i] %in% TRUE
  tgt_dep <- igraph::V(graph)$isDep[tgt_i] %in% TRUE
  tgt_med <- igraph::V(graph)$isMed[tgt_i] %in% TRUE

  par_sym <- ifelse(
    is_cov, ifelse(tgt_dep, "g", "f"),
    ifelse(
      is_med & tgt_dep, "b",
      ifelse(
        is_med & !tgt_dep, "d",
        ifelse(is_exo & tgt_med, "a", "c")
      )
    )
  )
  par_idx <- integer(length(par_sym))
  for (sym in unique(par_sym)) {
    w <- which(par_sym == sym)
    par_idx[w] <- seq_along(w)
  }
  igraph::E(graph)$parSymbol <- par_sym
  igraph::E(graph)$parIndex  <- par_idx
  igraph::E(graph)$parName   <- paste0(par_sym, par_idx)
  graph
}

proc_model_complete_cases <- function(graph, df, na_action = "listwise") {
  if (!identical(na_action, "listwise")) {
    return(rep(TRUE, nrow(df)))
  }
  model_vars <- intersect(igraph::V(graph)$name, names(df))
  if (length(model_vars) == 0L) return(rep(TRUE, nrow(df)))
  stats::complete.cases(df[, model_vars, drop = FALSE])
}

proc_mean_center <- function(graph, df, cov_safe, mean_centered_moderation = TRUE, na_action = "listwise") {
  if (!isTRUE(mean_centered_moderation)) return(df)
  is_complete <- proc_model_complete_cases(graph, df, na_action)
  int_idx <- which(igraph::V(graph)$intLength > 1L)
  if (length(int_idx) == 0L) return(df)

  int_members <- unique(unlist(igraph::V(graph)$intVars[int_idx]))
  for (v in int_members) {
    if ((v %in% cov_safe) && (v %in% names(df))) {
      vals <- df[[v]]
      mu <- jaspStatsNg::js_safe_mean(vals[is_complete], na.rm = TRUE)
      if (is.finite(mu)) {
        vals[is_complete] <- vals[is_complete] - mu
        df[[v]] <- vals
      }
    }
  }

  # Recompute two- and three-way interaction columns from centered components
  for (v_int in grep("__", names(df), fixed = TRUE, value = TRUE)) {
    parts <- strsplit(v_int, "__", fixed = TRUE)[[1L]]
    if (all(parts %in% names(df))) {
      prod_vec <- rep(1.0, nrow(df))
      for (p in parts) prod_vec <- prod_vec * as.numeric(df[[p]])
      df[[v_int]] <- prod_vec
    }
  }
  df
}

# ── Moderator Probes ──────────────────────────────────────────────────────────

.proc_sd_probe_labels <- function(sd_vals) {
  vapply(sd_vals, function(v) {
    if (v == 0) return("Mean")
    lbl <- gsub("\\.", "p", as.character(abs(v)))
    if (v < 0) paste0("Mean_minus_", lbl, "SD") else paste0("Mean_plus_", lbl, "SD")
  }, character(1L))
}

.proc_clean_probe_display_label <- function(lbl, fac_meta = NULL, mod_var = NULL) {
  if (!is.null(fac_meta) && !is.null(mod_var) && mod_var %in% names(fac_meta$safe_to_orig_lvl)) {
    m <- fac_meta$safe_to_orig_lvl[[mod_var]]
    if (lbl %in% names(m)) return(unname(m[[lbl]]))
  }
  out <- gsub("_minus_", "-", lbl, fixed = TRUE)
  out <- gsub("_plus_", "+", out, fixed = TRUE)
  gsub("([0-9])p([0-9])", "\\1.\\2", out, perl = TRUE)
}

proc_compute_mod_probes <- function(graph, df_centered, fac_meta, contrasts_used,
                                    probe_type, probe_percentiles, probe_sds,
                                    na_action = "listwise") {
  is_complete <- proc_model_complete_cases(graph, df_centered, na_action)
  mod_dummies <- unique(unlist(lapply(igraph::V(graph)$intVars, function(v) {
    if (length(v) > 1L) v[-1L] else character(0)
  })))

  # Collapse dummy moderators belonging to the same factor into a single factor probe unit
  mod_units <- list()
  seen_facs <- character(0)

  for (m in mod_dummies) {
    if (m %in% names(fac_meta$dummy_to_fac)) {
      f <- unname(fac_meta$dummy_to_fac[[m]])
      if (f %in% seen_facs) next
      seen_facs <- c(seen_facs, f)
      cmat <- contrasts_used[[f]]
      dummy_cols <- paste0(f, colnames(cmat))
      # Each row of cmat is one level of factor f
      rows_list <- lapply(seq_len(nrow(cmat)), function(ri) {
        vals <- as.numeric(cmat[ri, ])
        names(vals) <- dummy_cols
        list(tag = rownames(cmat)[ri], values = vals)
      })
      mod_units[[f]] <- list(
        unit_name  = f,
        is_factor  = TRUE,
        dummy_cols = dummy_cols,
        probes     = rows_list
      )
    } else {
      v_comp <- df_centered[[m]][is_complete]
      if (identical(probe_type, "meanSD")) {
        ms <- jaspStatsNg::js_safe_mean_and_std(v_comp, na.rm = TRUE)
        pvals <- ms$mean + probe_sds * ms$sd
        ptags <- .proc_sd_probe_labels(probe_sds)
      } else {
        probs <- as.numeric(probe_percentiles) / 100.0
        pvals <- as.numeric(stats::quantile(v_comp, probs = probs, na.rm = TRUE))
        # Match R's quantile formatting (strip %) while keeping lavaan-safe tokens (replace . with p)
        raw_nms <- names(stats::quantile(v_comp, probs = probs, na.rm = TRUE))
        ptags <- gsub("\\.", "p", gsub("%", "", raw_nms, fixed = TRUE))
      }
      rows_list <- lapply(seq_along(pvals), function(ri) {
        vals <- pvals[ri]
        names(vals) <- m
        list(tag = ptags[ri], values = vals)
      })
      mod_units[[m]] <- list(
        unit_name  = m,
        is_factor  = FALSE,
        dummy_cols = m,
        probes     = rows_list
      )
    }
  }
  mod_units
}

# ── Residual Covariance Graph ─────────────────────────────────────────────────

.proc_comb_pairs <- function(vars) {
  if (length(vars) > 1L) return(as.vector(utils::combn(vars, 2L)))
  c(vars, vars)
}

.proc_res_cov_add_edges <- function(g, edges_vec) {
  if (length(edges_vec) == 0L) return(g)
  vars <- unique(edges_vec)
  new_v <- setdiff(vars, igraph::V(g)$name)
  if (length(new_v) > 0L) {
    g <- igraph::add_vertices(g, length(new_v), name = new_v)
  }
  igraph::add_edges(
    g,
    edges  = edges_vec,
    source = edges_vec[seq.int(1L, length(edges_vec), by = 2L)],
    target = edges_vec[seq.int(2L, length(edges_vec), by = 2L)]
  )
}

proc_build_res_cov_graph <- function(graph, mod_spec) {
  rcg <- igraph::make_empty_graph(directed = FALSE)
  if (!igraph::is_igraph(graph) || igraph::vcount(graph) == 0L) return(rcg)

  exo_vars <- igraph::V(graph)$name[igraph::V(graph)$isExo]
  if (isTRUE(mod_spec$independent_covariances) && length(exo_vars) > 0L) {
    rcg <- .proc_res_cov_add_edges(rcg, c(as.vector(rbind(exo_vars, exo_vars)), .proc_comb_pairs(exo_vars)))

    if (any(igraph::V(graph)$isMed)) {
      med_names <- igraph::V(graph)$name[igraph::V(graph)$isMed]
      int_idx <- which(igraph::V(graph)$intLength > 1L)
      pair_rows <- list()
      for (med in med_names) {
        hits <- int_idx[vapply(igraph::V(graph)$intVars[int_idx], function(vs) med %in% vs, logical(1L))]
        if (length(hits) == 0L) next
        int_collapsed <- vapply(igraph::V(graph)$intVars[hits], paste, character(1L), collapse = "__")
        uniq_members <- unique(unlist(igraph::V(graph)$intVars[hits]))
        others <- setdiff(unique(c(int_collapsed, uniq_members)), med)
        if (length(others) > 0L) {
          pair_rows[[length(pair_rows) + 1L]] <- as.vector(rbind(rep(med, length(others)), others))
        }
      }
      if (length(pair_rows) > 0L) {
        rcg <- .proc_res_cov_add_edges(rcg, unlist(pair_rows, use.names = FALSE))
      }
    }
  }

  med_vars <- igraph::V(graph)$name[igraph::V(graph)$isMed & !igraph::V(graph)$isInt]
  if (length(med_vars) > 0L) {
    if (isTRUE(mod_spec$mediator_covariances) && length(med_vars) > 1L) {
      rcg <- .proc_res_cov_add_edges(rcg, .proc_comb_pairs(med_vars))
    }
    rcg <- .proc_res_cov_add_edges(rcg, as.vector(rbind(med_vars, med_vars)))
  }

  dep_vars <- igraph::V(graph)$name[igraph::V(graph)$isDep]
  if (length(dep_vars) > 0L) {
    if (isTRUE(mod_spec$dependent_covariances) && length(dep_vars) > 1L) {
      rcg <- .proc_res_cov_add_edges(rcg, .proc_comb_pairs(dep_vars))
    }
    rcg <- .proc_res_cov_add_edges(rcg, as.vector(rbind(dep_vars, dep_vars)))
  }

  # Remove directed regression edges from residual covariance graph
  undir_main <- igraph::as_undirected(graph, mode = "collapse")
  rcg <- igraph::difference(rcg, undir_main)
  # Ensure source/target edge attributes exist cleanly on every remaining edge
  if (igraph::ecount(rcg) > 0L) {
    el <- igraph::as_edgelist(rcg, names = TRUE)
    igraph::E(rcg)$source <- el[, 1L]
    igraph::E(rcg)$target <- el[, 2L]
  }
  rcg
}

# ── Lavaan Syntax Generation ──────────────────────────────────────────────────

.proc_reg_syntax <- function(graph) {
  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target
  e_par <- igraph::E(graph)$parName
  targets <- unique(e_tgt)
  lines <- vapply(targets, function(tgt) {
    w <- which(e_tgt == tgt)
    rhs <- paste(paste0(e_par[w], "*", e_src[w]), collapse = " + ")
    paste(tgt, rhs, sep = " ~ ")
  }, character(1L))
  paste(lines, collapse = "\n")
}

.proc_res_cov_syntax <- function(rcg) {
  if (!igraph::is_igraph(rcg) || igraph::ecount(rcg) == 0L) return("")
  el <- igraph::as_edgelist(rcg, names = TRUE)
  paste(paste(el[, 1L], el[, 2L], sep = " ~~ "), collapse = "\n")
}

.proc_fmt_probe_num <- function(x) {
  s <- formatC(as.numeric(x), digits = 10L, format = "g")
  s <- trimws(s)
  if (startsWith(s, "-")) paste0("(", s, ")") else s
}

.proc_sub_tokens <- function(expr, values_named) {
  if (length(values_named) == 0L) return(expr)
  keys <- names(values_named)
  ord <- order(nchar(keys), decreasing = TRUE)
  out <- expr
  for (k in keys[ord]) {
    val_str <- .proc_fmt_probe_num(values_named[[k]])
    pat <- paste0("(?<![A-Za-z0-9_])", k, "(?![A-Za-z0-9_])")
    out <- gsub(pat, val_str, out, perl = TRUE)
  }
  out
}

.proc_edge_symbolic_expr <- function(src_node, tgt_node, graph) {
  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target
  ei <- which(e_src == src_node & e_tgt == tgt_node)
  if (length(ei) == 0L) stop(sprintf("Edge %s -> %s not found in graph.", src_node, tgt_node), call. = FALSE)
  ei <- ei[1L]
  base_par <- igraph::E(graph)$parName[ei]
  mod_vars <- igraph::E(graph)$modVars[[ei]]
  if (all(is.na(mod_vars)) || length(mod_vars) == 0L) {
    return(list(expr = base_par, mod_dummies = character(0)))
  }

  terms <- base_par
  # Two-way interactions: src__m -> tgt
  for (m in mod_vars) {
    inter2 <- paste(src_node, m, sep = "__")
    e2 <- which(e_src == inter2 & e_tgt == tgt_node)
    if (length(e2) > 0L) {
      terms <- c(terms, paste0(igraph::E(graph)$parName[e2[1L]], "*", m))
    }
  }
  # Three-way interactions: src__m1__m2 -> tgt
  if (length(mod_vars) >= 2L) {
    v_int3 <- igraph::V(graph)$name[igraph::V(graph)$intLength >= 3L]
    for (inter3 in v_int3) {
      e3 <- which(e_src == inter3 & e_tgt == tgt_node)
      if (length(e3) == 0L) next
      parts3 <- strsplit(inter3, "__", fixed = TRUE)[[1L]]
      if (identical(parts3[1L], src_node) && all(parts3[-1L] %in% mod_vars)) {
        terms <- c(terms, paste0(igraph::E(graph)$parName[e3[1L]], "*", paste(parts3[-1L], collapse = "*")))
      }
    }
  }

  expr <- paste0("(", paste(terms, collapse = " + "), ")")
  list(expr = expr, mod_dummies = unique(mod_vars))
}

.proc_dummy_to_unit <- function(mod_dummies, mod_units) {
  units <- character(0)
  for (d in mod_dummies) {
    for (un in names(mod_units)) {
      if (d %in% mod_units[[un]]$dummy_cols) {
        units <- c(units, un)
        break
      }
    }
  }
  unique(units)
}

.proc_build_probe_grid <- function(unit_names, mod_units) {
  if (length(unit_names) == 0L) {
    return(list(list(tags = character(0), values = numeric(0))))
  }
  idx_lists <- lapply(unit_names, function(un) seq_along(mod_units[[un]]$probes))
  grid <- expand.grid(idx_lists, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  rows <- vector("list", nrow(grid))
  for (ri in seq_len(nrow(grid))) {
    tags <- character(length(unit_names))
    names(tags) <- unit_names
    vals <- numeric(0)
    for (ci in seq_along(unit_names)) {
      un <- unit_names[ci]
      pr <- mod_units[[un]]$probes[[grid[ri, ci]]]
      tags[ci] <- pr$tag
      vals <- c(vals, pr$values)
    }
    rows[[ri]] <- list(tags = tags, values = vals)
  }
  rows
}

.proc_path_effect_table <- function(path_nodes, graph, mod_units, fac_meta) {
  # Build symbolic product along path_nodes
  step_exprs <- character(length(path_nodes) - 1L)
  all_mod_dummies <- character(0)
  for (k in seq.int(2L, length(path_nodes))) {
    se <- .proc_edge_symbolic_expr(path_nodes[k - 1L], path_nodes[k], graph)
    step_exprs[k - 1L] <- se$expr
    all_mod_dummies <- c(all_mod_dummies, se$mod_dummies)
  }
  sym_rhs <- paste(step_exprs, collapse = "*")
  unit_names <- .proc_dummy_to_unit(unique(all_mod_dummies), mod_units)

  # Factor treatment prefix tag if source node is a factor dummy
  src0 <- path_nodes[1L]
  src_is_fac_dummy <- src0 %in% names(fac_meta$dummy_to_fac)
  if (src_is_fac_dummy) {
    src_fac <- unname(fac_meta$dummy_to_fac[[src0]])
    src_lvl <- unname(fac_meta$dummy_to_safe_lvl[[src0]])
    path_core <- paste(c(src_fac, path_nodes[-1L]), collapse = "__")
    fac_tag <- stats::setNames(src_lvl, src_fac)
  } else {
    path_core <- paste(path_nodes, collapse = "__")
    fac_tag <- character(0)
  }

  probe_rows <- .proc_build_probe_grid(unit_names, mod_units)
  out_rows <- lapply(probe_rows, function(pr) {
    cond_tags <- c(fac_tag, pr$tags)
    rhs_val <- .proc_sub_tokens(sym_rhs, pr$values)
    lhs_parts <- path_core
    if (length(cond_tags) > 0L) {
      lhs_parts <- c(lhs_parts, paste(names(cond_tags), unname(cond_tags), sep = "__"))
    }
    list(
      lhs       = paste(lhs_parts, collapse = "."),
      rhs       = rhs_val,
      cond_tags = cond_tags
    )
  })
  out_rows
}

.proc_combine_effects_sum <- function(effect_lists, prefix, endpoint_core) {
  # Natural join on shared conditional columns, Cartesian product on disjoint conditional columns
  if (length(effect_lists) == 0L) return(character(0))
  acc <- effect_lists[[1L]]
  if (length(effect_lists) > 1L) {
    for (idx in seq.int(2L, length(effect_lists))) {
      nxt <- effect_lists[[idx]]
      merged <- list()
      for (a in acc) {
        for (b in nxt) {
          shared <- intersect(names(a$cond_tags), names(b$cond_tags))
          if (length(shared) > 0L && !all(a$cond_tags[shared] == b$cond_tags[shared])) next
          extra <- setdiff(names(b$cond_tags), names(a$cond_tags))
          comb_tags <- c(a$cond_tags, b$cond_tags[extra])
          merged[[length(merged) + 1L]] <- list(
            cond_tags = comb_tags,
            rhs       = paste(a$rhs, b$rhs, sep = " + ")
          )
        }
      }
      acc <- merged
    }
  }
  vapply(acc, function(row) {
    lhs_parts <- c(prefix, endpoint_core)
    if (length(row$cond_tags) > 0L) {
      lhs_parts <- c(lhs_parts, paste(names(row$cond_tags), unname(row$cond_tags), sep = "__"))
    }
    paste(paste(lhs_parts, collapse = "."), row$rhs, sep = " := ")
  }, character(1L))
}

.proc_mod_med_index_is_valid <- function(path_nodes, graph) {
  vnames <- igraph::V(graph)$name
  p_idx <- match(path_nodes, vnames)
  has_med <- any(igraph::V(graph)$isMed[p_idx])
  if (!has_med) return(FALSE)
  has_three <- any(igraph::V(graph)$isPartOfThreewayInt[p_idx])
  if (has_three) return(FALSE)

  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target
  edge_mods <- lapply(seq.int(2L, length(path_nodes)), function(k) {
    ei <- which(e_src == path_nodes[k - 1L] & e_tgt == path_nodes[k])[1L]
    mv <- igraph::E(graph)$modVars[[ei]]
    if (all(is.na(mv))) character(0) else mv
  })
  all_m <- unlist(edge_mods, use.names = FALSE)
  if (length(all_m) == 0L) return(FALSE)
  # Each moderator may only appear on at most one edge of the indirect path
  if (any(duplicated(all_m))) return(FALSE)
  TRUE
}

.proc_mod_med_index_syntax <- function(path_nodes, graph, fac_meta) {
  src0 <- path_nodes[1L]
  if (src0 %in% names(fac_meta$dummy_to_fac)) {
    src_fac <- unname(fac_meta$dummy_to_fac[[src0]])
    src_lvl <- unname(fac_meta$dummy_to_safe_lvl[[src0]])
    path_core <- paste(c(src_fac, path_nodes[-1L]), collapse = "__")
    fac_tag <- paste(src_fac, src_lvl, sep = "__")
  } else {
    path_core <- paste(path_nodes, collapse = "__")
    fac_tag <- character(0)
  }

  e_src <- igraph::E(graph)$source
  e_tgt <- igraph::E(graph)$target
  step_opts <- vector("list", length(path_nodes) - 1L)
  mod_tags_per_step <- vector("list", length(path_nodes) - 1L)

  for (k in seq.int(2L, length(path_nodes))) {
    s_nd <- path_nodes[k - 1L]
    t_nd <- path_nodes[k]
    ei <- which(e_src == s_nd & e_tgt == t_nd)[1L]
    mv <- igraph::E(graph)$modVars[[ei]]
    if (all(is.na(mv)) || length(mv) == 0L) {
      step_opts[[k - 1L]] <- igraph::E(graph)$parName[ei]
      mod_tags_per_step[[k - 1L]] <- ""
    } else {
      pars <- vapply(mv, function(m) {
        inter2 <- paste(s_nd, m, sep = "__")
        e2 <- which(e_src == inter2 & e_tgt == t_nd)[1L]
        igraph::E(graph)$parName[e2]
      }, character(1L))
      tags <- vapply(mv, function(m) {
        if (m %in% names(fac_meta$dummy_to_fac)) {
          paste(fac_meta$dummy_to_fac[[m]], fac_meta$dummy_to_safe_lvl[[m]], sep = "__")
        } else {
          m
        }
      }, character(1L))
      step_opts[[k - 1L]] <- pars
      mod_tags_per_step[[k - 1L]] <- tags
    }
  }

  idx_grid <- expand.grid(lapply(step_opts, seq_along), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  vapply(seq_len(nrow(idx_grid)), function(ri) {
    pars <- vapply(seq_along(step_opts), function(ci) step_opts[[ci]][idx_grid[ri, ci]], character(1L))
    tags <- vapply(seq_along(mod_tags_per_step), function(ci) mod_tags_per_step[[ci]][idx_grid[ri, ci]], character(1L))
    tags <- tags[nzchar(tags)]
    lhs <- paste(c("modMedIndex", path_core, fac_tag, tags), collapse = ".")
    rhs <- paste(pars, collapse = "*")
    paste(lhs, rhs, sep = " := ")
  }, character(1L))
}

.proc_med_effects_syntax <- function(graph, mod_units, fac_meta) {
  all_med <- character(0)
  all_tot <- character(0)
  all_tot_ind <- character(0)
  all_mod_med <- character(0)

  trt_vars <- if (any(igraph::V(graph)$isTreat)) {
    igraph::V(graph)$name[igraph::V(graph)$isTreat]
  } else {
    igraph::V(graph)$name[igraph::V(graph)$isExo][1L]
  }
  dep_vars <- igraph::V(graph)$name[igraph::V(graph)$isDep]

  for (trt in trt_vars) {
    for (dep in dep_vars) {
      paths <- igraph::all_simple_paths(graph, from = trt, to = dep, mode = "out")
      if (length(paths) == 0L) next
      path_names_list <- lapply(paths, names)
      ord <- order(vapply(path_names_list, length, integer(1L)))
      path_names_list <- path_names_list[ord]

      eff_tables <- lapply(path_names_list, .proc_path_effect_table,
                           graph = graph, mod_units = mod_units, fac_meta = fac_meta)

      med_lines <- unlist(lapply(eff_tables, function(rows) {
        vapply(rows, function(r) paste(r$lhs, r$rhs, sep = " := "), character(1L))
      }), use.names = FALSE)
      all_med <- c(all_med, med_lines)

      src_lbl <- if (trt %in% names(fac_meta$dummy_to_fac)) unname(fac_meta$dummy_to_fac[[trt]]) else trt
      endpoint_core <- paste(src_lbl, dep, sep = "__")

      tot_lines <- .proc_combine_effects_sum(eff_tables, "tot", endpoint_core)
      all_tot <- c(all_tot, tot_lines)

      is_ind <- vapply(path_names_list, length, integer(1L)) > 2L
      if (any(is_ind)) {
        tot_ind_lines <- .proc_combine_effects_sum(eff_tables[is_ind], "totInd", endpoint_core)
        all_tot_ind <- c(all_tot_ind, tot_ind_lines)

        valid_mm <- vapply(path_names_list[is_ind], .proc_mod_med_index_is_valid, logical(1L), graph = graph)
        if (any(valid_mm)) {
          mm_lines <- unlist(lapply(path_names_list[is_ind][valid_mm], .proc_mod_med_index_syntax,
                                    graph = graph, fac_meta = fac_meta), use.names = FALSE)
          all_mod_med <- c(all_mod_med, mm_lines)
        }
      }
    }
  }

  all_lines <- unique(c(all_med, all_tot, all_tot_ind, all_mod_med))
  paste(all_lines, collapse = "\n")
}

proc_build_syntax <- function(graph, rcg, mod_units, fac_meta) {
  do_fit <- .proc_check_fit_model(graph)
  reg_syn <- .proc_reg_syntax(graph)
  res_syn <- if (do_fit) .proc_res_cov_syntax(rcg) else ""
  med_syn <- if (do_fit) .proc_med_effects_syntax(graph, mod_units, fac_meta) else ""

  paste(
    "# -------------------------------------------\n# Conditional process model generated by JASP\n# -------------------------------------------",
    reg_syn,
    "# Residual covariances",
    res_syn,
    "# Mediation, indirect, and total effects",
    med_syn,
    sep = "\n"
  )
}

# ── Standardized Estimates (Interaction-Aware & Partial for Factors) ──────────

proc_compute_standardized_estimates <- function(fitted_model, fac_meta, df_fallback = NULL) {
  pt <- lavaan::parameterTable(fitted_model)
  cov_imp <- tryCatch(lavaan::lavInspect(fitted_model, "implied")$cov, error = function(e) NULL)
  sd_imp <- if (!is.null(cov_imp)) sqrt(diag(cov_imp)) else numeric(0)
  if (!is.null(df_fallback)) {
    for (nm in setdiff(names(df_fallback), names(sd_imp))) {
      if (is.numeric(df_fallback[[nm]])) {
        sd_imp[[nm]] <- jaspStatsNg::js_safe_std(df_fallback[[nm]], na.rm = TRUE)
      }
    }
  }

  is_fac_token <- function(tok) {
    (tok %in% names(fac_meta$dummy_to_fac)) || (tok %in% names(fac_meta$levels_by_fac))
  }

  est_std <- as.numeric(pt$est)
  rhs_split <- strsplit(pt$rhs, ":|__", perl = TRUE)
  lhs_split <- strsplit(pt$lhs, "\\.", perl = TRUE)

  for (i in seq_along(est_std)) {
    if (!identical(pt$op[i], ":=")) {
      lhs_sd <- sd_imp[pt$lhs[i]]
      if (is.na(lhs_sd) || lhs_sd <= 0) {
        est_std[i] <- NA_real_
        next
      }
      val <- est_std[i] / lhs_sd
      if (!identical(pt$op[i], "~1")) {
        for (v in rhs_split[[i]]) {
          if (!is_fac_token(v)) {
            vsd <- sd_imp[v]
            if (!is.na(vsd)) val <- val * vsd
          }
        }
      }
      est_std[i] <- val
    } else {
      parts <- lhs_split[[i]]
      core <- if (parts[1L] %in% c("tot", "totInd", "modMedIndex")) parts[2L] else parts[1L]
      nodes <- strsplit(core, "__", fixed = TRUE)[[1L]]
      dep_sd <- sd_imp[nodes[length(nodes)]]
      if (is.na(dep_sd) || dep_sd <= 0) {
        est_std[i] <- NA_real_
        next
      }
      val <- est_std[i] / dep_sd
      if (!is_fac_token(nodes[1L])) {
        src_sd <- sd_imp[nodes[1L]]
        if (!is.na(src_sd)) val <- val * src_sd
      }
      est_std[i] <- val
    }
  }
  as.numeric(est_std)
}

# ── Pure-R Graph Layout (Conceptual & Statistical) -> CAS-safe data.frames ───

.proc_node_size <- function() 0.625

.proc_min_max_sub_add_one <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng))) return(1.0)
  if (abs(rng[2L]) > abs(rng[1L])) rng[1L] - 1.0 else rng[2L] + 1.0
}

.proc_layout_pos_helper <- function(nodes) {
  n_u <- length(unique(nodes))
  if (n_u == 0L) return(numeric(0))
  if (n_u %% 2L == 0L) {
    h <- n_u / 2
    pos <- (-h):h
  } else {
    h <- floor(n_u / 2)
    pos <- (-h):(h + 1)
  }
  pos <- pos[pos != 0]
  adj <- pmatch(nodes, seq_len(n_u), nomatch = n_u, duplicates.ok = TRUE)
  rev(pos)[adj]
}

.proc_layout_main <- function(graph) {
  n <- igraph::vcount(graph)
  igraph::V(graph)$posX <- rep(NA_real_, n)
  igraph::V(graph)$posY <- rep(NA_real_, n)
  tr_idx <- which(igraph::V(graph)$isTreat)
  if (length(tr_idx) > 0L) {
    igraph::V(graph)$posX[tr_idx] <- 0.0
    ys <- .proc_layout_pos_helper(seq_along(tr_idx))
    ys[1L] <- 0.0
    igraph::V(graph)$posY[tr_idx] <- ys
  } else {
    exo_idx <- which(igraph::V(graph)$isExo)
    if (length(exo_idx) > 0L) {
      igraph::V(graph)$posX[exo_idx[1L]] <- 0.0
      igraph::V(graph)$posY[exo_idx[1L]] <- 0.0
    }
  }
  dep_idx <- which(igraph::V(graph)$isDep)
  if (length(dep_idx) > 0L) {
    igraph::V(graph)$posX[dep_idx] <- 1.0
    ys <- .proc_layout_pos_helper(seq_along(dep_idx))
    ys[1L] <- 0.0
    igraph::V(graph)$posY[dep_idx] <- ys
  }
  graph
}

.proc_layout_med <- function(graph) {
  graph <- .proc_layout_main(graph)
  src_node <- if (any(igraph::V(graph)$isTreat)) {
    igraph::V(graph)$name[igraph::V(graph)$isTreat][1L]
  } else {
    igraph::V(graph)$name[igraph::V(graph)$isExo][1L]
  }
  dep_nodes <- igraph::V(graph)$name[igraph::V(graph)$isDep]
  if (is.na(src_node) || length(dep_nodes) == 0L) return(graph)

  med_paths <- igraph::all_simple_paths(graph, from = src_node, to = dep_nodes, mode = "out")
  if (length(med_paths) == 0L) return(graph)
  plen <- vapply(med_paths, length, integer(1L))
  med_paths <- med_paths[order(plen, decreasing = TRUE)]
  med_path_names <- lapply(med_paths, names)

  med_idx <- which(igraph::V(graph)$isMed)
  if (length(med_idx) > 0L) {
    med_names <- igraph::V(graph)$name[med_idx]
    igraph::V(graph)$posX[med_idx] <- vapply(med_names, function(v) {
      pos <- stats::na.omit(vapply(med_path_names, function(p) match(v, p), integer(1L)))
      if (length(pos) > 0L) as.numeric(pos[1L]) - 1.0 else 0.5
    }, numeric(1L))
    path_rank <- vapply(med_names, function(v) {
      w <- which(vapply(med_path_names, function(p) v %in% p, logical(1L)))
      if (length(w) > 0L) max(w) else 1L
    }, integer(1L))
    igraph::V(graph)$posY[med_idx] <- .proc_layout_pos_helper(path_rank)
  }
  igraph::V(graph)$posX[igraph::V(graph)$isDep] <- as.numeric(max(plen) - 1L)
  graph
}

.proc_segment_hits_box <- function(x1, y1, x2, y2, bx, by, half_size) {
  n <- max(length(x1), length(bx))
  if (n == 0L) return(logical(0))
  x1 <- rep_len(x1, n); y1 <- rep_len(y1, n); x2 <- rep_len(x2, n); y2 <- rep_len(y2, n)
  bx <- rep_len(bx, n); by <- rep_len(by, n)
  slab <- function(start, delta, lo, hi) {
    t1 <- suppressWarnings((lo - start) / delta)
    t2 <- suppressWarnings((hi - start) / delta)
    tmin <- pmin(t1, t2)
    tmax <- pmax(t1, t2)
    par <- delta == 0
    inside <- start >= lo & start <= hi
    tmin[par] <- ifelse(inside[par], -Inf, Inf)
    tmax[par] <- ifelse(inside[par], Inf, -Inf)
    list(min = tmin, max = tmax)
  }
  tx <- slab(x1, x2 - x1, bx - half_size, bx + half_size)
  ty <- slab(y1, y2 - y1, by - half_size, by + half_size)
  pmax(tx$min, ty$min, 0) <= pmin(tx$max, ty$max, 1)
}

.proc_segments_cross <- function(ax1, ay1, ax2, ay2, bx1, by1, bx2, by2) {
  orient <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  orient(bx1, by1, bx2, by2, ax1, ay1) * orient(bx1, by1, bx2, by2, ax2, ay2) < 0 &
    orient(ax1, ay1, ax2, ay2, bx1, by1) * orient(ax1, ay1, ax2, ay2, bx2, by2) < 0
}

.proc_cov_path_score <- function(cov_pos, fixed_pos, paths) {
  half_size <- .proc_node_size() / 2 + 0.05
  is_placed <- paths$covSource %in% rownames(cov_pos)
  cs <- paths$covSource[is_placed]
  ct <- paths$covTarget[is_placed]
  if (length(cs) == 0L) return(list(hits = 0L, crossings = 0L))
  cf <- cov_pos[cs, , drop = FALSE]
  cto <- fixed_pos[ct, , drop = FALSE]
  nodes <- rbind(fixed_pos, cov_pos)

  p_idx <- rep(seq_along(cs), times = nrow(nodes))
  n_idx <- rep(seq_len(nrow(nodes)), each = length(cs))
  is_own <- rownames(nodes)[n_idx] == cs[p_idx] | rownames(nodes)[n_idx] == ct[p_idx]
  hits <- sum(!is_own & .proc_segment_hits_box(
    cf[p_idx, 1L], cf[p_idx, 2L], cto[p_idx, 1L], cto[p_idx, 2L],
    nodes[n_idx, 1L], nodes[n_idx, 2L], half_size
  ))
  if (nrow(paths$coreFrom) > 0L) {
    cp <- rep(seq_len(nrow(paths$coreFrom)), times = nrow(cov_pos))
    cn <- rep(seq_len(nrow(cov_pos)), each = nrow(paths$coreFrom))
    hits <- hits + sum(.proc_segment_hits_box(
      paths$coreFrom[cp, 1L], paths$coreFrom[cp, 2L], paths$coreTo[cp, 1L], paths$coreTo[cp, 2L],
      cov_pos[cn, 1L], cov_pos[cn, 2L], half_size
    ))
  }
  all_from <- rbind(paths$coreFrom, cf)
  all_to   <- rbind(paths$coreTo, cto)
  xp <- rep(seq_along(cs), times = nrow(all_from))
  xo <- rep(seq_len(nrow(all_from)), each = length(cs))
  crossings <- sum(.proc_segments_cross(
    cf[xp, 1L], cf[xp, 2L], cto[xp, 1L], cto[xp, 2L],
    all_from[xo, 1L], all_from[xo, 2L], all_to[xo, 1L], all_to[xo, 2L]
  ))
  list(hits = as.integer(hits), crossings = as.integer(crossings))
}

.proc_layout_covariates <- function(graph) {
  is_cov <- igraph::V(graph)$isCov %in% TRUE
  if (!any(is_cov)) return(graph)
  vnames <- igraph::V(graph)$name
  cov_names <- vnames[is_cov]
  is_fixed <- !is_cov & !is.na(igraph::V(graph)$posX) & !is.na(igraph::V(graph)$posY)
  fixed_pos <- cbind(igraph::V(graph)$posX[is_fixed], igraph::V(graph)$posY[is_fixed])
  rownames(fixed_pos) <- vnames[is_fixed]
  if (nrow(fixed_pos) == 0L) return(graph)

  es <- igraph::E(graph)$source
  et <- igraph::E(graph)$target
  is_ce <- es %in% cov_names & et %in% rownames(fixed_pos)
  is_core <- !(es %in% cov_names) & es %in% rownames(fixed_pos) & et %in% rownames(fixed_pos)
  paths <- list(
    covSource = es[is_ce],
    covTarget = et[is_ce],
    coreFrom  = fixed_pos[es[is_core], , drop = FALSE],
    coreTo    = fixed_pos[et[is_core], , drop = FALSE]
  )

  # Try placing covariates in a neat row below diagram first
  n_cov <- length(cov_names)
  x_rng <- range(fixed_pos[, 1L])
  y_min <- min(fixed_pos[, 2L])
  cov_pos <- NULL
  for (row_off in 1:3) {
    best_score <- NULL
    best_pos <- NULL
    steps <- if (n_cov > 1L) c(1, 1.5, 2) else 1
    for (st in steps) {
      for (ctr in seq(x_rng[1L] - 1, x_rng[2L] + 1, by = 0.5)) {
        cand <- cbind(ctr + (seq_len(n_cov) - (n_cov + 1) / 2) * st, y_min - row_off)
        rownames(cand) <- cov_names
        sc <- .proc_cov_path_score(cand, fixed_pos, paths)
        if (sc$hits == 0L) {
          key <- c(sc$crossings, abs(ctr - mean(x_rng)), st)
          if (is.null(best_score) ||
              key[1L] < best_score[1L] ||
              (key[1L] == best_score[1L] && key[2L] < best_score[2L]) ||
              (key[1L] == best_score[1L] && key[2L] == best_score[2L] && key[3L] < best_score[3L])) {
            best_score <- key
            best_pos <- cand
          }
        }
      }
    }
    if (!is.null(best_pos)) {
      cov_pos <- best_pos
      break
    }
  }
  if (is.null(cov_pos)) {
    cov_pos <- cbind(mean(x_rng) + (seq_len(n_cov) - (n_cov + 1) / 2) * 1.2, y_min - 1.5)
    rownames(cov_pos) <- cov_names
  }

  px <- igraph::V(graph)$posX
  py <- igraph::V(graph)$posY
  px[is_cov] <- cov_pos[cov_names, 1L]
  py[is_cov] <- cov_pos[cov_names, 2L]
  igraph::V(graph)$posX <- px
  igraph::V(graph)$posY <- py
  graph
}

.proc_place_unplaced_nodes <- function(graph, na_idx) {
  if (length(na_idx) == 0L) return(graph)
  xs <- igraph::V(graph)$posX[!is.na(igraph::V(graph)$posX)]
  ys <- igraph::V(graph)$posY[!is.na(igraph::V(graph)$posY)]
  cx <- if (length(xs) > 0L) mean(range(xs)) else 0.5
  top_y <- if (length(ys) > 0L) max(ys) + 1.0 else 1.0
  for (k in seq_along(na_idx)) {
    igraph::V(graph)$posX[na_idx[k]] <- cx + (k - (length(na_idx) + 1) / 2) * 1.1
    igraph::V(graph)$posY[na_idx[k]] <- top_y
  }
  graph
}

.proc_layout_conceptual <- function(graph) {
  if (any(igraph::V(graph)$isCov %in% TRUE)) {
    graph <- igraph::delete_vertices(graph, igraph::V(graph)[igraph::V(graph)$isCov %in% TRUE])
  }
  graph <- .proc_layout_med(graph)

  if (any(igraph::E(graph)$isMod %in% TRUE)) {
    ho_idx <- which(igraph::V(graph)$isHigherOrderInt %in% TRUE)
    for (ii in seq_along(ho_idx)) {
      ho_name <- igraph::V(graph)$name[ho_idx[ii]]
      mod_int_vars <- igraph::V(graph)$intVars[[ho_idx[ii]]]
      n_mods <- length(mod_int_vars) - 1L
      targets <- unique(igraph::E(graph)$target[igraph::E(graph)$source == ho_name])

      for (ll in seq_along(targets)) {
        tgt_l <- targets[ll]
        for (v in mod_int_vars[-1L]) {
          is_adj <- igraph::are_adjacent(graph, v, tgt_l)
          v_is_med <- isTRUE(igraph::V(graph)[v]$isMed)
          adj_to_x <- igraph::are_adjacent(graph, v, mod_int_vars[1L])
          e_to_x <- which(igraph::E(graph)$target == mod_int_vars[1L])
          mod_to_x <- any(vapply(e_to_x, function(ei) {
            mv <- igraph::E(graph)$modVars[[ei]]
            !all(is.na(mv)) && (v %in% mv)
          }, logical(1L)))
          if (is_adj && !v_is_med && (!adj_to_x || mod_to_x)) {
            e_del <- which(igraph::E(graph)$source == v & igraph::E(graph)$target == tgt_l)
            if (length(e_del) > 0L) graph <- igraph::delete_edges(graph, e_del)
          }
        }

        helper_names <- paste0("..helper_", ii, "_", ll, "_", seq_len(n_mods))
        graph <- igraph::add_vertices(
          graph, n_mods,
          name = helper_names,
          posX = NA_real_, posY = NA_real_,
          isHigherOrderInt = FALSE, isInt = FALSE, isMed = FALSE,
          isExo = FALSE, isDep = FALSE, isCov = FALSE, isPartOfInt = FALSE
        )
        graph <- igraph::add_edges(
          graph,
          edges  = as.vector(rbind(mod_int_vars[-1L], helper_names)),
          source = mod_int_vars[-1L],
          target = helper_names
        )

        helper_tgt <- tgt_l
        for (jj in seq.int(2L, length(mod_int_vars))) {
          h_nm <- helper_names[jj - 1L]
          hx <- mean(c(igraph::V(graph)[mod_int_vars[jj - 1L]]$posX, igraph::V(graph)[helper_tgt]$posX), na.rm = TRUE)
          hy <- mean(c(igraph::V(graph)[mod_int_vars[jj - 1L]]$posY, igraph::V(graph)[helper_tgt]$posY), na.rm = TRUE)
          igraph::V(graph)[h_nm]$posX <- hx
          igraph::V(graph)[h_nm]$posY <- hy

          m_var <- mod_int_vars[jj]
          if (is.na(igraph::V(graph)[m_var]$posX) && is.na(igraph::V(graph)[m_var]$posY)) {
            if (jj %% 2L == 0L) {
              igraph::V(graph)[m_var]$posX <- hx
              igraph::V(graph)[m_var]$posY <- .proc_min_max_sub_add_one(igraph::V(graph)$posY)
            } else {
              igraph::V(graph)[m_var]$posX <- .proc_min_max_sub_add_one(hx)
              igraph::V(graph)[m_var]$posY <- hy
            }
          }
          helper_tgt <- h_nm
        }
      }
    }
    # Remove interaction vertices from conceptual plot (only moderators -> helper points remain)
    int_v <- which(igraph::V(graph)$isInt %in% TRUE)
    if (length(int_v) > 0L) {
      graph <- igraph::delete_vertices(graph, int_v)
    }
  }

  # Ensure any remaining unplaced nodes (e.g., confounders) get deterministic non-overlapping coordinates
  .proc_place_unplaced_nodes(graph, which(is.na(igraph::V(graph)$posX) | is.na(igraph::V(graph)$posY)))
}

.proc_layout_statistical <- function(graph) {
  graph <- .proc_layout_med(graph)
  if (any(igraph::E(graph)$isMod %in% TRUE)) {
    ho_idx <- which(igraph::V(graph)$isHigherOrderInt %in% TRUE)
    cand_idx <- which((igraph::V(graph)$isInt %in% TRUE) | (igraph::V(graph)$isPartOfInt %in% TRUE))
    for (ii in seq_along(ho_idx)) {
      ho_name <- igraph::V(graph)$name[ho_idx[ii]]
      mod_int_vars <- igraph::V(graph)$intVars[[ho_idx[ii]]]
      tgts <- unique(igraph::E(graph)$target[igraph::E(graph)$source == ho_name])
      tgt_x <- mean(igraph::V(graph)[tgts]$posX, na.rm = TRUE)
      src_x <- igraph::V(graph)[mod_int_vars[1L]]$posX
      mid_x <- mean(c(src_x, tgt_x), na.rm = TRUE)

      for (ci in cand_idx) {
        c_vars <- igraph::V(graph)$intVars[[ci]]
        if (all(c_vars %in% mod_int_vars)) {
          igraph::V(graph)$posX[ci] <- mid_x
          if (ii %% 2L == 0L) {
            igraph::V(graph)$posY[ci] <- min(igraph::V(graph)$posY, na.rm = TRUE) - 1.0
          } else {
            igraph::V(graph)$posY[ci] <- max(igraph::V(graph)$posY, na.rm = TRUE) + 1.0
          }
        }
      }
    }
  }

  # Place any remaining unplaced non-covariate nodes (e.g., confounders / secondary predictors)
  na_idx <- which(!(igraph::V(graph)$isCov %in% TRUE) &
                    (is.na(igraph::V(graph)$posX) | is.na(igraph::V(graph)$posY)))
  graph <- .proc_place_unplaced_nodes(graph, na_idx)

  .proc_layout_covariates(graph)
}

proc_extract_plot_layout <- function(graph, rcg, par_table, safe_to_display, fac_meta, type = c("conceptual", "statistical")) {
  type <- match.arg(type)
  g <- if (identical(type, "conceptual")) .proc_layout_conceptual(graph) else .proc_layout_statistical(graph)

  vnames <- igraph::V(g)$name
  px <- as.numeric(igraph::V(g)$posX)
  py <- as.numeric(igraph::V(g)$posY)
  is_helper <- startsWith(vnames, "..helper_")

  # Scale y-coordinates if fractional steps exist so boxes never touch vertically
  dec_y <- abs(py[!is_helper]) %% 1
  if (any(is.finite(dec_y) & dec_y > 1e-6)) {
    y_scale <- 1.0 / min(dec_y[is.finite(dec_y) & dec_y > 1e-6])
    py <- py * y_scale
  }

  disp_labels <- ifelse(is_helper, "", proc_decode_safe_term(vnames, safe_to_display, fac_meta, sep = ":"))
  node_type <- ifelse(
    is_helper, "Helper",
    ifelse(igraph::V(g)$isMed %in% TRUE, "Mediator",
      ifelse((igraph::V(g)$isInt %in% TRUE) | (igraph::V(g)$isPartOfInt %in% TRUE), "Moderator",
        ifelse(igraph::V(g)$isCov %in% TRUE, "Covariate",
          ifelse(igraph::V(g)$isExo %in% TRUE, "Independent",
            ifelse(igraph::V(g)$isDep %in% TRUE, "Dependent", "Independent")
          )
        )
      )
    )
  )

  nodes_df <- data.frame(
    name      = vnames,
    label     = disp_labels,
    x         = px,
    y         = py,
    is_helper = is_helper,
    is_dep    = igraph::V(g)$isDep %in% TRUE,
    is_cov    = igraph::V(g)$isCov %in% TRUE,
    node_type = node_type,
    stringsAsFactors = FALSE
  )

  # Directed edges
  e_src <- igraph::E(g)$source
  e_tgt <- igraph::E(g)$target
  e_par <- if ("parName" %in% igraph::edge_attr_names(g)) as.character(igraph::E(g)$parName) else rep("", length(e_src))
  e_par[is.na(e_par)] <- ""

  e_est <- rep(NA_real_, length(e_src))
  if (!is.null(par_table) && nrow(par_table) > 0L && identical(type, "statistical")) {
    reg_pt <- par_table[par_table$op == "~", , drop = FALSE]
    for (i in seq_along(e_src)) {
      hit <- which(reg_pt$rhs == e_src[i] & reg_pt$lhs == e_tgt[i])
      if (length(hit) > 0L) e_est[i] <- as.numeric(reg_pt$est[hit[1L]])
    }
  }

  edges_df <- if (length(e_src) > 0L) {
    si <- match(e_src, vnames)
    ti <- match(e_tgt, vnames)
    data.frame(
      source         = e_src,
      target         = e_tgt,
      x0             = px[si],
      y0             = py[si],
      x1             = px[ti],
      y1             = py[ti],
      target_helper  = is_helper[ti],
      source_cov     = nodes_df$is_cov[si],
      par_name       = e_par,
      par_est        = e_est,
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      source = character(0), target = character(0),
      x0 = numeric(0), y0 = numeric(0), x1 = numeric(0), y1 = numeric(0),
      target_helper = logical(0), source_cov = logical(0),
      par_name = character(0), par_est = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  # Covariance arcs & residual variance loops (statistical plot only, excluding covariates)
  cov_edges_df <- data.frame(
    source = character(0), target = character(0),
    x0 = numeric(0), y0 = numeric(0), x1 = numeric(0), y1 = numeric(0),
    is_loop = logical(0), is_dep = logical(0), par_est = numeric(0),
    stringsAsFactors = FALSE
  )

  if (identical(type, "statistical") && igraph::is_igraph(rcg) && igraph::ecount(rcg) > 0L) {
    cov_names <- vnames[nodes_df$is_cov]
    el <- igraph::as_edgelist(rcg, names = TRUE)
    keep <- !(el[, 1L] %in% cov_names) & !(el[, 2L] %in% cov_names) &
      (el[, 1L] %in% vnames) & (el[, 2L] %in% vnames)
    el <- el[keep, , drop = FALSE]
    if (nrow(el) > 0L) {
      si <- match(el[, 1L], vnames)
      ti <- match(el[, 2L], vnames)
      c_est <- rep(NA_real_, nrow(el))
      if (!is.null(par_table) && nrow(par_table) > 0L) {
        cov_pt <- par_table[par_table$op == "~~", , drop = FALSE]
        for (i in seq_len(nrow(el))) {
          hit <- which((cov_pt$lhs == el[i, 1L] & cov_pt$rhs == el[i, 2L]) |
                       (cov_pt$lhs == el[i, 2L] & cov_pt$rhs == el[i, 1L]))
          if (length(hit) > 0L) c_est[i] <- as.numeric(cov_pt$est[hit[1L]])
        }
      }
      cov_edges_df <- data.frame(
        source  = el[, 1L],
        target  = el[, 2L],
        x0      = px[si],
        y0      = py[si],
        x1      = px[ti],
        y1      = py[ti],
        is_loop = el[, 1L] == el[, 2L],
        is_dep  = nodes_df$is_dep[si],
        par_est = c_est,
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    nodes     = nodes_df,
    edges     = edges_df,
    cov_edges = cov_edges_df
  )
}

# ── Shared Pre-Fit Preparation (Reused by Classic & Bayesian Cached Steps) ────

proc_prepare_model_inputs <- function(view, dep_tok, cov_toks, fac_toks, alias_map,
                                      safe_to_display, mod_spec, mean_centered_moderation,
                                      na_action, probe_cfg) {
  df_raw <- view$to_data_frame(include_row_id = TRUE)
  dep_safe <- unname(alias_map$to_safe[[dep_tok]])
  cov_safe <- unname(alias_map$to_safe[cov_toks])
  cov_safe <- cov_safe[!is.na(cov_safe)]
  fac_safe <- unname(alias_map$to_safe[fac_toks])
  fac_safe <- fac_safe[!is.na(fac_safe)]

  safe_prep <- proc_build_safe_frame(df_raw, alias_map, safe_to_display, cov_safe, fac_safe, dep_safe)
  proc_validate_dataset_inputs(safe_prep$df, dep_safe, cov_safe, fac_safe, safe_to_display, list(mod_spec))

  graph_raw <- tryCatch(
    proc_build_model_graph(mod_spec, dep_safe, safe_to_display),
    error = function(e) structure(conditionMessage(e), class = "proc_model_error")
  )
  if (inherits(graph_raw, "proc_model_error")) {
    return(list(ok = FALSE, do_fit = FALSE, error = as.character(graph_raw)))
  }

  hayes_num <- proc_recognize_model_number(graph_raw)
  do_fit <- .proc_check_fit_model(graph_raw)

  expanded <- proc_expand_dummies_and_interactions(graph_raw, safe_prep$df, safe_prep$fac_meta)
  graph <- proc_graph_add_par_names(expanded$graph)
  df_exp <- expanded$df
  contrasts_used <- expanded$contrasts

  df_fit <- if (do_fit) {
    proc_mean_center(graph, df_exp, cov_safe,
                     mean_centered_moderation = isTRUE(mean_centered_moderation),
                     na_action = na_action)
  } else {
    NULL
  }

  mod_units <- if (do_fit) {
    proc_compute_mod_probes(
      graph             = graph,
      df_centered       = df_fit,
      fac_meta          = safe_prep$fac_meta,
      contrasts_used    = contrasts_used,
      probe_type        = probe_cfg$probe_type,
      probe_percentiles = probe_cfg$percentiles,
      probe_sds         = probe_cfg$sds,
      na_action         = na_action
    )
  } else {
    list()
  }

  rcg <- proc_build_res_cov_graph(graph, mod_spec)
  syntax_raw <- proc_build_syntax(graph, rcg, mod_units, safe_prep$fac_meta)
  syntax_disp <- proc_decode_syntax_for_display(syntax_raw, safe_to_display, safe_prep$fac_meta)

  if (!do_fit) {
    return(list(
      ok                 = TRUE,
      do_fit             = FALSE,
      hayes_number       = hayes_num,
      syntax_raw         = syntax_raw,
      syntax_display     = syntax_disp,
      conceptual_layout  = proc_extract_plot_layout(graph, rcg, NULL, safe_to_display, safe_prep$fac_meta, type = "conceptual"),
      statistical_layout = proc_extract_plot_layout(graph, rcg, NULL, safe_to_display, safe_prep$fac_meta, type = "statistical"),
      fac_meta           = safe_prep$fac_meta,
      has_contrasts      = length(contrasts_used) > 0L
    ))
  }

  list(
    ok             = TRUE,
    do_fit         = TRUE,
    graph          = graph,
    rcg            = rcg,
    df_exp         = df_exp,
    df_fit         = df_fit,
    row_ids        = safe_prep$row_ids,
    fac_meta       = safe_prep$fac_meta,
    has_contrasts  = length(contrasts_used) > 0L,
    hayes_number   = hayes_num,
    syntax_raw     = syntax_raw,
    syntax_display = syntax_disp
  )
}
