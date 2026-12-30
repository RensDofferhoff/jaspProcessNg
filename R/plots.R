# 100% pure `jaspGraphsNg` theme-free Vega-Lite v6 plots for `jaspProcessNg`:
#   - Conceptual & Statistical Process Path Diagrams (nodes, directed arrows,
#     edge parameter labels/estimates, covariance arcs, residual variance loops)
#   - Residuals vs. Predicted & Q-Q Standardized Residuals (Frequentist & Bayesian CrI)
#   - Bayesian MCMC diagnostics (Density, Histogram, Trace, Autocorrelation, Bivariate Matrix)
# Zero `ggplot2`, zero `ggraph`, zero `grid`, zero `jaspGraphs`, zero `jaspJags`.

# ── Palette & Contrast Helpers ────────────────────────────────────────────────

.proc_resolve_palette_name <- function(color_palette) {
  p <- as.character(color_palette %||% "colorblind")[1L]
  switch(
    p,
    jaspPalette    = "colorblind",
    blue           = "colorblind",
    sportsTeamsNBA = "colorblind2",
    grandBudapest  = "colorblind3",
    p
  )
}

.proc_hex_luminance <- function(hex) {
  h <- sub("^#", "", trimws(as.character(hex)[1L]))
  if (nchar(h) != 6L || grepl("[^0-9A-Fa-f]", h)) return(0.5)
  r <- strtoi(substr(h, 1L, 2L), 16L) / 255.0
  g <- strtoi(substr(h, 3L, 4L), 16L) / 255.0
  b <- strtoi(substr(h, 5L, 6L), 16L) / 255.0
  0.299 * r + 0.587 * g + 0.114 * b
}

.proc_role_colors <- function(node_types, color_palette = "colorblind") {
  uniq_types <- unique(node_types[node_types != "Helper"])
  pal_types <- uniq_types[uniq_types != "Covariate"]
  pal_name <- .proc_resolve_palette_name(color_palette)
  cols <- character(0)
  if (length(pal_types) > 0L) {
    pal_hex <- jaspGraphsNg::jg_resolve_discrete_palette(pal_name, n = length(pal_types))
    cols[pal_types] <- pal_hex[seq_along(pal_types)]
  }
  if ("Covariate" %in% uniq_types) {
    cols["Covariate"] <- "#D9D9D9"
  }
  cols[uniq_types]
}

# ── Geometry Helpers for Pure Vega-Lite Path Diagrams ─────────────────────────

.proc_ray_box_t <- function(dx, dy, half_w, half_h) {
  # Fraction t along segment (0 -> 1) to exit an axis-aligned rectangle of half-size (half_w, half_h)
  tx <- if (abs(dx) > 1e-12) half_w / abs(dx) else Inf
  ty <- if (abs(dy) > 1e-12) half_h / abs(dy) else Inf
  min(tx, ty, 0.48)
}

.proc_chevron_points <- function(tip_x, tip_y, ux, uy, arrow_len = 0.095, half_angle = 0.42, arrow_id = "a1") {
  # ux, uy = unit direction vector pointing INTO tip
  ca <- cos(half_angle)
  sa <- sin(half_angle)
  lx <- tip_x - arrow_len * (ux * ca - uy * sa)
  ly <- tip_y - arrow_len * (ux * sa + uy * ca)
  rx <- tip_x - arrow_len * (ux * ca + uy * sa)
  ry <- tip_y - arrow_len * (-ux * sa + uy * ca)
  data.frame(
    x        = c(lx, tip_x, rx),
    y        = c(ly, tip_y, ry),
    arrow_id = rep(arrow_id, 3L),
    ord      = 1:3,
    stringsAsFactors = FALSE
  )
}

.proc_quad_bezier <- function(x0, y0, cx, cy, x1, y1, n = 25L) {
  t <- seq(0.0, 1.0, length.out = as.integer(n))
  omt <- 1.0 - t
  list(
    x = omt^2 * x0 + 2.0 * omt * t * cx + t^2 * x1,
    y = omt^2 * y0 + 2.0 * omt * t * cy + t^2 * y1
  )
}

.proc_abbreviate <- function(labels, minlength = 3L) {
  lbls <- as.character(labels)
  ml <- max(1L, as.integer(minlength %||% 3L))
  if (length(lbls) == 0L) return(character(0))
  is_ascii <- !grepl("[^\\x00-\\x7F]", lbls, perl = TRUE)
  if (all(is_ascii)) {
    return(unname(abbreviate(lbls, minlength = ml)))
  }
  # Unicode-safe deterministic abbreviation (no base::abbreviate non-ASCII warning)
  raw_abbr <- vapply(lbls, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    if (!grepl("[^\\x00-\\x7F]", s, perl = TRUE)) {
      return(unname(abbreviate(s, minlength = ml)))
    }
    cleaned <- trimws(gsub("\\s+", "", s))
    if (nchar(cleaned, type = "chars") <= ml) return(cleaned)
    substr(cleaned, 1L, ml)
  }, character(1L), USE.NAMES = FALSE)
  make.unique(raw_abbr, sep = "")
}

# ── 1. Conceptual & Statistical Process Path Diagram (Pure Vega-Lite v6) ──────

proc_plot_path_diagram <- function(layout,
                                   type = c("conceptual", "statistical"),
                                   show_estimates = FALSE,
                                   show_covariances = FALSE,
                                   show_residual_variances = FALSE,
                                   legend_labels = TRUE,
                                   legend_color = FALSE,
                                   label_length = 3L,
                                   use_color_palette = TRUE,
                                   color_palette = "colorblind",
                                   width = 520L, height = 420L) {
  type <- match.arg(type)
  nodes <- layout$nodes
  edges <- layout$edges
  cov_edges <- layout$cov_edges

  vis_nodes <- nodes[!nodes$is_helper & is.finite(nodes$x) & is.finite(nodes$y), , drop = FALSE]
  if (nrow(vis_nodes) == 0L) {
    empty_spec <- jaspGraphsNg::vl_chart(data.frame(x = 0.0, y = 0.0, txt = "No nodes to display")) |>
      jaspGraphsNg::vl_mark_text(fontSize = 13L) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", axis = NULL),
        y    = jaspGraphsNg::vl_q("y", axis = NULL),
        text = jaspGraphsNg::vl_text("txt")
      ) |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    return(list(spec = empty_spec, caption = NULL, width = width, height = height))
  }

  # Abbreviate display labels cleanly (Unicode-safe)
  lbl_len <- max(1L, as.integer(label_length %||% 3L))
  vis_nodes$abbr <- .proc_abbreviate(vis_nodes$label, minlength = lbl_len)

  half_w <- 0.28
  half_h <- 0.22

  # Build directed edge segments, arrowheads, and optional statistical edge labels
  edge_segs <- list()
  arrow_parts <- list()
  edge_lbls <- list()

  if (nrow(edges) > 0L) {
    valid_e <- is.finite(edges$x0) & is.finite(edges$y0) & is.finite(edges$x1) & is.finite(edges$y1)
    edges <- edges[valid_e, , drop = FALSE]
  }

  for (i in seq_len(nrow(edges))) {
    x0 <- edges$x0[i]; y0 <- edges$y0[i]
    x1 <- edges$x1[i]; y1 <- edges$y1[i]
    dx <- x1 - x0; dy <- y1 - y0
    len <- sqrt(dx * dx + dy * dy)
    if (!is.finite(len) || len < 1e-9) next
    ux <- dx / len; uy <- dy / len

    t_start <- .proc_ray_box_t(dx, dy, half_w + 0.02, half_h + 0.02)
    t_end <- if (isTRUE(edges$target_helper[i])) 0.0 else .proc_ray_box_t(dx, dy, half_w + 0.025, half_h + 0.025)
    if (t_start + t_end >= 0.96) {
      t_start <- 0.2; t_end <- 0.2
    }

    sx <- x0 + t_start * dx; sy <- y0 + t_start * dy
    ex <- x1 - t_end * dx;   ey <- y1 - t_end * dy

    src_lbl <- nodes$label[match(edges$source[i], nodes$name)]
    tgt_lbl <- nodes$label[match(edges$target[i], nodes$name)]
    path_desc <- if (isTRUE(edges$target_helper[i])) {
      sprintf("%s (moderation)", src_lbl)
    } else {
      sprintf("%s \u2192 %s", src_lbl, tgt_lbl)
    }

    elbl <- ""
    if (identical(type, "statistical")) {
      if (isTRUE(show_estimates) && is.finite(edges$par_est[i])) {
        elbl <- formatC(round(edges$par_est[i], 3L), format = "f", digits = 3L)
      } else {
        elbl <- edges$par_name[i]
      }
    }

    eid <- paste0("e", i)
    edge_segs[[length(edge_segs) + 1L]] <- data.frame(
      x         = c(sx, ex),
      y         = c(sy, ey),
      edge_id   = c(eid, eid),
      ord       = c(1L, 2L),
      path_desc = c(path_desc, path_desc),
      par_label = c(edges$par_name[i], edges$par_name[i]),
      est_text  = c(if (is.finite(edges$par_est[i])) sprintf("%.3f", edges$par_est[i]) else "",
                    if (is.finite(edges$par_est[i])) sprintf("%.3f", edges$par_est[i]) else ""),
      stringsAsFactors = FALSE
    )

    arrow_parts[[length(arrow_parts) + 1L]] <- .proc_chevron_points(
      ex, ey, ux, uy, arrow_len = 0.085, half_angle = 0.42, arrow_id = paste0("arr_", i)
    )

    if (nzchar(elbl)) {
      lpos <- if (isTRUE(edges$source_cov[i])) {
        min(0.5, max(0.32, (half_w + 0.28) / max(len, 0.5)))
      } else {
        0.5
      }
      mx <- sx + lpos * (ex - sx)
      my <- sy + lpos * (ey - sy)
      # Offset slightly perpendicular (upward/leftward) so text sits clear of the arrow shaft
      nx <- -uy; ny <- ux
      if (ny < -0.1) { nx <- -nx; ny <- -ny }
      edge_lbls[[length(edge_lbls) + 1L]] <- data.frame(
        x    = mx + 0.10 * nx,
        y    = my + 0.10 * ny,
        text = elbl,
        stringsAsFactors = FALSE
      )
    }
  }

  # Optional covariance arcs and residual variance loops (statistical path plot)
  cov_arc_parts <- list()
  cov_arrow_parts <- list()
  cov_lbls <- list()
  extra_xs <- numeric(0)
  extra_ys <- numeric(0)

  if (identical(type, "statistical") && nrow(cov_edges) > 0L) {
    # Covariance arcs (distinct nodes)
    if (isTRUE(show_covariances)) {
      arcs <- cov_edges[!cov_edges$is_loop, , drop = FALSE]
      for (i in seq_len(nrow(arcs))) {
        x0 <- arcs$x0[i]; y0 <- arcs$y0[i]
        x1 <- arcs$x1[i]; y1 <- arcs$y1[i]
        dx <- x1 - x0; dy <- y1 - y0
        len <- sqrt(dx * dx + dy * dy)
        if (!is.finite(len) || len < 1e-9) next
        ux <- dx / len; uy <- dy / len
        # Perpendicular bow outward
        nx <- -uy; ny <- ux
        bow <- min(0.55, max(0.28, 0.24 * len))
        # Push control point away from centroid of diagram
        cx_diag <- mean(range(vis_nodes$x))
        cy_diag <- mean(range(vis_nodes$y))
        mid_x <- 0.5 * (x0 + x1); mid_y <- 0.5 * (y0 + y1)
        if ((mid_x + nx * bow - cx_diag)^2 + (mid_y + ny * bow - cy_diag)^2 <
            (mid_x - nx * bow - cx_diag)^2 + (mid_y - ny * bow - cy_diag)^2) {
          nx <- -nx; ny <- -ny
        }
        cx <- mid_x + nx * bow
        cy <- mid_y + ny * bow

        # Trim ends at source and target boxes along control point tangent
        t0 <- .proc_ray_box_t(cx - x0, cy - y0, half_w + 0.02, half_h + 0.02)
        t1 <- .proc_ray_box_t(cx - x1, cy - y1, half_w + 0.02, half_h + 0.02)
        sx <- x0 + t0 * (cx - x0); sy <- y0 + t0 * (cy - y0)
        ex <- x1 + t1 * (cx - x1); ey <- y1 + t1 * (cy - y1)
        bz <- .proc_quad_bezier(sx, sy, cx, cy, ex, ey, n = 25L)
        extra_xs <- c(extra_xs, bz$x); extra_ys <- c(extra_ys, bz$y)

        cid <- paste0("cov_", i)
        cov_arc_parts[[length(cov_arc_parts) + 1L]] <- data.frame(
          x      = bz$x,
          y      = bz$y,
          arc_id = rep(cid, length(bz$x)),
          ord    = seq_along(bz$x),
          stringsAsFactors = FALSE
        )
        # Double-headed chevrons at both ends
        v_end_x <- bz$x[length(bz$x)] - bz$x[length(bz$x) - 1L]
        v_end_y <- bz$y[length(bz$y)] - bz$y[length(bz$y) - 1L]
        l_end <- max(sqrt(v_end_x^2 + v_end_y^2), 1e-9)
        cov_arrow_parts[[length(cov_arrow_parts) + 1L]] <- .proc_chevron_points(
          bz$x[length(bz$x)], bz$y[length(bz$y)], v_end_x / l_end, v_end_y / l_end,
          arrow_len = 0.065, half_angle = 0.45, arrow_id = paste0("ca_e_", i)
        )
        v_st_x <- bz$x[1L] - bz$x[2L]
        v_st_y <- bz$y[1L] - bz$y[2L]
        l_st <- max(sqrt(v_st_x^2 + v_st_y^2), 1e-9)
        cov_arrow_parts[[length(cov_arrow_parts) + 1L]] <- .proc_chevron_points(
          bz$x[1L], bz$y[1L], v_st_x / l_st, v_st_y / l_st,
          arrow_len = 0.065, half_angle = 0.45, arrow_id = paste0("ca_s_", i)
        )

        if (isTRUE(show_estimates) && is.finite(arcs$par_est[i])) {
          cov_lbls[[length(cov_lbls) + 1L]] <- data.frame(
            x    = bz$x[13L] + 0.08 * nx,
            y    = bz$y[13L] + 0.08 * ny,
            text = formatC(round(arcs$par_est[i], 3L), format = "f", digits = 3L),
            stringsAsFactors = FALSE
          )
        }
      }
    }

    # Residual variance loops (self-edges)
    if (isTRUE(show_residual_variances)) {
      loops <- cov_edges[cov_edges$is_loop, , drop = FALSE]
      for (i in seq_len(nrow(loops))) {
        nx0 <- loops$x0[i]; ny0 <- loops$y0[i]
        ang_center <- if (isTRUE(loops$is_dep[i])) pi / 4 else 3 * pi / 4
        ang_seq <- seq(ang_center - 1.15, ang_center + 1.15, length.out = 25L)
        # Anchor loop cleanly just outside node corner
        cx_l <- nx0 + cos(ang_center) * (half_w + 0.14)
        cy_l <- ny0 + sin(ang_center) * (half_h + 0.14)
        r_l <- 0.16
        lx <- cx_l + r_l * cos(ang_seq)
        ly <- cy_l + r_l * sin(ang_seq)
        extra_xs <- c(extra_xs, lx); extra_ys <- c(extra_ys, ly)

        lid <- paste0("var_", i)
        cov_arc_parts[[length(cov_arc_parts) + 1L]] <- data.frame(
          x      = lx,
          y      = ly,
          arc_id = rep(lid, length(lx)),
          ord    = seq_along(lx),
          stringsAsFactors = FALSE
        )
        # Arrowheads at both ends of loop
        v1x <- lx[1L] - lx[2L]; v1y <- ly[1L] - ly[2L]
        l1 <- max(sqrt(v1x^2 + v1y^2), 1e-9)
        cov_arrow_parts[[length(cov_arrow_parts) + 1L]] <- .proc_chevron_points(
          lx[1L], ly[1L], v1x / l1, v1y / l1,
          arrow_len = 0.055, half_angle = 0.48, arrow_id = paste0("va_s_", i)
        )
        v2x <- lx[length(lx)] - lx[length(lx) - 1L]
        v2y <- ly[length(ly)] - ly[length(ly) - 1L]
        l2 <- max(sqrt(v2x^2 + v2y^2), 1e-9)
        cov_arrow_parts[[length(cov_arrow_parts) + 1L]] <- .proc_chevron_points(
          lx[length(lx)], ly[length(ly)], v2x / l2, v2y / l2,
          arrow_len = 0.055, half_angle = 0.48, arrow_id = paste0("va_e_", i)
        )

        if (isTRUE(show_estimates) && is.finite(loops$par_est[i])) {
          cov_lbls[[length(cov_lbls) + 1L]] <- data.frame(
            x    = cx_l + (r_l + 0.11) * cos(ang_center),
            y    = cy_l + (r_l + 0.11) * sin(ang_center),
            text = formatC(round(loops$par_est[i], 3L), format = "f", digits = 3L),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  # Compute shared canvas domains with generous margins
  all_x <- c(vis_nodes$x - half_w, vis_nodes$x + half_w, extra_xs)
  all_y <- c(vis_nodes$y - half_h, vis_nodes$y + half_h, extra_ys)
  if (length(edge_lbls) > 0L) {
    el_df_tmp <- do.call(rbind, edge_lbls)
    all_x <- c(all_x, el_df_tmp$x)
    all_y <- c(all_y, el_df_tmp$y)
  }
  if (length(cov_lbls) > 0L) {
    cl_df_tmp <- do.call(rbind, cov_lbls)
    all_x <- c(all_x, cl_df_tmp$x)
    all_y <- c(all_y, cl_df_tmp$y)
  }
  xr <- range(all_x[is.finite(all_x)])
  yr <- range(all_y[is.finite(all_y)])
  x_pad <- max(0.32, 0.12 * diff(xr))
  y_pad <- max(0.32, 0.14 * diff(yr))
  x_dom <- c(xr[1L] - x_pad, xr[2L] + x_pad)
  y_dom <- c(yr[1L] - y_pad, yr[2L] + y_pad)

  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, nice = FALSE, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, nice = FALSE, zero = FALSE)
  x_enc_base <- function(field = "x") jaspGraphsNg::vl_q(field, title = NULL, axis = NULL, scale = x_scale)
  y_enc_base <- function(field = "y") jaspGraphsNg::vl_q(field, title = NULL, axis = NULL, scale = y_scale)

  layers <- list()

  # Layer 1: Optional covariance arcs & residual variance loops
  if (length(cov_arc_parts) > 0L) {
    df_arcs <- do.call(rbind, cov_arc_parts)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_arcs) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.3, strokeDash = c(4, 3), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x      = x_enc_base("x"),
        y      = y_enc_base("y"),
        detail = jaspGraphsNg::vl_n("arc_id"),
        order  = jaspGraphsNg::vl_q("ord")
      )
  }
  if (length(cov_arrow_parts) > 0L) {
    df_ca <- do.call(rbind, cov_arrow_parts)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ca) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.2, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x      = x_enc_base("x"),
        y      = y_enc_base("y"),
        detail = jaspGraphsNg::vl_n("arrow_id"),
        order  = jaspGraphsNg::vl_q("ord")
      )
  }

  # Layer 2: Directed path edges & arrowheads
  if (length(edge_segs) > 0L) {
    df_edges <- do.call(rbind, edge_segs)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_edges) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x"),
        y       = y_enc_base("y"),
        detail  = jaspGraphsNg::vl_n("edge_id"),
        order   = jaspGraphsNg::vl_q("ord"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("path_desc:N", title = "Path"),
          jaspGraphsNg::vl_tooltip("par_label:N", title = "Parameter"),
          jaspGraphsNg::vl_tooltip("est_text:N", title = "Estimate")
        )
      )
  }
  if (length(arrow_parts) > 0L) {
    df_arrows <- do.call(rbind, arrow_parts)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_arrows) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x      = x_enc_base("x"),
        y      = y_enc_base("y"),
        detail = jaspGraphsNg::vl_n("arrow_id"),
        order  = jaspGraphsNg::vl_q("ord")
      )
  }

  # Layer 3: Rectangular variable nodes
  role_cols <- .proc_role_colors(vis_nodes$node_type, color_palette)
  role_levels <- names(role_cols)

  vis_nodes$x0 <- vis_nodes$x - half_w
  vis_nodes$x1 <- vis_nodes$x + half_w
  vis_nodes$y0 <- vis_nodes$y - half_h
  vis_nodes$y1 <- vis_nodes$y + half_h

  if (isTRUE(use_color_palette)) {
    vis_nodes$fill_hex <- unname(role_cols[vis_nodes$node_type])
    vis_nodes$text_col <- vapply(vis_nodes$fill_hex, function(h) {
      if (.proc_hex_luminance(h) < 0.52) "#ffffff" else "#111827"
    }, character(1L))
  } else {
    vis_nodes$fill_hex <- "#ffffff"
    vis_nodes$text_col <- "#111827"
  }

  node_tt <- list(
    jaspGraphsNg::vl_tooltip("label:N", title = "Variable"),
    jaspGraphsNg::vl_tooltip("abbr:N", title = "Abbreviation"),
    jaspGraphsNg::vl_tooltip("node_type:N", title = "Role")
  )

  has_color_legend <- isTRUE(use_color_palette) && isTRUE(legend_color) && length(role_levels) > 0L

  if (has_color_legend) {
    fill_scale <- jaspGraphsNg::vl_scale(
      domain = I(as.list(role_levels)),
      range  = I(as.list(unname(role_cols)))
    )
    node_rect <- jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_rect(strokeWidth = 1.6, cornerRadius = 3, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x0"),
        x2      = jaspGraphsNg::vl_field("x1"),
        y       = y_enc_base("y0"),
        y2      = jaspGraphsNg::vl_field("y1"),
        fill    = jaspGraphsNg::vl_n(
          "node_type",
          title  = "Variable Role",
          sort   = role_levels,
          scale  = fill_scale,
          legend = jaspGraphsNg::vl_legend(title = "Variable Role")
        ),
        tooltip = node_tt
      )
  } else if (isTRUE(use_color_palette)) {
    node_rect <- jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_rect(strokeWidth = 1.6, cornerRadius = 3, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x0"),
        x2      = jaspGraphsNg::vl_field("x1"),
        y       = y_enc_base("y0"),
        y2      = jaspGraphsNg::vl_field("y1"),
        fill    = jaspGraphsNg::vl_field("fill_hex", type = "nominal", scale = NULL, legend = NULL),
        tooltip = node_tt
      )
  } else {
    node_rect <- jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_rect(fillOpacity = 0.0, strokeWidth = 1.6, cornerRadius = 3, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x0"),
        x2      = jaspGraphsNg::vl_field("x1"),
        y       = y_enc_base("y0"),
        y2      = jaspGraphsNg::vl_field("y1"),
        tooltip = node_tt
      )
  }
  layers[[length(layers) + 1L]] <- node_rect

  # Layer 4: Node labels inside boxes
  if (isTRUE(use_color_palette)) {
    node_txt <- jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontWeight = "bold", fontSize = 12L, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x"),
        y       = y_enc_base("y"),
        text    = jaspGraphsNg::vl_text("abbr"),
        color   = jaspGraphsNg::vl_field("text_col", type = "nominal", scale = NULL, legend = NULL),
        tooltip = node_tt
      )
  } else {
    node_txt <- jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontWeight = "bold", fontSize = 12L, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc_base("x"),
        y       = y_enc_base("y"),
        text    = jaspGraphsNg::vl_text("abbr"),
        tooltip = node_tt
      )
  }
  layers[[length(layers) + 1L]] <- node_txt

  # Layer 5: Edge parameter / estimate labels (statistical path plot)
  if (length(edge_lbls) > 0L) {
    df_el <- do.call(rbind, edge_lbls)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_el) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 11L, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = x_enc_base("x"),
        y    = y_enc_base("y"),
        text = jaspGraphsNg::vl_text("text")
      )
  }
  if (length(cov_lbls) > 0L) {
    df_cl <- do.call(rbind, cov_lbls)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_cl) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 10L, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = x_enc_base("x"),
        y    = y_enc_base("y"),
        text = jaspGraphsNg::vl_text("text")
      )
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(x = "shared", y = "shared", color = "independent") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  caption <- NULL
  if (isTRUE(legend_labels)) {
    ord_n <- order(vis_nodes$label)
    pairs <- unique(paste0(vis_nodes$abbr[ord_n], " = ", vis_nodes$label[ord_n]))
    caption <- paste(pairs, collapse = "; ")
  }

  list(spec = spec, caption = caption, width = as.integer(width), height = as.integer(height))
}

# ── 2. Residual Plots (Frequentist & Bayesian) ────────────────────────────────

proc_plot_residual_vs_fitted <- function(predicted, residual, row_ids = NULL,
                                         width = 500L, height = 360L) {
  jaspGraphsNg::jg_residuals_plot(
    fitted     = as.numeric(predicted),
    residuals  = as.numeric(residual),
    row_ids    = row_ids,
    x_label    = "Predicted Values",
    y_label    = "Residuals",
    add_smooth = FALSE,
    zero_line  = TRUE,
    selectable = !is.null(row_ids),
    width      = as.integer(width),
    height     = as.integer(height)
  )
}

proc_plot_residual_qq_classic <- function(standardized_residuals, row_ids = NULL,
                                          ci_level = NULL,
                                          width = 420L, height = 380L) {
  jaspGraphsNg::jg_qq_plot(
    residuals   = as.numeric(standardized_residuals),
    row_ids     = row_ids,
    x_label     = "Theoretical Quantiles",
    y_label     = "Standardized residuals",
    standardize = FALSE,
    ci_level    = ci_level,
    selectable  = !is.null(row_ids),
    width       = as.integer(width),
    height      = as.integer(height)
  )
}

proc_plot_residual_qq_bayes <- function(mean_res, lower = NULL, upper = NULL,
                                        row_ids = NULL,
                                        width = 420L, height = 380L) {
  vals <- as.numeric(mean_res)
  rids <- if (!is.null(row_ids)) as.integer(row_ids) else seq.int(0L, length.out = length(vals))
  has_ci <- !is.null(lower) && !is.null(upper)
  ok <- is.finite(vals)
  if (has_ci) ok <- ok & is.finite(lower) & is.finite(upper)

  vals <- vals[ok]
  rids <- rids[ok]
  if (has_ci) {
    lower <- as.numeric(lower)[ok]
    upper <- as.numeric(upper)[ok]
  }

  n <- length(vals)
  if (n < 2L) {
    return(
      jaspGraphsNg::vl_chart(data.frame(x = 0, y = 0, txt = "Insufficient residuals for Q-Q plot")) |>
        jaspGraphsNg::vl_mark_text() |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x", title = "Theoretical Quantiles"),
          y    = jaspGraphsNg::vl_q("y", title = "Standardized residuals"),
          text = jaspGraphsNg::vl_text("txt")
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  ord <- order(vals)
  vals <- vals[ord]
  rids <- rids[ord]
  if (has_ci) {
    lower <- lower[ord]
    upper <- upper[ord]
  }
  a <- if (n <= 10L) 0.375 else 0.5
  theo <- stats::qnorm((seq_len(n) - a) / (n + 1.0 - 2.0 * a))

  all_v <- c(theo, vals, if (has_ci) c(lower, upper) else numeric(0))
  rng <- range(all_v[is.finite(all_v)])
  pad <- max(0.1, 0.04 * diff(rng))
  dom <- c(rng[1L] - pad, rng[2L] + pad)

  x_enc <- jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = jaspGraphsNg::vl_scale(domain = dom, zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("sample", title = "Standardized residuals", scale = jaspGraphsNg::vl_scale(domain = dom, zero = FALSE))

  ref_df <- data.frame(theoretical = dom, sample = dom)
  ref_line <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  layers <- list(ref_line)

  if (has_ci) {
    ci_df <- data.frame(theoretical = theo, lower = lower, upper = upper)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.0, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lower", title = "Standardized residuals", scale = jaspGraphsNg::vl_scale(domain = dom, zero = FALSE)),
        y2 = jaspGraphsNg::vl_field("upper")
      )
  }

  pts_df <- data.frame(
    `_row_id`   = rids,
    theoretical = theo,
    sample      = vals,
    check.names = FALSE
  )
  tt <- list(
    jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
    jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical Quantile"),
    jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Posterior Mean Residual")
  )
  if (has_ci) {
    pts_df$lower <- lower
    pts_df$upper <- upper
    tt <- c(tt, list(
      jaspGraphsNg::vl_tooltip("lower:Q", format = ".3f", title = "Lower CrI"),
      jaspGraphsNg::vl_tooltip("upper:Q", format = ".3f", title = "Upper CrI")
    ))
  }

  pts <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      y       = y_enc,
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.90, 0.25),
      size    = jaspGraphsNg::vl_cond("jasp_select", 62, 36),
      tooltip = tt
    ) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))

  layers[[length(layers) + 1L]] <- pts

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 3. Bayesian MCMC Diagnostic Plots (Pure Vega-Lite v6) ─────────────────────

.proc_mcmc_pool <- function(chain_mats, param) {
  unlist(lapply(chain_mats, function(m) as.numeric(m[, param])), use.names = FALSE)
}

.proc_mcmc_bin_counts <- function(x, edges) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  nb <- length(edges) - 1L
  if (length(x) == 0L || nb <= 0L) return(integer(max(0L, nb)))
  idx <- findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE)
  tabulate(idx, nbins = nb)
}

.proc_mcmc_kde <- function(x, n_grid = 256L) {
  v <- as.numeric(x)
  v <- v[is.finite(v)]
  if (length(v) < 2L || all(v == v[1L])) return(NULL)
  tryCatch(jaspGraphsNg::jg_fft_kde(v, n_grid = as.integer(n_grid)), error = function(e) NULL)
}

proc_plot_mcmc_density <- function(chain_mats, param,
                                   aggregated = TRUE,
                                   color_palette = "colorblind",
                                   show_legend = TRUE,
                                   x_title = param,
                                   y_title = "Density",
                                   width = 460L, height = 300L) {
  pal <- .proc_resolve_palette_name(color_palette)
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) x_title else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) y_title else NULL

  if (isTRUE(aggregated)) {
    all_v <- .proc_mcmc_pool(chain_mats, param)
    all_v <- all_v[is.finite(all_v)]
    kd <- .proc_mcmc_kde(all_v, n_grid = 256L)
    if (is.null(kd)) {
      v0 <- if (length(all_v) > 0L) all_v[1L] else 0.0
      return(
        jaspGraphsNg::vl_chart(data.frame(x = v0)) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE))
          ) |>
          jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
      )
    }
    df <- data.frame(x = kd$x, y = kd$y, ord = seq_along(kd$x))
    x_enc <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    y_enc <- jaspGraphsNg::vl_q("y", title = y_lbl, scale = jaspGraphsNg::vl_scale(zero = TRUE))
    tt <- list(
      jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param),
      jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
    )
    area <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    line <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("ord"), tooltip = tt)
    return(
      jaspGraphsNg::vl_layer(area, line) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  n_chains <- length(chain_mats)
  chain_levels <- paste("Chain", seq_len(n_chains))
  parts <- list()
  for (ci in seq_len(n_chains)) {
    v <- as.numeric(chain_mats[[ci]][, param])
    v <- v[is.finite(v)]
    kd <- .proc_mcmc_kde(v, n_grid = 192L)
    if (!is.null(kd)) {
      parts[[length(parts) + 1L]] <- data.frame(
        x = kd$x, y = kd$y, ord = seq_along(kd$x),
        chain = rep(chain_levels[ci], length(kd$x)),
        stringsAsFactors = FALSE
      )
    } else if (length(v) > 0L) {
      parts[[length(parts) + 1L]] <- data.frame(
        x = c(v[1L], v[1L]), y = c(0.0, 1.0), ord = c(1L, 2L),
        chain = rep(chain_levels[ci], 2L),
        stringsAsFactors = FALSE
      )
    }
  }
  df <- if (length(parts) > 0L) do.call(rbind, parts) else data.frame(x = 0.0, y = 0.0, ord = 1L, chain = "Chain 1")
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = pal)
  col_enc <- jaspGraphsNg::vl_n(
    "chain", title = "Chain", sort = chain_levels, scale = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y     = jaspGraphsNg::vl_q("y", title = y_lbl, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      color = col_enc,
      order = jaspGraphsNg::vl_q("ord"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

proc_plot_mcmc_histogram <- function(chain_mats, param,
                                     aggregated = TRUE,
                                     color_palette = "colorblind",
                                     show_legend = TRUE,
                                     x_title = param,
                                     y_title = "Counts",
                                     width = 460L, height = 300L) {
  pal <- .proc_resolve_palette_name(color_palette)
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) x_title else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) y_title else NULL

  all_v <- .proc_mcmc_pool(chain_mats, param)
  all_v <- all_v[is.finite(all_v)]
  edges <- jaspGraphsNg::jg_histogram_bin_edges(all_v, bin_width_type = "sturges")$edges
  b0 <- as.numeric(edges[-length(edges)])
  b1 <- as.numeric(edges[-1L])

  if (isTRUE(aggregated)) {
    cnts <- .proc_mcmc_bin_counts(all_v, edges)
    df <- data.frame(bin_start = b0, bin_end = b1, count = as.integer(cnts))
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.82, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_lbl,
                                  scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          x2 = jaspGraphsNg::vl_field("bin_end"),
          y  = jaspGraphsNg::vl_q("count", title = y_lbl),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".4f", title = "Bin start"),
            jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".4f", title = "Bin end"),
            jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  n_chains <- length(chain_mats)
  chain_levels <- paste("Chain", seq_len(n_chains))
  parts <- lapply(seq_len(n_chains), function(ci) {
    cnts <- .proc_mcmc_bin_counts(chain_mats[[ci]][, param], edges)
    data.frame(
      bin_start = b0, bin_end = b1, count = as.integer(cnts),
      chain = rep(chain_levels[ci], length(b0)),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, parts)
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = pal)
  col_enc <- jaspGraphsNg::vl_n(
    "chain", title = "Chain", sort = chain_levels, scale = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.50, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_lbl,
                                 scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("bin_end"),
      y     = jaspGraphsNg::vl_q("count", stack = NULL, title = y_lbl),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".4f", title = "Bin start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".4f", title = "Bin end"),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

proc_plot_mcmc_trace <- function(chain_mats, param,
                                 color_palette = "colorblind",
                                 show_legend = TRUE,
                                 width = 480L, height = 280L) {
  pal <- .proc_resolve_palette_name(color_palette)
  chain_list <- lapply(chain_mats, function(m) as.numeric(m[, param]))
  n_chains <- length(chain_list)
  chain_levels <- paste("Chain", seq_len(n_chains))
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = pal)

  jaspGraphsNg::jg_trace_plot(
    chains          = chain_list,
    parameter_label = param,
    x_label         = "Iteration",
    width           = as.integer(width),
    height          = as.integer(height)
  ) |>
    jaspGraphsNg::vl_encode(
      color = jaspGraphsNg::vl_n(
        "chain", title = "Chain", sort = chain_levels, scale = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      )
    )
}

proc_plot_mcmc_autocor <- function(chain_mats, param,
                                   max_lags = 20L,
                                   plot_type = c("lines", "bars"),
                                   color_palette = "colorblind",
                                   show_legend = TRUE,
                                   width = 480L, height = 300L) {
  plot_type <- match.arg(plot_type)
  pal <- .proc_resolve_palette_name(color_palette)
  n_chains <- length(chain_mats)
  n_iter <- nrow(chain_mats[[1L]])
  eff_lags <- max(1L, min(as.integer(max_lags), max(1L, n_iter - 1L)))
  lags <- seq.int(0L, eff_lags)
  chain_levels <- paste("Chain", seq_len(n_chains))

  calc_acf <- function(v) {
    v <- as.numeric(v)
    if (length(v) < 2L || !any(is.finite(v)) || all(v == v[1L], na.rm = TRUE)) {
      out <- rep(0.0, length(lags)); out[1L] <- 1.0; return(out)
    }
    raw <- tryCatch(
      as.numeric(stats::acf(v, type = "correlation", lag.max = eff_lags, plot = FALSE, na.action = stats::na.pass)$acf),
      error = function(e) c(1.0, rep(0.0, eff_lags))
    )
    if (length(raw) < length(lags)) raw <- c(raw, rep(0.0, length(lags) - length(raw)))
    raw[!is.finite(raw)] <- 0.0
    raw[seq_len(length(lags))]
  }

  acf_list <- lapply(seq_len(n_chains), function(ci) calc_acf(chain_mats[[ci]][, param]))

  if (identical(plot_type, "bars") && n_chains == 1L) {
    return(
      jaspGraphsNg::jg_acf_pacf(
        lags = lags, values = acf_list[[1L]],
        y_title = "Autocorrelation", x_title = "Lag",
        show_ci = FALSE, style = "bar",
        width = as.integer(width), height = as.integer(height)
      )
    )
  }

  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = pal)
  col_enc <- jaspGraphsNg::vl_n(
    "chain", title = "Chain", sort = chain_levels, scale = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )
  all_acf <- unlist(acf_list, use.names = FALSE)
  y_lo <- min(-0.1, min(all_acf, na.rm = TRUE) - 0.05)
  y_hi <- max(1.0, max(all_acf, na.rm = TRUE) + 0.05)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_lo, y_hi), zero = FALSE)
  y_enc <- jaspGraphsNg::vl_q("acf", title = "Autocorrelation", scale = y_scale)

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(y0 = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.1, opacity = 0.65, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = "Autocorrelation", scale = y_scale))

  if (identical(plot_type, "lines")) {
    df <- do.call(rbind, lapply(seq_len(n_chains), function(ci) {
      data.frame(lag = lags, acf = acf_list[[ci]], chain = rep(chain_levels[ci], length(lags)), stringsAsFactors = FALSE)
    }))
    lines <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("lag", title = "Lag",
                               scale = jaspGraphsNg::vl_scale(domain = c(0L, eff_lags), zero = FALSE),
                               axis = jaspGraphsNg::vl_axis(tickMinStep = 1L)),
        y = y_enc, color = col_enc, order = jaspGraphsNg::vl_q("lag"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
          jaspGraphsNg::vl_tooltip("lag:Q", format = "d", title = "Lag"),
          jaspGraphsNg::vl_tooltip("acf:Q", format = ".4f", title = "Autocorrelation")
        )
      )
    return(
      jaspGraphsNg::vl_layer(zero_rule, lines) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared") |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  lag_labels <- as.character(lags)
  tick_vals <- if (length(lag_labels) > 21L) {
    step <- max(1L, as.integer(ceiling(length(lag_labels) / 10L)))
    lag_labels[seq.int(1L, length(lag_labels), by = step)]
  } else {
    lag_labels
  }
  df <- do.call(rbind, lapply(seq_len(n_chains), function(ci) {
    data.frame(lag = lag_labels, acf = acf_list[[ci]], chain = rep(chain_levels[ci], length(lags)), stringsAsFactors = FALSE)
  }))
  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_o("lag", title = "Lag", sort = lag_labels,
                                   axis = jaspGraphsNg::vl_axis(values = tick_vals)),
      xOffset = jaspGraphsNg::vl_n("chain", sort = chain_levels),
      y       = y_enc,
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("lag:O", title = "Lag"),
        jaspGraphsNg::vl_tooltip("acf:Q", format = ".4f", title = "Autocorrelation")
      )
    )
  jaspGraphsNg::vl_layer(zero_rule, bars) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.proc_mcmc_kde2d <- function(x, y, n = 28L) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) return(NULL)
  hx <- jaspGraphsNg::jg_bw_nrd0(x)
  hy <- jaspGraphsNg::jg_bw_nrd0(y)
  if (!is.finite(hx) || hx <= 0 || !is.finite(hy) || hy <= 0) return(NULL)
  if (length(x) > 3000L) {
    keep <- unique(as.integer(round(seq(1L, length(x), length.out = 3000L))))
    x <- x[keep]; y <- y[keep]
  }
  gx <- seq(min(x) - 1.5 * hx, max(x) + 1.5 * hx, length.out = as.integer(n))
  gy <- seq(min(y) - 1.5 * hy, max(y) + 1.5 * hy, length.out = as.integer(n))
  z <- tcrossprod(stats::dnorm(outer(gx, x, "-") / hx), stats::dnorm(outer(gy, y, "-") / hy)) / (length(x) * hx * hy)
  list(x = gx, y = gy, z = z)
}

.proc_mcmc_bivariate_cell <- function(x, y, param_x, param_y,
                                      offdiag_type = c("hexagon", "contour"),
                                      color_palette = "colorblind",
                                      x_title = NULL, y_title = NULL,
                                      cell_size = 160L) {
  offdiag_type <- match.arg(offdiag_type)
  pal <- .proc_resolve_palette_name(color_palette)
  cont_scheme <- jaspGraphsNg::jg_resolve_continuous_scheme(pal)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]

  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) {
    pts <- data.frame(x = x, y = y)
    return(
      jaspGraphsNg::vl_chart(pts) |>
        jaspGraphsNg::vl_mark_circle(size = 24, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
    )
  }

  if (identical(offdiag_type, "contour")) {
    kd2 <- .proc_mcmc_kde2d(x, y, n = 28L)
    cl_fn <- tryCatch(getFromNamespace("contourLines", "grDevices"), error = function(e) NULL)
    if (!is.null(kd2) && is.function(cl_fn)) {
      cl <- tryCatch(cl_fn(kd2$x, kd2$y, kd2$z, nlevels = 7L), error = function(e) list())
      if (length(cl) > 0L) {
        df_c <- do.call(rbind, lapply(seq_along(cl), function(k) {
          seg <- cl[[k]]
          data.frame(
            x = as.numeric(seg$x), y = as.numeric(seg$y),
            level = rep(as.numeric(seg$level), length(seg$x)),
            path_id = rep(paste0("c", k), length(seg$x)),
            ord = seq_along(seg$x),
            stringsAsFactors = FALSE
          )
        }))
        return(
          jaspGraphsNg::vl_chart(df_c) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 1.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x      = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              y      = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              detail = jaspGraphsNg::vl_n("path_id"),
              order  = jaspGraphsNg::vl_q("ord"),
              color  = jaspGraphsNg::vl_q("level", scale = jaspGraphsNg::vl_scale(scheme = cont_scheme), legend = NULL),
              tooltip = list(
                jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param_x),
                jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = param_y),
                jaspGraphsNg::vl_tooltip("level:Q", format = ".4g", title = "Density")
              )
            ) |>
            jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
        )
      }
    }
  }

  nb <- 18L
  rx <- range(x); ry <- range(y)
  ex <- seq(rx[1L], rx[2L], length.out = nb + 1L)
  ey <- seq(ry[1L], ry[2L], length.out = nb + 1L)
  ix <- findInterval(x, ex, rightmost.closed = TRUE, all.inside = TRUE)
  iy <- findInterval(y, ey, rightmost.closed = TRUE, all.inside = TRUE)
  cnts <- tabulate((iy - 1L) * nb + ix, nbins = nb * nb)
  nz <- which(cnts > 0L)
  gy_i <- ((nz - 1L) %/% nb) + 1L
  gx_i <- ((nz - 1L) %% nb) + 1L
  df_hex <- data.frame(
    x0 = ex[gx_i], x1 = ex[gx_i + 1L],
    y0 = ey[gy_i], y1 = ey[gy_i + 1L],
    count = as.integer(cnts[nz]),
    density = as.numeric(cnts[nz]) / length(x)
  )
  jaspGraphsNg::vl_chart(df_hex) |>
    jaspGraphsNg::vl_mark_rect(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x0", bin = list(binned = TRUE), title = x_title,
                                 scale = jaspGraphsNg::vl_scale(domain = rx, zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("x1"),
      y     = jaspGraphsNg::vl_q("y0", bin = list(binned = TRUE), title = y_title,
                                 scale = jaspGraphsNg::vl_scale(domain = ry, zero = FALSE)),
      y2    = jaspGraphsNg::vl_field("y1"),
      color = jaspGraphsNg::vl_q("density", scale = jaspGraphsNg::vl_scale(scheme = cont_scheme), legend = NULL),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x0:Q", format = ".3f", title = paste0(param_x, " (low)")),
        jaspGraphsNg::vl_tooltip("y0:Q", format = ".3f", title = paste0(param_y, " (low)")),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Draws"),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
}

proc_plot_mcmc_bivariate <- function(chain_mats, all_params,
                                     diag_type = c("density", "histogram"),
                                     offdiag_type = c("hexagon", "contour"),
                                     color_palette = "colorblind") {
  diag_type <- match.arg(diag_type)
  offdiag_type <- match.arg(offdiag_type)
  # Cap matrix size to 10 parameters for readability & memory safety
  if (length(all_params) > 10L) all_params <- all_params[seq_len(10L)]
  n_p <- length(all_params)
  cell_size <- max(110L, min(190L, as.integer(round(580 / n_p))))
  pooled <- stats::setNames(lapply(all_params, function(p) .proc_mcmc_pool(chain_mats, p)), all_params)

  row_specs <- vector("list", n_p)
  for (i in seq_len(n_p)) {
    cells <- vector("list", n_p)
    for (j in seq_len(n_p)) {
      xt <- if (i == n_p) all_params[j] else NULL
      yt <- if (j == 1L) all_params[i] else NULL
      if (i == j) {
        cells[[j]] <- if (identical(diag_type, "density")) {
          proc_plot_mcmc_density(
            chain_mats, all_params[j], aggregated = TRUE,
            color_palette = color_palette, show_legend = FALSE,
            x_title = xt, y_title = yt, width = cell_size, height = cell_size
          )
        } else {
          proc_plot_mcmc_histogram(
            chain_mats, all_params[j], aggregated = TRUE,
            color_palette = color_palette, show_legend = FALSE,
            x_title = xt, y_title = yt, width = cell_size, height = cell_size
          )
        }
      } else {
        cells[[j]] <- .proc_mcmc_bivariate_cell(
          x = pooled[[all_params[j]]], y = pooled[[all_params[i]]],
          param_x = all_params[j], param_y = all_params[i],
          offdiag_type = offdiag_type, color_palette = color_palette,
          x_title = xt, y_title = yt, cell_size = cell_size
        )
      }
    }
    row_specs[[i]] <- jaspGraphsNg::vl_hconcat(cells, spacing = 8L)
  }

  spec <- jaspGraphsNg::vl_vconcat(row_specs, spacing = 8L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent", color = "independent")
  total_px <- as.integer(n_p * cell_size + max(0L, n_p - 1L) * 20L + 60L)
  list(spec = spec, width = total_px, height = total_px)
}
