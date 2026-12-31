# 100% pure `jaspGraphsNg` theme-free Vega-Lite v6 plots for `jaspProcessNg`:
#   - Conceptual & Statistical Process Path Diagrams (rectangular nodes, directed arrows,
#     moderation midpoint arrows, dashed Bezier covariance arcs, residual variance loops)
#   - Residuals vs. Predicted & Q-Q Standardized Residuals (Frequentist & Bayesian CrI)
#   - Bayesian MCMC diagnostics (Density, Histogram, Trace, Autocorrelation, Bivariate Matrix)
# Zero `ggplot2`, zero `ggraph`, zero `grid`, zero `jaspGraphs`, zero `jaspJags`.

# ── Palette, Spec Patching & Geometry Helpers ─────────────────────────────────

.proc_hex_luminance <- function(hex) {
  h <- sub("^#", "", trimws(as.character(hex)[1L]))
  if (nchar(h) != 6L || grepl("[^0-9A-Fa-f]", h)) return(0.5)
  (0.299 * strtoi(substr(h, 1L, 2L), 16L) +
   0.587 * strtoi(substr(h, 3L, 4L), 16L) +
   0.114 * strtoi(substr(h, 5L, 6L), 16L)) / 255.0
}

.proc_role_colors <- function(node_types, color_palette = "colorblind") {
  uniq_types <- unique(node_types[node_types != "Helper"])
  pal_types <- uniq_types[uniq_types != "Covariate"]
  cols <- character(0)
  if (length(pal_types) > 0L) {
    pal_hex <- jaspGraphsNg::jg_resolve_discrete_palette(color_palette, n = length(pal_types))
    cols[pal_types] <- pal_hex[seq_along(pal_types)]
  }
  if ("Covariate" %in% uniq_types) cols["Covariate"] <- "#D9D9D9"
  cols[uniq_types]
}

.proc_ray_box_t <- function(dx, dy, half_w, half_h) {
  tx <- if (abs(dx) > 1e-12) half_w / abs(dx) else Inf
  ty <- if (abs(dy) > 1e-12) half_h / abs(dy) else Inf
  min(tx, ty, 0.48)
}

.proc_chevron_points <- function(tip_x, tip_y, ux, uy, arrow_len = 0.095, half_angle = 0.42, arrow_id = "a1") {
  ca <- cos(half_angle)
  sa <- sin(half_angle)
  data.frame(
    x        = c(tip_x - arrow_len * (ux * ca - uy * sa), tip_x, tip_x - arrow_len * (ux * ca + uy * sa)),
    y        = c(tip_y - arrow_len * (ux * sa + uy * ca), tip_y, tip_y - arrow_len * (-ux * sa + uy * ca)),
    arrow_id = rep(arrow_id, 3L),
    ord      = 1:3,
    stringsAsFactors = FALSE
  )
}

.proc_arc_chevrons <- function(xs, ys, arrow_len, half_angle, id_prefix) {
  n <- length(xs)
  v1x <- xs[1L] - xs[2L]; v1y <- ys[1L] - ys[2L]
  l1 <- max(sqrt(v1x^2 + v1y^2), 1e-9)
  v2x <- xs[n] - xs[n - 1L]; v2y <- ys[n] - ys[n - 1L]
  l2 <- max(sqrt(v2x^2 + v2y^2), 1e-9)
  list(
    .proc_chevron_points(xs[1L], ys[1L], v1x / l1, v1y / l1, arrow_len, half_angle, paste0(id_prefix, "_s")),
    .proc_chevron_points(xs[n],  ys[n],  v2x / l2, v2y / l2, arrow_len, half_angle, paste0(id_prefix, "_e"))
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
  if (!any(grepl("[^\\x00-\\x7F]", lbls, perl = TRUE))) {
    return(unname(abbreviate(lbls, minlength = ml)))
  }
  raw_abbr <- vapply(lbls, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    if (!grepl("[^\\x00-\\x7F]", s, perl = TRUE)) return(unname(abbreviate(s, minlength = ml)))
    cleaned <- trimws(gsub("\\s+", "", s))
    if (nchar(cleaned, type = "chars") <= ml) cleaned else substr(cleaned, 1L, ml)
  }, character(1L), USE.NAMES = FALSE)
  make.unique(raw_abbr, sep = "")
}

.proc_patch_vl_layers <- function(spec, fn) {
  cls <- class(spec)
  s <- unclass(spec)
  if (!is.null(s$encoding)) s <- fn(s)
  if (is.list(s$layer)) {
    s$layer <- I(lapply(unclass(s$layer), function(ly) {
      ly_u <- unclass(ly)
      if (!is.null(ly_u$encoding)) ly_u <- fn(ly_u)
      ly_u
    }))
  }
  structure(s, class = cls)
}

.proc_set_chain_color <- function(spec, chain_levels, color_palette = "colorblind", show_legend = TRUE) {
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_palette)
  out <- .proc_patch_vl_layers(spec, function(node) {
    if (is.list(node$encoding$color) && isTRUE(node$encoding$color$field %in% c("chain", "group"))) {
      node$encoding$color <- jaspGraphsNg::vl_n(
        node$encoding$color$field, title = "Chain", sort = chain_levels, scale = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      )
    }
    node
  })
  if (!isTRUE(show_legend)) {
    cls <- class(out)
    s <- unclass(out)
    if (is.list(s$resolve) && is.list(s$resolve$legend)) {
      s$resolve$legend$color <- NULL
      if (length(s$resolve$legend) == 0L) s$resolve$legend <- NULL
      if (length(s$resolve) == 0L) s$resolve <- NULL
    }
    out <- structure(s, class = cls)
  }
  out
}

.proc_set_axis_titles <- function(spec, x_title = NULL, y_title = NULL, strip_color_legend = FALSE) {
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) as.character(x_title)[1L] else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) as.character(y_title)[1L] else NULL
  .proc_patch_vl_layers(spec, function(node) {
    if (is.list(node$encoding$x)) {
      if (is.null(x_lbl)) node$encoding$x["title"] <- list(NULL) else node$encoding$x$title <- x_lbl
    }
    if (is.list(node$encoding$y)) {
      if (is.null(y_lbl)) node$encoding$y["title"] <- list(NULL) else node$encoding$y$title <- y_lbl
    }
    if (isTRUE(strip_color_legend) && is.list(node$encoding$color)) {
      node$encoding$color["legend"] <- list(NULL)
    }
    node
  })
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
    return(list(spec = empty_spec, caption = NULL, width = as.integer(width), height = as.integer(height)))
  }

  vis_nodes$abbr <- .proc_abbreviate(vis_nodes$label, minlength = max(1L, as.integer(label_length %||% 3L)))
  half_w <- 0.28
  half_h <- 0.22

  edge_segs <- list()
  arrow_parts <- list()
  edge_lbls <- list()

  if (nrow(edges) > 0L) {
    edges <- edges[is.finite(edges$x0) & is.finite(edges$y0) & is.finite(edges$x1) & is.finite(edges$y1), , drop = FALSE]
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
    if (t_start + t_end >= 0.96) { t_start <- 0.2; t_end <- 0.2 }

    sx <- x0 + t_start * dx; sy <- y0 + t_start * dy
    ex <- x1 - t_end * dx;   ey <- y1 - t_end * dy

    src_lbl <- nodes$label[match(edges$source[i], nodes$name)]
    tgt_lbl <- nodes$label[match(edges$target[i], nodes$name)]
    path_desc <- if (isTRUE(edges$target_helper[i])) sprintf("%s (moderation)", src_lbl) else sprintf("%s \u2192 %s", src_lbl, tgt_lbl)
    est_txt <- if (is.finite(edges$par_est[i])) formatC(round(edges$par_est[i], 3L), format = "f", digits = 3L) else ""

    eid <- paste0("e", i)
    edge_segs[[length(edge_segs) + 1L]] <- data.frame(
      x = c(sx, ex), y = c(sy, ey), edge_id = c(eid, eid), ord = c(1L, 2L),
      path_desc = c(path_desc, path_desc),
      par_label = c(edges$par_name[i], edges$par_name[i]),
      est_text  = c(est_txt, est_txt),
      stringsAsFactors = FALSE
    )
    arrow_parts[[length(arrow_parts) + 1L]] <- .proc_chevron_points(
      ex, ey, ux, uy, arrow_len = 0.085, half_angle = 0.42, arrow_id = paste0("arr_", i)
    )

    elbl <- if (identical(type, "statistical")) {
      if (isTRUE(show_estimates) && nzchar(est_txt)) est_txt else edges$par_name[i]
    } else ""

    if (nzchar(elbl)) {
      lpos <- if (isTRUE(edges$source_cov[i])) min(0.5, max(0.32, (half_w + 0.28) / max(len, 0.5))) else 0.5
      nx <- -uy; ny <- ux
      if (ny < -0.1) { nx <- -nx; ny <- -ny }
      edge_lbls[[length(edge_lbls) + 1L]] <- data.frame(
        x = sx + lpos * (ex - sx) + 0.10 * nx,
        y = sy + lpos * (ey - sy) + 0.10 * ny,
        text = elbl, stringsAsFactors = FALSE
      )
    }
  }

  # Optional covariance arcs (`~~`) and residual variance self-loops (statistical path plot)
  cov_arc_parts <- list()
  cov_arrow_parts <- list()
  cov_lbls <- list()
  extra_xs <- numeric(0)
  extra_ys <- numeric(0)

  if (identical(type, "statistical") && nrow(cov_edges) > 0L) {
    if (isTRUE(show_covariances)) {
      arcs <- cov_edges[!cov_edges$is_loop, , drop = FALSE]
      cx_diag <- mean(range(vis_nodes$x))
      cy_diag <- mean(range(vis_nodes$y))
      for (i in seq_len(nrow(arcs))) {
        x0 <- arcs$x0[i]; y0 <- arcs$y0[i]
        x1 <- arcs$x1[i]; y1 <- arcs$y1[i]
        dx <- x1 - x0; dy <- y1 - y0
        len <- sqrt(dx * dx + dy * dy)
        if (!is.finite(len) || len < 1e-9) next
        nx <- -dy / len; ny <- dx / len
        bow <- min(0.55, max(0.28, 0.24 * len))
        mid_x <- 0.5 * (x0 + x1); mid_y <- 0.5 * (y0 + y1)
        if ((mid_x + nx * bow - cx_diag)^2 + (mid_y + ny * bow - cy_diag)^2 <
            (mid_x - nx * bow - cx_diag)^2 + (mid_y - ny * bow - cy_diag)^2) {
          nx <- -nx; ny <- -ny
        }
        cx <- mid_x + nx * bow; cy <- mid_y + ny * bow
        t0 <- .proc_ray_box_t(cx - x0, cy - y0, half_w + 0.02, half_h + 0.02)
        t1 <- .proc_ray_box_t(cx - x1, cy - y1, half_w + 0.02, half_h + 0.02)
        bz <- .proc_quad_bezier(x0 + t0 * (cx - x0), y0 + t0 * (cy - y0), cx, cy,
                                x1 + t1 * (cx - x1), y1 + t1 * (cy - y1), n = 25L)
        extra_xs <- c(extra_xs, bz$x); extra_ys <- c(extra_ys, bz$y)
        cov_arc_parts[[length(cov_arc_parts) + 1L]] <- data.frame(
          x = bz$x, y = bz$y, arc_id = rep(paste0("cov_", i), length(bz$x)),
          ord = seq_along(bz$x), stringsAsFactors = FALSE
        )
        cov_arrow_parts <- c(cov_arrow_parts, .proc_arc_chevrons(bz$x, bz$y, 0.065, 0.45, paste0("ca_", i)))
        if (isTRUE(show_estimates) && is.finite(arcs$par_est[i])) {
          cov_lbls[[length(cov_lbls) + 1L]] <- data.frame(
            x = bz$x[13L] + 0.08 * nx, y = bz$y[13L] + 0.08 * ny,
            text = formatC(round(arcs$par_est[i], 3L), format = "f", digits = 3L),
            stringsAsFactors = FALSE
          )
        }
      }
    }

    if (isTRUE(show_residual_variances)) {
      loops <- cov_edges[cov_edges$is_loop, , drop = FALSE]
      for (i in seq_len(nrow(loops))) {
        ang_center <- if (isTRUE(loops$is_dep[i])) pi / 4 else 3 * pi / 4
        ang_seq <- seq(ang_center - 1.15, ang_center + 1.15, length.out = 25L)
        cx_l <- loops$x0[i] + cos(ang_center) * (half_w + 0.14)
        cy_l <- loops$y0[i] + sin(ang_center) * (half_h + 0.14)
        r_l <- 0.16
        lx <- cx_l + r_l * cos(ang_seq)
        ly <- cy_l + r_l * sin(ang_seq)
        extra_xs <- c(extra_xs, lx); extra_ys <- c(extra_ys, ly)
        cov_arc_parts[[length(cov_arc_parts) + 1L]] <- data.frame(
          x = lx, y = ly, arc_id = rep(paste0("var_", i), length(lx)),
          ord = seq_along(lx), stringsAsFactors = FALSE
        )
        cov_arrow_parts <- c(cov_arrow_parts, .proc_arc_chevrons(lx, ly, 0.055, 0.48, paste0("va_", i)))
        if (isTRUE(show_estimates) && is.finite(loops$par_est[i])) {
          cov_lbls[[length(cov_lbls) + 1L]] <- data.frame(
            x = cx_l + (r_l + 0.11) * cos(ang_center),
            y = cy_l + (r_l + 0.11) * sin(ang_center),
            text = formatC(round(loops$par_est[i], 3L), format = "f", digits = 3L),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  # Compute shared canvas domains with margins
  df_el <- if (length(edge_lbls) > 0L) do.call(rbind, edge_lbls) else NULL
  df_cl <- if (length(cov_lbls) > 0L) do.call(rbind, cov_lbls) else NULL
  all_x <- c(vis_nodes$x - half_w, vis_nodes$x + half_w, extra_xs, df_el$x, df_cl$x)
  all_y <- c(vis_nodes$y - half_h, vis_nodes$y + half_h, extra_ys, df_el$y, df_cl$y)
  xr <- range(all_x[is.finite(all_x)])
  yr <- range(all_y[is.finite(all_y)])
  x_scale <- jaspGraphsNg::vl_scale(domain = xr + c(-1, 1) * max(0.32, 0.12 * diff(xr)), nice = FALSE, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = yr + c(-1, 1) * max(0.32, 0.14 * diff(yr)), nice = FALSE, zero = FALSE)
  x_enc <- function(f = "x") jaspGraphsNg::vl_q(f, title = NULL, axis = NULL, scale = x_scale)
  y_enc <- function(f = "y") jaspGraphsNg::vl_q(f, title = NULL, axis = NULL, scale = y_scale)

  layers <- list()

  # Layer 1: Optional covariance arcs & residual variance loops
  if (length(cov_arc_parts) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, cov_arc_parts)) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.3, strokeDash = c(4, 3), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc(), y = y_enc(), detail = jaspGraphsNg::vl_n("arc_id"), order = jaspGraphsNg::vl_q("ord"))
  }
  if (length(cov_arrow_parts) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, cov_arrow_parts)) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.2, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc(), y = y_enc(), detail = jaspGraphsNg::vl_n("arrow_id"), order = jaspGraphsNg::vl_q("ord"))
  }

  # Layer 2: Directed path edges & arrowheads
  if (length(edge_segs) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, edge_segs)) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc(), y = y_enc(), detail = jaspGraphsNg::vl_n("edge_id"), order = jaspGraphsNg::vl_q("ord"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("path_desc:N", title = "Path"),
          jaspGraphsNg::vl_tooltip("par_label:N", title = "Parameter"),
          jaspGraphsNg::vl_tooltip("est_text:N", title = "Estimate")
        )
      )
  }
  if (length(arrow_parts) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, arrow_parts)) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc(), y = y_enc(), detail = jaspGraphsNg::vl_n("arrow_id"), order = jaspGraphsNg::vl_q("ord"))
  }

  # Layer 3 & 4: Rectangular variable nodes & centered interior labels
  role_cols <- .proc_role_colors(vis_nodes$node_type, color_palette)
  role_levels <- names(role_cols)
  vis_nodes$x0 <- vis_nodes$x - half_w; vis_nodes$x1 <- vis_nodes$x + half_w
  vis_nodes$y0 <- vis_nodes$y - half_h; vis_nodes$y1 <- vis_nodes$y + half_h

  if (isTRUE(use_color_palette)) {
    vis_nodes$fill_hex <- unname(role_cols[vis_nodes$node_type])
    vis_nodes$text_col <- vapply(vis_nodes$fill_hex, function(h) if (.proc_hex_luminance(h) < 0.52) "#ffffff" else "#111827", character(1L))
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

  rect_mark <- if (isTRUE(use_color_palette)) {
    jaspGraphsNg::vl_chart(vis_nodes) |> jaspGraphsNg::vl_mark_rect(strokeWidth = 1.6, cornerRadius = 3, clip = TRUE)
  } else {
    jaspGraphsNg::vl_chart(vis_nodes) |> jaspGraphsNg::vl_mark_rect(fillOpacity = 0.0, strokeWidth = 1.6, cornerRadius = 3, clip = TRUE)
  }
  rect_enc <- list(x = x_enc("x0"), x2 = jaspGraphsNg::vl_field("x1"), y = y_enc("y0"), y2 = jaspGraphsNg::vl_field("y1"), tooltip = node_tt)
  if (has_color_legend) {
    rect_enc$fill <- jaspGraphsNg::vl_n(
      "node_type", title = "Variable Role", sort = role_levels,
      scale  = jaspGraphsNg::vl_scale(domain = I(as.list(role_levels)), range = I(as.list(unname(role_cols)))),
      legend = jaspGraphsNg::vl_legend(title = "Variable Role")
    )
  } else if (isTRUE(use_color_palette)) {
    rect_enc$fill <- jaspGraphsNg::vl_field("fill_hex", type = "nominal", scale = NULL, legend = NULL)
  }
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(rect_mark), rect_enc))

  txt_enc <- list(x = x_enc(), y = y_enc(), text = jaspGraphsNg::vl_text("abbr"), tooltip = node_tt)
  if (isTRUE(use_color_palette)) {
    txt_enc$color <- jaspGraphsNg::vl_field("text_col", type = "nominal", scale = NULL, legend = NULL)
  }
  layers[[length(layers) + 1L]] <- do.call(
    jaspGraphsNg::vl_encode,
    c(list(jaspGraphsNg::vl_chart(vis_nodes) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontWeight = "bold", fontSize = 12L, clip = TRUE)), txt_enc)
  )

  # Layer 5: Edge parameter / estimate labels (statistical path plot)
  if (!is.null(df_el)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_el) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 11L, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc(), y = y_enc(), text = jaspGraphsNg::vl_text("text"))
  }
  if (!is.null(df_cl)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_cl) |>
      jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 10L, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc(), y = y_enc(), text = jaspGraphsNg::vl_text("text"))
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(x = "shared", y = "shared", color = "independent") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  caption <- if (isTRUE(legend_labels)) {
    ord_n <- order(vis_nodes$label)
    paste(unique(paste0(vis_nodes$abbr[ord_n], " = ", vis_nodes$label[ord_n])), collapse = "; ")
  } else NULL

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

  vals <- vals[ok]; rids <- rids[ok]
  if (has_ci) { lower <- as.numeric(lower)[ok]; upper <- as.numeric(upper)[ok] }

  n <- length(vals)
  if (n < 2L) {
    return(
      jaspGraphsNg::vl_chart(data.frame(x = 0, y = 0, txt = "Insufficient residuals for Q-Q plot")) |>
        jaspGraphsNg::vl_mark_text() |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = "Theoretical Quantiles"),
          y = jaspGraphsNg::vl_q("y", title = "Standardized residuals"),
          text = jaspGraphsNg::vl_text("txt")
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  ord <- order(vals)
  vals <- vals[ord]; rids <- rids[ord]
  if (has_ci) { lower <- lower[ord]; upper <- upper[ord] }
  theo <- stats::qnorm(jaspStatsNg::js_plotting_positions(n, method = if (n <= 10L) "blom" else "hazen"))

  all_v <- c(theo, vals, if (has_ci) c(lower, upper) else numeric(0))
  rng <- range(all_v[is.finite(all_v)])
  dom <- rng + c(-1, 1) * max(0.1, 0.04 * diff(rng))
  dom_sc <- jaspGraphsNg::vl_scale(domain = dom, zero = FALSE)

  x_enc <- jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = dom_sc)
  y_enc <- jaspGraphsNg::vl_q("sample", title = "Standardized residuals", scale = dom_sc)

  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(theoretical = dom, sample = dom)) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  )

  if (has_ci) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(theoretical = theo, lower = lower, upper = upper)) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.0, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lower", title = "Standardized residuals", scale = dom_sc),
        y2 = jaspGraphsNg::vl_field("upper")
      )
  }

  pts_df <- data.frame(`_row_id` = rids, theoretical = theo, sample = vals, check.names = FALSE)
  tt <- list(
    jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
    jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical Quantile"),
    jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Posterior Mean Residual")
  )
  if (has_ci) {
    pts_df$lower <- lower; pts_df$upper <- upper
    tt <- c(tt, list(
      jaspGraphsNg::vl_tooltip("lower:Q", format = ".3f", title = "Lower CrI"),
      jaspGraphsNg::vl_tooltip("upper:Q", format = ".3f", title = "Upper CrI")
    ))
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = y_enc,
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.90, 0.25),
      size    = jaspGraphsNg::vl_cond("jasp_select", 62, 36),
      tooltip = tt
    ) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 3. Bayesian MCMC Diagnostic Plots (Pure `jaspGraphsNg` + `jaspBayesNg`) ───

.proc_mcmc_pool <- function(chain_mats, param) {
  unlist(lapply(chain_mats, function(m) as.numeric(m[, param])), use.names = FALSE)
}

.proc_mcmc_bin_counts <- function(x, edges) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  nb <- length(edges) - 1L
  if (length(x) == 0L || nb <= 0L) return(integer(max(0L, nb)))
  tabulate(findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE), nbins = nb)
}

proc_plot_mcmc_density <- function(chain_mats, param,
                                   aggregated = TRUE,
                                   color_palette = "colorblind",
                                   show_legend = TRUE,
                                   x_title = param,
                                   y_title = "Density",
                                   width = 460L, height = 300L) {
  if (isTRUE(aggregated)) {
    all_v <- .proc_mcmc_pool(chain_mats, param)
    all_v <- all_v[is.finite(all_v)]
    kd <- if (length(all_v) >= 2L && !all(all_v == all_v[1L])) {
      tryCatch(jaspGraphsNg::jg_fft_kde(all_v, n_grid = 256L), error = function(e) NULL)
    } else NULL
    if (is.null(kd)) {
      v0 <- if (length(all_v) > 0L) all_v[1L] else 0.0
      return(
        jaspGraphsNg::vl_chart(data.frame(x = v0)) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))) |>
          jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
      )
    }
    return(
      jaspGraphsNg::jg_distribution_plot(
        x = kd$x, y = kd$y, type = "continuous", curve_label = "Density",
        x_label = x_title %||% "", y_label = y_title %||% "",
        width = as.integer(width), height = as.integer(height)
      ) |> .proc_set_axis_titles(x_title, y_title)
    )
  }

  chain_list <- lapply(chain_mats, function(m) as.numeric(m[, param]))
  jaspGraphsNg::jg_mcmc_density(
    chains          = chain_list,
    parameter_label = x_title %||% param,
    width           = as.integer(width),
    height          = as.integer(height)
  ) |>
    .proc_set_chain_color(paste("Chain", seq_along(chain_list)), color_palette, show_legend) |>
    .proc_set_axis_titles(x_title, y_title)
}

proc_plot_mcmc_histogram <- function(chain_mats, param,
                                     aggregated = TRUE,
                                     color_palette = "colorblind",
                                     show_legend = TRUE,
                                     x_title = param,
                                     y_title = "Counts",
                                     width = 460L, height = 300L) {
  all_v <- .proc_mcmc_pool(chain_mats, param)
  all_v <- all_v[is.finite(all_v)]
  if (length(all_v) == 0L) all_v <- 0.0
  edges <- jaspGraphsNg::jg_histogram_bin_edges(all_v, bin_width_type = "sturges")$edges

  if (isTRUE(aggregated)) {
    return(
      jaspGraphsNg::jg_histogram(
        values  = all_v,
        breaks  = edges,
        x_label = x_title %||% "",
        y_label = y_title %||% "",
        density = FALSE,
        width   = as.integer(width),
        height  = as.integer(height)
      ) |> .proc_set_axis_titles(x_title, y_title)
    )
  }

  b0 <- as.numeric(edges[-length(edges)])
  b1 <- as.numeric(edges[-1L])
  n_chains <- length(chain_mats)
  chain_levels <- paste("Chain", seq_len(n_chains))
  df <- do.call(rbind, lapply(seq_len(n_chains), function(ci) {
    data.frame(
      bin_start = b0, bin_end = b1,
      count = as.integer(.proc_mcmc_bin_counts(chain_mats[[ci]][, param], edges)),
      chain = rep(chain_levels[ci], length(b0)),
      stringsAsFactors = FALSE
    )
  }))
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_palette)
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.50, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_title,
                                 scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("bin_end"),
      y     = jaspGraphsNg::vl_q("count", stack = NULL, title = y_title),
      color = jaspGraphsNg::vl_n(
        "chain", title = "Chain", sort = chain_levels, scale = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      ),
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
  chain_list <- lapply(chain_mats, function(m) as.numeric(m[, param]))
  jaspGraphsNg::jg_trace_plot(
    chains          = chain_list,
    parameter_label = param,
    x_label         = "Iteration",
    width           = as.integer(width),
    height          = as.integer(height)
  ) |> .proc_set_chain_color(paste("Chain", seq_along(chain_list)), color_palette, show_legend)
}

proc_plot_mcmc_autocor <- function(chain_mats, param,
                                   max_lags = 20L,
                                   plot_type = c("lines", "bars"),
                                   color_palette = "colorblind",
                                   show_legend = TRUE,
                                   width = 480L, height = 300L) {
  plot_type <- match.arg(plot_type)
  chain_list <- lapply(chain_mats, function(m) as.numeric(m[, param]))
  n_chains <- length(chain_list)
  eff_lags <- max(1L, min(as.integer(max_lags), max(1L, nrow(chain_mats[[1L]]) - 1L)))
  chain_levels <- paste("Chain", seq_len(n_chains))

  if (identical(plot_type, "bars")) {
    if (n_chains == 1L) {
      acf_df <- jaspBayesNg::jb_mcmc_diagnostics(chain_list, max_lag = eff_lags)$acf
      acf_v <- as.numeric(acf_df$acf); acf_v[!is.finite(acf_v)] <- 0.0
      return(jaspGraphsNg::jg_acf_pacf(
        lags = acf_df$lag, values = acf_v,
        y_title = "Autocorrelation", x_title = "Lag",
        show_ci = FALSE, style = "bar",
        width = as.integer(width), height = as.integer(height)
      ))
    }
    return(
      jaspGraphsNg::jg_mcmc_autocorr(
        chains          = chain_list,
        parameter_label = param,
        max_lag         = eff_lags,
        width           = as.integer(width),
        height          = as.integer(height)
      ) |> .proc_set_chain_color(chain_levels, color_palette, show_legend)
    )
  }

  acf_df <- jaspBayesNg::jb_mcmc_diagnostics(chain_list, max_lag = eff_lags)$acf
  acf_df$acf[!is.finite(acf_df$acf)] <- 0.0
  acf_df$chain <- chain_levels[acf_df$chain]

  jaspGraphsNg::jg_curve_with_bands(
    df          = acf_df,
    x           = "lag",
    y           = "acf",
    group       = "chain",
    hlines      = 0.0,
    x_label     = "Lag",
    y_label     = "Autocorrelation",
    group_label = "Chain",
    group_order = chain_levels,
    x_scale     = jaspGraphsNg::vl_scale(domain = c(0L, eff_lags), zero = FALSE),
    y_scale     = jaspGraphsNg::vl_scale(
      domain = c(min(-0.1, min(acf_df$acf) - 0.05), max(1.0, max(acf_df$acf) + 0.05)),
      zero   = FALSE
    ),
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = isTRUE(show_legend)
  ) |> .proc_set_chain_color(chain_levels, color_palette, show_legend)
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
  cont_scheme <- jaspGraphsNg::jg_resolve_continuous_scheme(color_palette)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]

  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) {
    if (length(x) == 0L) { x <- 0.0; y <- 0.0 }
    return(
      jaspGraphsNg::jg_scatter(
        x = x, y = y, x_label = x_title %||% "", y_label = y_title %||% "",
        selectable = FALSE, width = as.integer(cell_size), height = as.integer(cell_size)
      ) |> .proc_set_axis_titles(x_title, y_title)
    )
  }

  if (identical(offdiag_type, "contour")) {
    kd2 <- .proc_mcmc_kde2d(x, y, n = 28L)
    if (!is.null(kd2) && max(kd2$z) > min(kd2$z)) {
      grid_df <- data.frame(
        x = rep(kd2$x, times = length(kd2$y)),
        y = rep(kd2$y, each = length(kd2$x)),
        z = as.numeric(kd2$z)
      )
      sp_c <- tryCatch(
        jaspGraphsNg::jg_contour_plot(
          grid_df = grid_df, x_label = x_title %||% "", y_label = y_title %||% "",
          z_label = "Density", levels = 7L,
          show_heatmap = FALSE, show_lines = TRUE, show_labels = FALSE,
          color_scheme = cont_scheme, width = as.integer(cell_size), height = as.integer(cell_size)
        ) |> .proc_set_axis_titles(x_title, y_title, strip_color_legend = TRUE),
        error = function(e) NULL
      )
      if (!is.null(sp_c)) return(sp_c)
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
    x0 = ex[gx_i], x1 = ex[gx_i + 1L], y0 = ey[gy_i], y1 = ey[gy_i + 1L],
    count = as.integer(cnts[nz]), density = as.numeric(cnts[nz]) / length(x)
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
  if (length(all_params) > 10L) all_params <- all_params[seq_len(10L)]
  n_p <- length(all_params)
  cell_size <- max(110L, min(190L, as.integer(round(580 / n_p))))
  pooled <- stats::setNames(lapply(all_params, function(p) .proc_mcmc_pool(chain_mats, p)), all_params)
  diag_fn <- if (identical(diag_type, "density")) proc_plot_mcmc_density else proc_plot_mcmc_histogram

  row_specs <- lapply(seq_len(n_p), function(i) {
    cells <- lapply(seq_len(n_p), function(j) {
      xt <- if (i == n_p) all_params[j] else NULL
      yt <- if (j == 1L) all_params[i] else NULL
      if (i == j) {
        diag_fn(chain_mats, all_params[j], aggregated = TRUE, color_palette = color_palette,
                show_legend = FALSE, x_title = xt, y_title = yt, width = cell_size, height = cell_size)
      } else {
        .proc_mcmc_bivariate_cell(
          x = pooled[[all_params[j]]], y = pooled[[all_params[i]]],
          param_x = all_params[j], param_y = all_params[i],
          offdiag_type = offdiag_type, color_palette = color_palette,
          x_title = xt, y_title = yt, cell_size = cell_size
        )
      }
    })
    jaspGraphsNg::vl_hconcat(cells, spacing = 8L)
  })

  spec <- jaspGraphsNg::vl_vconcat(row_specs, spacing = 8L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent", color = "independent")
  total_px <- as.integer(n_p * cell_size + max(0L, n_p - 1L) * 20L + 60L)
  list(spec = spec, width = total_px, height = total_px)
}
