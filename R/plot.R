#' Plot a TCS network
#'
#' Draws the haplotype network. Sampled haplotypes are circles whose area is
#' proportional to frequency. When the network was built with `pop`, they
#' are pie charts of group membership. Unsampled intermediate haplotypes are
#' small dots, and connections beyond the parsimony limit (relaxed mode) are
#' dashed.
#'
#' @param x A `tcs_network`.
#' @param interactive If `TRUE`, returns an interactive `visNetwork` widget
#'   (zoom, drag, hover for members); otherwise a `ggplot2` plot.
#' @param labels Show haplotype labels (static plot).
#' @param layout Layout function taking an igraph graph and returning a
#'   two-column matrix. The default is stress majorisation, which keeps
#'   one-step edges at near-equal length (sparse stress with 100 pivots for
#'   networks of more than 3,000 nodes, to keep memory in check).
#' @param mutations Show the character change(s) on each link: in the
#'   static plot as labels (for example `A123G`, alignment column 123 from A
#'   to G); in the interactive plot as link labels. Hovering over a link in
#'   the interactive plot always shows its changes. See [edge_mutations()].
#' @param offset Added to alignment column numbers in mutation labels (for
#'   reference-genome coordinates).
#' @param highlight_sites Alignment columns to highlight: every link where
#'   one of these sites changes is drawn in red and labelled, so parallel
#'   changes (homoplasies, see [homoplasy_sites()]) stand out.
#' @param edge_colour `"type"` colours links by the kind of change
#'   (transition, transversion, indel); `"effect"` by synonymous or
#'   nonsynonymous change (needs `frame`); `"none"` (default) draws them
#'   grey.
#' @param frame Reading frame for `edge_colour = "effect"`: the alignment
#'   column where the first complete codon starts (1, 2 or 3).
#' @param color_by Metadata column used to colour the haplotypes (for
#'   example `"location"` or `"phenotype"`), or `"sample"`. A categorical
#'   column gives pie charts of the share of each category in each
#'   haplotype; a numeric column colours each haplotype by its (weighted) mean
#'   value. Defaults to the `pop` grouping given to [tcs()], if any.
#' @param palette Optional vector of colours for the groups (named by group
#'   to fix the colour of each group). By default a colour-blind-safe
#'   palette.
#' @param seed Random seed for the layout.
#' @param scale_bar Draw a scale bar of mutational steps. Every edge in the
#'   network is one mutational step and the default stress layout keeps
#'   edges close to equal length, so distances in the plot are close to
#'   numbers of steps.
#' @param scale_steps Length of the scale bar in steps. By default 1, 2, 5,
#'   10, ... chosen from the size of the network.
#' @param step_labels Label each connection between haplotypes (or branch
#'   points) that is longer than one step with its number of mutational
#'   steps.
#' @param collapse Connections (runs of unsampled intermediates) longer than
#'   this many steps are drawn shortened, as a single edge `collapse` steps
#'   long, and always labelled with their true number of steps. This keeps
#'   very long branches (common with `connect_all = TRUE`) from dwarfing the
#'   rest of the network. Use `Inf` to draw every branch at full length.
#' @param ... Unused.
#' @return A `ggplot` object or a `visNetwork` htmlwidget.
#' @export
plot.tcs_network <- function(x, interactive = FALSE, labels = TRUE,
                             layout = NULL, palette = NULL, seed = 1,
                             scale_bar = FALSE, scale_steps = NULL,
                             step_labels = FALSE, collapse = 10,
                             color_by = NULL, mutations = FALSE, offset = 0,
                             highlight_sites = NULL,
                             edge_colour = c("none", "type", "effect"),
                             frame = NULL, ...) {
  edge_colour <- match.arg(edge_colour)
  if (edge_colour == "effect" && is.null(frame)) {
    stop("edge_colour = \"effect\" needs the reading `frame` (1, 2 or 3)")
  }
  grp <- .colour_groups(x, color_by)
  if (interactive) {
    return(.plot_interactive(x, palette = palette, grp = grp,
                             mutations = mutations, offset = offset,
                             highlight_sites = highlight_sites))
  }
  dg <- .display_graph(x$graph, collapse)
  g <- dg$graph
  xy <- .layout(g, layout, seed)
  v <- igraph::as_data_frame(g, what = "vertices")
  v$x <- xy[, 1]
  v$y <- xy[, 2]
  sampled <- v$type == "sampled"
  maxf <- max(v$frequency[sampled])
  v$r <- ifelse(sampled, 0.18 + 0.32 * sqrt(v$frequency / maxf), 0.06)

  el <- igraph::as_edgelist(g, names = FALSE)
  e <- data.frame(x = xy[el[, 1], 1], y = xy[el[, 1], 2],
                  xend = xy[el[, 2], 1], yend = xy[el[, 2], 2],
                  beyond = igraph::E(g)$beyond_limit,
                  steps = igraph::E(g)$steps)
  need_changes <- mutations || length(highlight_sites) || edge_colour != "none"
  if (need_changes) {
    eln <- igraph::as_edgelist(g, names = TRUE)
    ch <- .pair_changes(x, eln[, 1], eln[, 2], offset)
    e$mut <- vapply(ch, function(d) paste(paste0(d$from_state, d$site, d$to_state),
                                          collapse = "\n"), "")
    e$type <- vapply(ch, function(d) {
      ty <- unique(.change_type(d$from_state, d$to_state))
      if (length(ty) == 1) ty else if (length(ty)) "several" else "none"
    }, "")
    e$hit <- vapply(ch, function(d) any(d$site %in% highlight_sites), TRUE)
    if (edge_colour == "effect") {
      e$type <- vapply(seq_along(ch), function(i) {
        d <- ch[[i]]
        if (!nrow(d)) return("none")
        ef <- .codon_effect(x, data.frame(from = eln[i, 1], to = eln[i, 2],
                                          site = d$site), frame, offset)$effect
        ef <- unique(ef[!is.na(ef)])
        if (length(ef) == 1) ef else if (length(ef)) "several" else "none"
      }, "")
    }
  }

  p <- ggplot2::ggplot()
  if (edge_colour != "none") {
    p <- p + ggplot2::geom_segment(
      data = e,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend, linetype = .data$beyond,
                   colour = .data$type),
      linewidth = 0.8) +
      ggplot2::scale_colour_manual(
        name = "change", values = c(transition = "#0072B2",
                                     transversion = "#D55E00",
                                     indel = "grey55", several = "#7A5195",
                                     synonymous = "#009E73",
                                     nonsynonymous = "#CC79A7",
                                     none = "grey70")) +
      ggplot2::guides(linetype = "none")
  } else {
    p <- p + ggplot2::geom_segment(
      data = e,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend, linetype = .data$beyond),
      colour = "grey45", linewidth = 0.5, show.legend = FALSE)
  }
  if (length(highlight_sites) && any(e$hit)) {
    p <- p + ggplot2::geom_segment(
      data = e[e$hit, ],
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend),
      colour = "#E4003A", linewidth = 1.8, lineend = "round")
  }
  p <- p +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid",
                                              `TRUE` = "22"))

  vs <- v[sampled, ]
  if (!is.null(grp$numeric)) {
    vs$value <- grp$numeric[vs$name]
    p <- p + ggforce::geom_circle(
      data = vs, ggplot2::aes(x0 = .data$x, y0 = .data$y, r = .data$r,
                              fill = .data$value),
      colour = "white") +
      ggplot2::scale_fill_viridis_c(name = grp$name, na.value = "grey80")
  } else if (!is.null(grp$table)) {
    pt <- as.data.frame(grp$table, stringsAsFactors = FALSE)
    pt <- pt[pt$Freq > 0, ]
    pt <- pt[order(match(pt$haplotype, vs$name), pt$group), ]
    tot <- stats::ave(pt$Freq, pt$haplotype, FUN = sum)
    cum <- stats::ave(pt$Freq, pt$haplotype, FUN = cumsum)
    pt$end <- 2 * pi * cum / tot
    pt$start <- pt$end - 2 * pi * pt$Freq / tot
    m <- match(pt$haplotype, vs$name)
    pt$x0 <- vs$x[m]; pt$y0 <- vs$y[m]; pt$r <- vs$r[m]
    p <- p + ggforce::geom_arc_bar(
      data = pt,
      ggplot2::aes(x0 = .data$x0, y0 = .data$y0, r0 = 0, r = .data$r,
                   start = .data$start, end = .data$end, fill = .data$group),
      colour = NA) +
      ggplot2::labs(fill = grp$name)
    # Thin white dividers only between slices of multi-group pies.
    multi <- pt[stats::ave(pt$Freq, pt$haplotype, FUN = length) > 1, ]
    if (nrow(multi)) {
      multi$xend <- multi$x0 + multi$r * sin(multi$start)
      multi$yend <- multi$y0 + multi$r * cos(multi$start)
      p <- p + ggplot2::geom_segment(
        data = multi,
        ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$xend,
                     yend = .data$yend),
        colour = "white", linewidth = 0.4)
    }
    p <- p + ggplot2::scale_fill_manual(
      values = .group_palette(colnames(grp$table), palette))
  } else {
    p <- p + ggforce::geom_circle(
      data = vs, ggplot2::aes(x0 = .data$x, y0 = .data$y, r = .data$r),
      fill = "#3B7BBF", colour = "white")
  }
  vi <- v[!sampled, ]
  if (nrow(vi)) {
    p <- p + ggforce::geom_circle(
      data = vi, ggplot2::aes(x0 = .data$x, y0 = .data$y, r = .data$r),
      fill = "grey20", colour = NA)
  }
  if (labels) {
    p <- p + ggplot2::geom_text(
      data = vs, ggplot2::aes(x = .data$x, y = .data$y + .data$r + 0.12,
                              label = .data$name),
      size = 3, colour = "grey20")
  }
  if (need_changes && (mutations || length(highlight_sites))) {
    ml <- if (mutations) e[e$steps == 1 & nzchar(e$mut), , drop = FALSE] else
      e[e$hit & e$steps == 1, , drop = FALSE]
    if (nrow(ml)) {
      ml$lx <- (ml$x + ml$xend) / 2
      ml$ly <- (ml$y + ml$yend) / 2
      p <- p + ggplot2::geom_label(
        data = ml, ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$mut),
        size = 2.1, colour = ifelse(ml$hit, "#E4003A", "grey25"),
        fill = grDevices::adjustcolor("white", 0.8), label.size = 0,
        label.padding = ggplot2::unit(0.05, "lines"), lineheight = 0.85)
    }
  }
  # Shortened long branches: always labelled with their true length.
  lab <- e[e$steps > 1, , drop = FALSE]
  if (step_labels) {
    ch <- .step_chains(g)
    if (nrow(ch)) {
      lab <- rbind(lab, data.frame(
        x = xy[ch$mid, 1], y = xy[ch$mid, 2], xend = xy[ch$mid, 1],
        yend = xy[ch$mid, 2], beyond = FALSE, steps = ch$steps))
    }
  }
  if (nrow(lab)) {
    lab$lx <- (lab$x + lab$xend) / 2
    lab$ly <- (lab$y + lab$yend) / 2
    p <- p + ggplot2::geom_label(
      data = lab, ggplot2::aes(x = .data$lx, y = .data$ly,
                               label = .data$steps),
      size = 2.6, colour = "grey15", fill = "white", label.size = 0,
      label.padding = ggplot2::unit(0.1, "lines"))
  }
  if (scale_bar && igraph::ecount(g) > 0) {
    unit <- stats::median(sqrt((e$xend - e$x)^2 + (e$yend - e$y)^2)[e$steps == 1])
    if (!is.finite(unit)) unit <- 1
    span <- max(diff(range(xy[, 1])), diff(range(xy[, 2])), unit)
    if (is.null(scale_steps)) {
      nice <- c(1, 2, 5, 10, 20, 50, 100)
      scale_steps <- max(nice[nice <= max(1, span / unit / 5)])
    }
    len <- scale_steps * unit
    pad <- 0.04 * span
    x0 <- min(xy[, 1])
    y0 <- min(xy[, 2]) - 0.6 - pad
    tick <- 0.012 * span + 0.05
    p <- p +
      ggplot2::annotate("segment", x = x0, xend = x0 + len, y = y0, yend = y0,
                        linewidth = 0.8, colour = "grey15") +
      ggplot2::annotate("segment", x = c(x0, x0 + len), xend = c(x0, x0 + len),
                        y = y0 - tick, yend = y0 + tick, linewidth = 0.8,
                        colour = "grey15") +
      ggplot2::annotate(
        "text", x = x0 + len / 2, y = y0 - tick - 0.02 * span - 0.15,
        vjust = 1, size = 3, colour = "grey15",
        label = paste(scale_steps,
                      if (scale_steps == 1) "mutational step" else "mutational steps"))
  }
  if (dg$n_collapsed > 0) {
    p <- p + ggplot2::labs(caption = sprintf(
      "Branches longer than %s steps are drawn shortened; numbers give their true length.",
      collapse))
  }
  p + ggplot2::coord_equal() + ggplot2::theme_void() +
    ggplot2::theme(legend.position = "right")
}

# Paths between "key" vertices (sampled haplotypes and branch points) that
# run through unbranched intermediates; returns their length in steps and a
# middle vertex for placing a label. Only paths longer than one step.
.step_chains <- function(g, paths = FALSE) {
  deg <- igraph::degree(g)
  type <- igraph::V(g)$type
  key <- type == "sampled" | deg != 2
  if (!is.null(igraph::E(g)$steps)) {
    # endpoints of already shortened edges are key vertices too
    el <- igraph::as_edgelist(g, names = FALSE)[igraph::E(g)$steps > 1, ,
                                                drop = FALSE]
    key[as.vector(el)] <- TRUE
  }
  adj <- igraph::as_adj_list(g, mode = "all")
  out <- list()
  seen <- new.env()
  for (s in which(key)) {
    for (nb in as.integer(adj[[s]])) {
      path <- c(s, nb)
      prev <- s
      cur <- nb
      while (!key[cur]) {
        nxt <- setdiff(as.integer(adj[[cur]]), prev)
        if (!length(nxt)) break
        prev <- cur
        cur <- nxt[1]
        path <- c(path, cur)
      }
      np <- length(path)
      id <- paste(c(sort(c(path[1], path[np])), sort(c(path[2], path[np - 1L]))),
                  collapse = "-")
      if (length(path) > 2 && is.null(seen[[id]])) {
        assign(id, TRUE, envir = seen)
        row <- data.frame(from = s, to = cur, steps = length(path) - 1L,
                          mid = path[ceiling(length(path) / 2)])
        if (paths) row$path <- I(list(path))
        out[[length(out) + 1L]] <- row
      }
    }
  }
  if (!length(out)) {
    return(data.frame(from = integer(0), to = integer(0), steps = integer(0),
                      mid = integer(0)))
  }
  do.call(rbind, out)
}

.layout <- function(g, layout, seed) {
  set.seed(seed)
  if (is.function(layout)) return(layout(g))
  n <- igraph::vcount(g)
  if (n == 1L) return(matrix(0, 1, 2))
  w <- igraph::E(g)$draw_len
  comp <- igraph::components(g)
  xy <- matrix(0, n, 2)
  boxes <- list()
  for (k in order(-comp$csize)) {
    idx <- which(comp$membership == k)
    if (length(idx) == 1L) {
      sub_xy <- matrix(0, 1, 2)
    } else {
      sg <- igraph::induced_subgraph(g, idx)
      # Full stress needs all pairwise graph distances (memory grows with
      # the square of the network size); large networks use sparse stress
      # with pivots instead.
      sub_xy <- if (length(idx) > 3000L) {
        graphlayouts::layout_with_sparse_stress(
          sg, pivots = min(100L, length(idx)),
          weights = igraph::E(sg)$draw_len)
      } else {
        graphlayouts::layout_with_stress(sg, weights = igraph::E(sg)$draw_len)
      }
    }
    sub_xy <- sweep(sub_xy, 2, apply(sub_xy, 2, min))
    boxes[[length(boxes) + 1L]] <- list(idx = idx, xy = sub_xy,
                                        w = max(sub_xy[, 1]), h = max(sub_xy[, 2]))
  }
  # Shelf packing: largest networks first, rows about as wide as the
  # largest network (or the square root of the total area).
  gap <- 2
  area <- sum(vapply(boxes, function(b) (b$w + gap) * (b$h + gap), 0))
  row_w <- max(boxes[[1]]$w, sqrt(area) * 1.3)
  cx <- 0; cy <- 0; row_h <- 0
  for (b in boxes) {
    if (cx > 0 && cx + b$w > row_w) {
      cx <- 0; cy <- cy - row_h - gap; row_h <- 0
    }
    xy[b$idx, 1] <- b$xy[, 1] + cx
    xy[b$idx, 2] <- cy - (b$h - b$xy[, 2])
    cx <- cx + b$w + gap
    row_h <- max(row_h, b$h)
  }
  xy
}

# Graph used for drawing: runs of unsampled intermediates longer than
# `collapse` steps are replaced by one edge carrying the true step count.
.display_graph <- function(g, collapse) {
  igraph::E(g)$steps <- 1L
  igraph::E(g)$draw_len <- 1
  n_coll <- 0L
  if (is.finite(collapse) && igraph::ecount(g) > 0) {
    ch <- .step_chains(g, paths = TRUE)
    long <- ch[ch$steps > collapse, , drop = FALSE]
    if (nrow(long)) {
      drop <- integer(0)
      new_from <- integer(0); new_to <- integer(0)
      steps <- integer(0); beyond <- logical(0)
      for (i in seq_len(nrow(long))) {
        path <- long$path[[i]]
        inner <- path[-c(1, length(path))]
        if (any(inner %in% drop)) next
        pe <- as.integer(igraph::E(g, path = path))
        beyond <- c(beyond, any(igraph::E(g)$beyond_limit[pe]))
        drop <- c(drop, inner)
        new_from <- c(new_from, path[1]); new_to <- c(new_to, path[length(path)])
        steps <- c(steps, long$steps[i])
      }
      n_coll <- length(steps)
      g <- igraph::add_edges(
        g, as.vector(rbind(new_from, new_to)),
        attr = list(steps = steps, draw_len = rep(collapse, n_coll),
                    beyond_limit = beyond, level = rep(NA_integer_, n_coll)))
      g <- igraph::delete_vertices(g, unique(drop))
    }
  }
  list(graph = g, n_collapsed = n_coll)
}

# Which colouring to use: a haplotype x group table (categorical) or a
# numeric value per haplotype.
.colour_groups <- function(x, color_by) {
  if (is.null(color_by)) {
    if (!is.null(x$pop_table)) return(list(table = x$pop_table, name = NULL))
    return(list())
  }
  vals <- .sequence_meta(x$samples, x$metadata, color_by)
  if (is.numeric(vals)) {
    ok <- !is.na(vals)
    s <- x$samples[ok, ]
    m <- tapply(vals[ok] * s$weight, s$haplotype, sum) /
      tapply(s$weight, s$haplotype, sum)
    return(list(numeric = m, name = color_by))
  }
  list(table = group_table(x, color_by), name = color_by)
}

.okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                "#D55E00", "#CC79A7", "#999999", "#000000")

.group_palette <- function(groups, palette = NULL) {
  if (!is.null(palette)) {
    if (!is.null(names(palette))) return(palette)
    return(stats::setNames(rep_len(palette, length(groups)), groups))
  }
  cols <- if (length(groups) <= length(.okabe_ito)) {
    .okabe_ito[seq_along(groups)]
  } else grDevices::hcl.colors(length(groups), "Dark 3")
  stats::setNames(cols, groups)
}

.plot_interactive <- function(x, palette = NULL, grp = list(),
                              mutations = FALSE, offset = 0,
                              highlight_sites = NULL) {
  g <- x$graph
  v <- igraph::as_data_frame(g, what = "vertices")
  sampled <- v$type == "sampled"
  h <- x$haplotypes
  mem <- h$members[match(v$name, h$id)]
  title <- ifelse(
    sampled,
    sprintf("<b>%s</b><br>n = %s<br>%s", v$name, format(signif(v$frequency, 3)),
            vapply(mem, function(m) paste(utils::head(m, 25), collapse = ", "),
                   character(1))),
    sprintf("%s (inferred intermediate)", v$name))
  nodes <- data.frame(
    id = v$name,
    label = ifelse(sampled, v$name, ""),
    title = title,
    value = ifelse(sampled, v$frequency, 0),
    shape = ifelse(sampled, "dot", "dot"),
    color = ifelse(sampled, "#3B7BBF", "#333333"),
    size = ifelse(sampled, 12 + 18 * sqrt(v$frequency / max(v$frequency)), 4),
    stringsAsFactors = FALSE)
  if (!is.null(grp$numeric)) {
    i <- match(names(grp$numeric), nodes$id)
    rng <- range(grp$numeric, na.rm = TRUE)
    ramp <- grDevices::colorRamp(grDevices::hcl.colors(9, "viridis"))
    sc <- (grp$numeric - rng[1]) / max(diff(rng), .Machine$double.eps)
    nodes$color[i] <- ifelse(is.na(sc), "#CCCCCC",
                             grDevices::rgb(ramp(ifelse(is.na(sc), 0, sc)),
                                            maxColorValue = 255))
    nodes$title[i] <- paste0(nodes$title[i], "<br>", grp$name, ": ",
                             signif(grp$numeric, 3))
  } else if (!is.null(grp$table)) {
    pt <- grp$table
    major <- colnames(pt)[apply(pt, 1, which.max)]
    cols <- .group_palette(colnames(pt), palette)
    i <- match(rownames(pt), nodes$id)
    nodes$color[i] <- cols[major]
    nodes$title[i] <- paste0(nodes$title[i], "<br>",
      apply(pt, 1, function(r) paste(names(r)[r > 0], r[r > 0], sep = ": ",
                                    collapse = "<br>")))
  }
  ed <- igraph::as_data_frame(g, what = "edges")
  mut <- .edge_labels(x, g, sep = "<br>", offset = offset)
  edges <- data.frame(from = ed$from, to = ed$to, dashes = ed$beyond_limit,
                      color = "#888888",
                      title = ifelse(nzchar(mut),
                                     paste0("<b>", ed$from, " \u2013 ", ed$to,
                                            "</b><br>", mut), ""),
                      width = 2, stringsAsFactors = FALSE)
  if (mutations) edges$label <- gsub("<br>", "\n", mut, fixed = TRUE)
  if (length(highlight_sites)) {
    hit <- vapply(.pair_changes(x, ed$from, ed$to, offset),
                  function(d) any(d$site %in% highlight_sites), TRUE)
    edges$color[hit] <- "#E4003A"
    edges$width[hit] <- 5
  }
  visNetwork::visNetwork(nodes, edges) |>
    visNetwork::visNodes(scaling = list(min = 4, max = 30)) |>
    visNetwork::visPhysics(solver = "forceAtlas2Based",
                           stabilization = list(iterations = 300)) |>
    visNetwork::visOptions(highlightNearest = TRUE)
}
