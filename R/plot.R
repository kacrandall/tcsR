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
#'   one-step edges at near-equal length.
#' @param palette Optional vector of colours for the groups.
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
#' @param ... Unused.
#' @return A `ggplot` object or a `visNetwork` htmlwidget.
#' @export
plot.tcs_network <- function(x, interactive = FALSE, labels = TRUE,
                             layout = NULL, palette = NULL, seed = 1,
                             scale_bar = FALSE, scale_steps = NULL,
                             step_labels = FALSE, ...) {
  if (interactive) return(.plot_interactive(x, palette = palette))
  g <- x$graph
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
                  beyond = igraph::E(g)$beyond_limit)

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = e,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend, linetype = .data$beyond),
      colour = "grey45", linewidth = 0.5, show.legend = FALSE) +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid",
                                              `TRUE` = "22"))

  vs <- v[sampled, ]
  if (!is.null(x$pop_table)) {
    pt <- as.data.frame(x$pop_table, stringsAsFactors = FALSE)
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
      ggplot2::labs(fill = NULL)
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
    if (!is.null(palette)) p <- p + ggplot2::scale_fill_manual(values = palette)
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
  if (step_labels) {
    ch <- .step_chains(g)
    if (nrow(ch)) {
      ch$x <- xy[ch$mid, 1]
      ch$y <- xy[ch$mid, 2]
      p <- p + ggplot2::geom_label(
        data = ch, ggplot2::aes(x = .data$x, y = .data$y, label = .data$steps),
        size = 2.6, colour = "grey15", fill = "white", label.size = 0,
        label.padding = ggplot2::unit(0.1, "lines"))
    }
  }
  if (scale_bar && igraph::ecount(g) > 0) {
    unit <- stats::median(sqrt((e$xend - e$x)^2 + (e$yend - e$y)^2))
    if (is.null(scale_steps)) {
      span <- max(diff(range(xy[, 1])), diff(range(xy[, 2]))) / unit
      nice <- c(1, 2, 5, 10, 20, 50, 100)
      scale_steps <- max(nice[nice <= max(1, span / 5)])
    }
    len <- scale_steps * unit
    x0 <- min(xy[, 1])
    y0 <- min(xy[, 2]) - 0.8
    sb <- data.frame(x = x0, xend = x0 + len, y = y0)
    p <- p +
      ggplot2::geom_segment(
        data = sb, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y,
                                yend = .data$y),
        linewidth = 0.8, colour = "grey15") +
      ggplot2::geom_segment(
        data = data.frame(x = c(x0, x0 + len), y = y0),
        ggplot2::aes(x = .data$x, xend = .data$x, y = .data$y - 0.08,
                     yend = .data$y + 0.08),
        linewidth = 0.8, colour = "grey15") +
      ggplot2::annotate(
        "text", x = x0 + len / 2, y = y0 - 0.25, size = 3, colour = "grey15",
        label = paste(scale_steps,
                      if (scale_steps == 1) "mutational step" else "mutational steps"))
  }
  p + ggplot2::coord_equal() + ggplot2::theme_void() +
    ggplot2::theme(legend.position = "right")
}

# Paths between "key" vertices (sampled haplotypes and branch points) that
# run through unbranched intermediates; returns their length in steps and a
# middle vertex for placing a label. Only paths longer than one step.
.step_chains <- function(g) {
  deg <- igraph::degree(g)
  type <- igraph::V(g)$type
  key <- type == "sampled" | deg != 2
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
      id <- paste(sort(c(path[1], path[length(path)], path[2])), collapse = "-")
      if (length(path) > 2 && is.null(seen[[id]])) {
        assign(id, TRUE, envir = seen)
        out[[length(out) + 1L]] <- data.frame(
          from = s, to = cur, steps = length(path) - 1L,
          mid = path[ceiling(length(path) / 2)])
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
  if (igraph::vcount(g) == 1L) return(matrix(0, 1, 2))
  graphlayouts::layout_with_stress(g)
}

.plot_interactive <- function(x, palette = NULL) {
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
  if (!is.null(x$pop_table)) {
    pt <- x$pop_table
    major <- colnames(pt)[apply(pt, 1, which.max)]
    grp <- unique(colnames(pt))
    cols <- if (is.null(palette)) grDevices::hcl.colors(length(grp), "Dark 3")
            else palette
    names(cols) <- grp
    i <- match(rownames(pt), nodes$id)
    nodes$color[i] <- cols[major]
    nodes$title[i] <- paste0(nodes$title[i], "<br>",
      apply(pt, 1, function(r) paste(names(r)[r > 0], r[r > 0], sep = ": ",
                                    collapse = "<br>")))
  }
  ed <- igraph::as_data_frame(g, what = "edges")
  edges <- data.frame(from = ed$from, to = ed$to, dashes = ed$beyond_limit,
                      color = "#888888")
  visNetwork::visNetwork(nodes, edges) |>
    visNetwork::visNodes(scaling = list(min = 4, max = 30)) |>
    visNetwork::visPhysics(solver = "forceAtlas2Based",
                           stabilization = list(iterations = 300)) |>
    visNetwork::visOptions(highlightNearest = TRUE)
}
