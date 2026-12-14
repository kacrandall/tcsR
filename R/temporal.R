#' Temporal (layered) haplotype network
#'
#' Draws a statistical parsimony network for heterochronous data as a stack
#' of layers, one per time point, in the style of TempNet (Prost and
#' Anderson 2011). Every layer uses the same layout of the whole network, so
#' a haplotype sits in the same place in each layer. In a layer, a haplotype
#' sampled at that time is drawn as a filled ellipse whose area is
#' proportional to its count at that time; a haplotype not sampled at that
#' time is drawn as an empty ellipse (or hidden). Links between sampled
#' haplotypes are solid and links that involve an unsampled intermediate are
#' dotted. Vertical lines join a haplotype present in consecutive layers.
#'
#' The time can be any metadata column: a date, a year, an age, or any
#' ordered grouping (such as before and after treatment). A numeric or date
#' column with many values can be binned with `breaks`. The same layering
#' works for non-temporal partitions too (for example, regions or
#' phenotypes), as Prost and Anderson note.
#'
#' @param x A `tcs_network` with metadata.
#' @param time Metadata column giving the time (numeric, Date, or
#'   categorical; categories are used in the order of their factor levels,
#'   or sorted).
#' @param breaks Optional breaks for [cut()] to bin a numeric or Date time,
#'   or a single number of bins.
#' @param oldest `"top"` (default, as in TempNet) or `"bottom"`: where the
#'   earliest layer goes.
#' @param absent Size of the empty ellipse for a haplotype absent from a
#'   layer, relative to the smallest present one; 0 hides them.
#' @param layer_labels Optional labels for the layers.
#' @param planes Draw a light plane behind each layer.
#' @param tilt Vertical squash of each layer (1 is flat, smaller values tilt
#'   the layers away from the viewer).
#' @param shear Horizontal shear that gives the stack its perspective.
#' @param gap Vertical distance between layers, in units of the network
#'   height.
#' @param labels Label haplotypes in the top layer.
#' @param palette Fill colours, one per layer (default: viridis).
#' @param collapse,layout,seed As for [plot.tcs_network()].
#' @return A ggplot object.
#' @references Prost S, Anderson CNK (2011) TempNet: a method to display
#'   statistical parsimony networks for heterochronous DNA sequence data.
#'   Methods in Ecology and Evolution 2:663-667.
#' @examples
#' f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
#' a <- read_alignment(f)
#' set.seed(1)
#' md <- data.frame(sample = rownames(a),
#'                  period = sample(c("1990", "2000", "2010"), nrow(a), TRUE))
#' net <- tcs(input_alignment(f, metadata = md))
#' plot_temporal(net, "period")
#' @export
plot_temporal <- function(x, time, breaks = NULL, oldest = c("top", "bottom"),
                          absent = 0.6, layer_labels = NULL, planes = TRUE,
                          tilt = 0.4, shear = 0.35, gap = 0.9, labels = TRUE,
                          palette = NULL, collapse = 10, layout = NULL,
                          seed = 1) {
  oldest <- match.arg(oldest)
  tl <- time_layers(x, time, breaks)
  tab <- tl$table                              # haplotype x layer counts
  lv <- colnames(tab)
  nl <- length(lv)
  if (is.null(layer_labels)) layer_labels <- lv
  if (length(layer_labels) != nl) stop("`layer_labels` needs ", nl, " labels")

  dg <- .display_graph(x$graph, collapse)
  g <- dg$graph
  xy <- .layout(g, layout, seed)
  v <- igraph::as_data_frame(g, what = "vertices")
  xy[, 1] <- xy[, 1] - min(xy[, 1]); xy[, 2] <- xy[, 2] - min(xy[, 2])
  h <- max(xy[, 2], 1)
  w <- max(xy[, 1], 1)
  step <- h * tilt * (1 + gap) + 0.6 + 0.08 * w
  pos <- if (oldest == "top") rev(seq_len(nl)) - 1 else seq_len(nl) - 1
  proj <- function(px, py, layer) {
    cbind(px + shear * py, py * tilt + pos[layer] * step)
  }
  sampled <- v$type == "sampled"
  maxf <- max(tab)
  rad <- function(n) 0.18 + 0.32 * sqrt(n / maxf)
  r_min <- rad(min(tab[tab > 0]))
  el <- igraph::as_edgelist(g, names = FALSE)
  inter_edge <- !(sampled[el[, 1]] & sampled[el[, 2]])
  fills <- if (is.null(palette)) grDevices::hcl.colors(nl, "viridis") else
    rep_len(palette, nl)

  planes_df <- edges_df <- nodes_df <- inter_df <- vert_df <- lab_df <- NULL
  for (L in seq_len(nl)) {
    p <- proj(xy[, 1], xy[, 2], L)
    if (planes) {
      cx <- c(-0.8, w + 0.8, w + 0.8, -0.8)
      cy <- c(-0.8, -0.8, h + 0.8, h + 0.8)
      pp <- proj(cx, cy, L)
      planes_df <- rbind(planes_df, data.frame(x = pp[, 1], y = pp[, 2], layer = L))
    }
    edges_df <- rbind(edges_df, data.frame(
      x = p[el[, 1], 1], y = p[el[, 1], 2], xend = p[el[, 2], 1],
      yend = p[el[, 2], 2], dotted = inter_edge, layer = L))
    n_here <- tab[match(v$name, rownames(tab)), L]
    n_here[is.na(n_here)] <- 0
    present <- sampled & n_here > 0
    gone <- sampled & n_here == 0
    if (any(present)) {
      nodes_df <- rbind(nodes_df, data.frame(
        name = v$name[present], x = p[present, 1], y = p[present, 2],
        a = rad(n_here[present]), n = n_here[present], layer = L,
        present = TRUE))
    }
    if (any(gone) && absent > 0) {
      nodes_df <- rbind(nodes_df, data.frame(
        name = v$name[gone], x = p[gone, 1], y = p[gone, 2],
        a = r_min * absent, n = 0, layer = L, present = FALSE))
    }
    if (any(!sampled)) {
      inter_df <- rbind(inter_df, data.frame(x = p[!sampled, 1], y = p[!sampled, 2]))
    }
    lp <- proj(-1.2, h / 2, L)
    lab_df <- rbind(lab_df, data.frame(x = lp[1, 1], y = lp[1, 2],
                                       label = layer_labels[L]))
    if (L < nl) {
      both <- rownames(tab)[tab[, L] > 0 & tab[, L + 1] > 0]
      i <- match(both, v$name)
      i <- i[!is.na(i)]
      if (length(i)) {
        q <- proj(xy[i, 1], xy[i, 2], L + 1)
        vert_df <- rbind(vert_df, data.frame(x = p[i, 1], y = p[i, 2],
                                             xend = q[, 1], yend = q[, 2]))
      }
    }
  }
  # draw from the back (top of the stack) to the front
  back_to_front <- order(-pos)
  gp <- ggplot2::ggplot()
  for (L in back_to_front) {
    if (planes) {
      gp <- gp + ggplot2::geom_polygon(
        data = planes_df[planes_df$layer == L, ],
        ggplot2::aes(x = .data$x, y = .data$y), fill = "grey92",
        colour = "grey80", alpha = 0.6)
    }
    ed <- edges_df[edges_df$layer == L, ]
    gp <- gp + ggplot2::geom_segment(
      data = ed, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                              yend = .data$yend, linetype = .data$dotted),
      colour = "grey35", linewidth = 0.4, show.legend = FALSE)
    nd <- nodes_df[nodes_df$layer == L, ]
    if (!is.null(nd) && nrow(nd)) {
      nd$fill <- ifelse(nd$present, fills[L], "white")
      gp <- gp + ggforce::geom_ellipse(
        data = nd, ggplot2::aes(x0 = .data$x, y0 = .data$y, a = .data$a,
                                b = .data$a * max(tilt, 0.2) * 1.4, angle = 0,
                                fill = .data$fill),
        colour = "grey25")
    }
  }
  if (!is.null(vert_df)) {
    gp <- gp + ggplot2::geom_segment(
      data = vert_df, ggplot2::aes(x = .data$x, y = .data$y,
                                   xend = .data$xend, yend = .data$yend),
      colour = "grey15", linewidth = 0.5)
  }
  if (!is.null(inter_df)) {
    gp <- gp + ggplot2::geom_point(data = inter_df,
                                   ggplot2::aes(x = .data$x, y = .data$y),
                                   size = 0.6, colour = "grey15")
  }
  if (labels && !is.null(nodes_df)) {
    top <- nodes_df[nodes_df$layer == which.max(pos), ]
    gp <- gp + ggplot2::geom_text(
      data = top, ggplot2::aes(x = .data$x, y = .data$y + .data$a * tilt * 1.4 + 0.25,
                               label = .data$name),
      size = 2.6, colour = "grey20")
  }
  gp + ggplot2::geom_text(data = lab_df,
                          ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                          hjust = 1, size = 3.6, fontface = "bold", colour = "grey20") +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22")) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(10, 10, 10, 60))
}

#' Haplotype counts by time
#'
#' Tabulates haplotypes by a time column of the metadata, in time order, and
#' summarises each time point: number of sequences and haplotypes, haplotype
#' diversity, haplotypes first seen at that time, and haplotypes shared with
#' the previous time point. Pass the same column to [diversity_stats()]
#' (`by = time`) for the full set of statistics through time.
#'
#' @inheritParams plot_temporal
#' @return A list with `table` (haplotype by time counts, columns in time
#'   order) and `summary` (one row per time point).
#' @export
time_layers <- function(x, time, breaks = NULL) {
  s <- x$samples
  tv <- .sequence_meta(s, x$metadata, time)
  if (!is.null(breaks)) {
    if (!(is.numeric(tv) || inherits(tv, "Date"))) {
      stop("`breaks` needs a numeric or Date time column")
    }
    tv <- cut(tv, breaks, include.lowest = TRUE, dig.lab = 6)
  }
  ok <- !is.na(tv)
  if (!any(ok)) stop("no sequence has a value for '", time, "'")
  lv <- if (is.factor(tv)) levels(droplevels(tv[ok])) else
    as.character(sort(unique(tv[ok])))
  key <- factor(as.character(tv[ok]), levels = lv)
  tab <- tapply(s$weight[ok], list(s$haplotype[ok], key), sum)
  tab[is.na(tab)] <- 0
  hord <- rownames(tab)
  num <- suppressWarnings(as.numeric(sub("^[^0-9]*", "", hord)))
  if (!anyNA(num)) tab <- tab[order(num), , drop = FALSE]
  seen <- character(0)
  summ <- do.call(rbind, lapply(seq_along(lv), function(j) {
    n <- tab[, j]
    hs <- rownames(tab)[n > 0]
    p <- n[n > 0] / sum(n)
    N <- sum(n)
    new <- setdiff(hs, seen)
    seen <<- union(seen, hs)
    shared <- if (j > 1) sum(tab[, j] > 0 & tab[, j - 1] > 0) else NA_integer_
    data.frame(time = lv[j], n = N, haplotypes = length(hs),
               Hd = if (N > 1) N / (N - 1) * (1 - sum(p^2)) else NA_real_,
               new_haplotypes = length(new), shared_with_previous = shared,
               stringsAsFactors = FALSE)
  }))
  list(table = tab, summary = summ)
}
