.as_graph <- function(net, hap_ids, freq, members, ambiguous) {
  n <- nrow(net$nodes)
  k <- net$n_sampled
  inter_ids <- if (n > k) sprintf("i%d", seq_len(n - k)) else character(0)
  vert <- data.frame(
    name = c(hap_ids, inter_ids),
    type = rep(c("sampled", "intermediate"), c(k, n - k)),
    frequency = c(freq, numeric(n - k)),
    stringsAsFactors = FALSE
  )
  e <- net$edges
  if (is.null(e) || !nrow(e)) {
    ed <- data.frame(from = character(0), to = character(0),
                     level = integer(0), beyond_limit = logical(0))
  } else {
    ed <- data.frame(from = vert$name[e[, 1]], to = vert$name[e[, 2]],
                     level = as.integer(e[, 3]),
                     beyond_limit = as.logical(e[, 4]),
                     stringsAsFactors = FALSE)
  }
  igraph::graph_from_data_frame(ed, directed = FALSE, vertices = vert)
}

#' @export
print.tcs_network <- function(x, ...) {
  g <- x$graph
  h <- x$haplotypes
  n_int <- sum(igraph::V(g)$type == "intermediate")
  n_net <- length(unique(h$network))
  cat("TCS statistical parsimony network\n")
  cat(sprintf("  %d sequences, %d sites, %d haplotypes\n",
              length(x$assignment), x$settings$n_sites, nrow(h)))
  if (isTRUE(x$settings$fixed_limit)) {
    cat(sprintf("  connection limit: %d steps (set by user)\n", x$limit))
  } else {
    cat(sprintf("  connection limit: %d steps (%.0f%% parsimony)\n",
                x$limit, 100 * x$settings$prob))
  }
  cat(sprintf("  %d inferred intermediate haplotypes, %d edges\n",
              n_int, igraph::ecount(g)))
  cat(sprintf("  %d network%s within the limit", n_net,
              if (n_net == 1) "" else "s"))
  nb <- sum(igraph::E(g)$beyond_limit)
  if (x$settings$connect_all && nb) {
    cat(sprintf("; joined by %d edges beyond the limit", nb))
  }
  cat("\n")
  loops <- igraph::ecount(g) - igraph::vcount(g) +
    igraph::components(g)$no
  if (loops > 0) cat(sprintf("  %d loop%s (alternative connections)\n",
                             loops, if (loops == 1) "" else "s"))
  invisible(x)
}

#' @export
summary.tcs_network <- function(object, ...) {
  h <- object$haplotypes
  h$outgroup_weight <- outgroup_weights(object)
  h$degree <- igraph::degree(object$graph)[h$id]
  h <- h[, c("id", "frequency", "degree", "network", "outgroup_weight",
        "n_missing", "ambiguous")]
  rownames(h) <- NULL
  h
}

#' Outgroup (root) weights
#'
#' Following the reasoning of Castelloe and Templeton (1994), haplotypes that
#' are common and interior (well connected) are more likely to be ancestral.
#' This returns, for each sampled haplotype, the average of its share of the
#' sample and its share of network connections, normalised to sum to one
#' within each network.
#'
#' This is a provisional formula. It will be checked against TCS 1.21 output
#' on the validation data sets and replaced if it differs.
#'
#' @param net A `tcs_network`.
#' @return Named numeric vector of weights.
#' @references Castelloe J, Templeton AR (1994) Molecular Phylogenetics and
#'   Evolution 3:102-113.
#' @export
outgroup_weights <- function(net) {
  h <- net$haplotypes
  deg <- igraph::degree(net$graph)[h$id]
  w <- numeric(nrow(h))
  for (k in unique(h$network)) {
    i <- h$network == k
    fs <- h$frequency[i] / sum(h$frequency[i])
    ds <- if (sum(deg[i]) > 0) deg[i] / sum(deg[i]) else rep(0, sum(i))
    w[i] <- (fs + ds) / 2
    w[i] <- w[i] / sum(w[i])
  }
  stats::setNames(w, h$id)
}

#' Get the network as an igraph object
#'
#' @param net A `tcs_network`.
#' @return An `igraph` graph. Vertex attributes: `type` (sampled or
#'   intermediate), `frequency`, `network`. Edge attributes: `level` (number
#'   of steps of the connection the edge belongs to) and `beyond_limit`.
#' @export
as_igraph <- function(net) net$graph

#' Export a network
#'
#' Writes the network in a format other tools can read (GML for Cytoscape
#' or yEd, GraphML, or a pair of CSV files with nodes and edges).
#'
#' @param net A `tcs_network`.
#' @param file Output path. For `"csv"`, `_nodes.csv` and `_edges.csv` are
#'   appended to it.
#' @param format One of `"gml"`, `"graphml"` or `"csv"`.
#' @return The path(s) written, invisibly.
#' @export
export_network <- function(net, file, format = c("gml", "graphml", "csv")) {
  format <- match.arg(format)
  g <- net$graph
  if (format == "csv") {
    nodes <- igraph::as_data_frame(g, what = "vertices")
    nodes$sequence <- net$sequences[nodes$name]
    edges <- igraph::as_data_frame(g, what = "edges")
    out <- paste0(file, c("_nodes.csv", "_edges.csv"))
    utils::write.csv(nodes, out[1], row.names = FALSE)
    utils::write.csv(edges, out[2], row.names = FALSE)
    return(invisible(out))
  }
  igraph::E(g)$beyond_limit <- as.integer(igraph::E(g)$beyond_limit)
  if (format == "gml") {
    # Recent igraph versions need the node ids spelled out (one per vertex).
    igraph::write_graph(g, file, format = "gml",
                        id = seq_len(igraph::vcount(g)) - 1)
  } else {
    igraph::write_graph(g, file, format = format)
  }
  invisible(file)
}
