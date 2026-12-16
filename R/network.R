#' Estimate a statistical parsimony haplotype network (TCS)
#'
#' Collapses aligned sequences into haplotypes, computes the parsimony
#' connection limit (Templeton, Crandall and Sing 1992), and joins
#' haplotypes in order of increasing distance, as in TCS (Clement, Posada and
#' Crandall 2000). Connections longer than one step are drawn through
#' unsampled intermediate haplotypes, and intermediates that are already in
#' the network are reused, so that missing ancestors are shared rather than
#' duplicated. Equally parsimonious alternative connections are kept and show
#' up as loops.
#'
#' @param x A `tcs_input` from [input_alignment()], [input_ngs()] or
#'   [input_calls()], or aligned sequences: the path to an aligned FASTA
#'   (`.fasta`) or NEXUS (`.nex`) file, a named character vector, a
#'   character matrix or an `ape::DNAbin` object.
#' @param prob Probability of parsimony used for the connection limit.
#' @param limit Optional fixed connection limit (number of steps). Overrides
#'   `prob` and `b`.
#' @param b Number of alternative states per site in Equations 6-8 of
#'   Templeton, Crandall and Sing (1992), which set the connection limit.
#'   `b = 2` (the default) follows *pegas* and *haplotypes*; `b = 3` is what
#'   TCS 1.21 (Clement, Posada and Crandall 2000) hard-codes. The limit is
#'   almost insensitive to the choice: it is identical for `b = 2` and
#'   `b = 3` from 100 to 29,903 sites, and the parsimony probability moves
#'   only in the sixth decimal. The argument is here to make the convention
#'   explicit, not because it changes results (see [parsimony_limit()] and
#'   `inst/validation/tcs121/RESULTS.md`, which traces the 74-against-77-step
#'   difference with TCS 1.21 at 29,903 sites to that program's 2,000-point
#'   numerical integration rather than to `b`).
#' @param connect_all If `TRUE`, networks that remain separate at the
#'   connection limit are still joined, through their closest haplotypes, so
#'   all data end up in one network. Those connections are flagged with
#'   `beyond_limit = TRUE`.
#' @param gaps `"missing"` (default, as in TCS) or `"fifth"` to treat a gap
#'   as a fifth character state.
#' @param ambiguity `"missing"` (default) treats IUPAC ambiguity codes as
#'   missing data; `"compatible"` treats an ambiguity code as matching any of
#'   the bases it represents.
#' @param pop Optional grouping of the sequences (for example population or
#'   location): a vector in the same order as the sequences, or a named vector
#'   keyed by sequence label.
#' @param align If `x` is a FASTA file of unaligned sequences, align them
#'   with MAFFT first (see [read_alignment()]).
#' @param weights Optional non-negative weight per sequence (same order as the
#'   sequences, or named by label), such as haplotype frequencies or read
#'   counts from NGS haplotype calling. Haplotype frequencies and population
#'   tables then sum weights instead of counting sequences.
#' @param metadata Optional sample metadata (file or data frame, see
#'   [read_metadata()]). Taken from `x` when it is a `tcs_input`.
#' @param sample Optional sample identifier per sequence (default: the
#'   sequence label). Taken from `x` when it is a `tcs_input`.
#' @return An object of class `tcs_network`.
#' @references
#' Templeton AR, Crandall KA, Sing CF (1992) Genetics 132:619-633.
#' Clement M, Posada D, Crandall KA (2000) Molecular Ecology 9:1657-1659.
#' @export
#' @examples
#' f <- system.file("extdata", "toy.fasta", package = "tcsR")
#' net <- tcs(f)
#' net
tcs <- function(x, prob = 0.95, limit = NULL, b = 2, connect_all = FALSE,
                gaps = c("missing", "fifth"),
                ambiguity = c("missing", "compatible"), pop = NULL,
                weights = NULL, align = FALSE, metadata = NULL,
                sample = NULL) {
  gaps <- match.arg(gaps)
  ambiguity <- match.arg(ambiguity)
  if (inherits(x, "tcs_input")) {
    inp <- x
  } else {
    inp <- NULL
  }
  if (!is.null(inp)) {
    aln <- inp$alignment
    if (is.null(weights)) weights <- inp$weights
    if (is.null(sample)) sample <- inp$sample
    if (is.null(metadata)) metadata <- inp$metadata
  } else if (is.character(x) && length(x) == 1L && is.null(dim(x)) && file.exists(x)) {
    aln <- read_alignment(x, align = align)
  } else {
    aln <- as_alignment(x)
  }
  code <- .encode(aln, gaps = gaps, ambiguity = ambiguity)
  # Only columns with more than one state can separate haplotypes. Working on
  # those alone gives the same network and makes whole genomes feasible.
  summ <- .site_row_summary(code)
  sites <- if (length(summ$sites)) summ$sites else 1L
  col <- .collapse(code, sites, summ$nmiss)
  H <- code[col$rep, , drop = FALSE]
  rm(code)
  k <- nrow(H)
  hap_ids <- sprintf("H%0*d", nchar(k), seq_len(k))
  if (is.null(weights)) {
    w <- rep(1, nrow(aln))
  } else {
    w <- if (!is.null(names(weights))) weights[rownames(aln)] else weights
    if (length(w) != nrow(aln) || anyNA(w) || any(w < 0)) {
      stop("`weights` must give one non-negative value per sequence")
    }
    w <- as.numeric(w)
  }
  freq <- as.numeric(tapply(w, factor(col$membership, levels = seq_len(k)),
                            sum))
  freq[is.na(freq)] <- 0
  members <- split(rownames(aln), factor(col$membership, levels = seq_len(k)))

  plim <- parsimony_limit(ncol(aln), prob = prob, b = b)
  lim <- if (is.null(limit)) plim$limit else as.integer(limit)

  Hv <- H[, sites, drop = FALSE]
  D <- if (k > 1L) .pairwise_packed(.pack_seqs(Hv)) else matrix(0L, 1L, 1L)
  net <- .build_network(Hv, D, lim, connect_all)
  node_seqs <- .node_sequences(H, net$nodes, sites, net$origin)

  # Population table (haplotype x group counts).
  pop_table <- NULL
  if (!is.null(pop)) {
    if (!is.null(names(pop))) pop <- pop[rownames(aln)]
    if (length(pop) != nrow(aln)) stop("`pop` must have one entry per sequence")
    pop_table <- stats::xtabs(
      w ~ haplotype + group,
      data = data.frame(w = w,
                        haplotype = factor(hap_ids[col$membership],
                                           levels = hap_ids),
                        group = pop))
  }

  if (is.null(sample)) sample <- rownames(aln)
  if (length(sample) != nrow(aln)) stop("`sample` must have one entry per sequence")
  samples <- data.frame(sequence = rownames(aln), sample = as.character(sample),
                        weight = w, haplotype = hap_ids[col$membership],
                        stringsAsFactors = FALSE)
  if (!is.null(metadata) && !is.data.frame(metadata)) {
    metadata <- read_metadata(metadata)
  } else if (!is.null(metadata)) {
    metadata <- .as_metadata(metadata,
                             if ("sample" %in% names(metadata)) "sample" else 1)
  }

  g <- .as_graph(net, hap_ids, freq, members, col$ambiguous)
  comp <- igraph::components(igraph::delete_edges(
    g, which(igraph::E(g)$beyond_limit)))$membership
  sampled <- igraph::V(g)$type == "sampled"

  haplotypes <- data.frame(
    id = hap_ids,
    frequency = freq,
    n_missing = as.numeric(summ$nmiss[col$rep]),
    ambiguous = col$ambiguous,
    network = as.integer(factor(comp[sampled])),
    stringsAsFactors = FALSE
  )
  haplotypes$members <- I(unname(members))
  rownames(haplotypes) <- NULL
  igraph::V(g)$network <- as.integer(factor(comp))

  structure(list(
    graph = g,
    haplotypes = haplotypes,
    sequences = stats::setNames(node_seqs, igraph::V(g)$name),
    assignment = stats::setNames(hap_ids[col$membership], rownames(aln)),
    distances = stats::setNames(D, NULL),
    limit = lim,
    parsimony = plim$probs,
    pop_table = pop_table,
    samples = samples,
    metadata = metadata,
    alignment = aln,
    settings = list(prob = prob, b = b, fixed_limit = !is.null(limit),
                    connect_all = connect_all, gaps = gaps,
                    ambiguity = ambiguity, n_sites = ncol(aln),
                    weighted = !is.null(weights))
  ), class = "tcs_network")
}

# Join haplotypes level by level and realise each connection through
# (possibly shared) intermediate sequences.
.build_network <- function(H, D, lim, connect_all) {
  k <- nrow(H)
  L <- ncol(H)
  cap <- max(16L, 4L * k)
  # Node states fit in a byte (masks 0-16); raw storage keeps the node table
  # a quarter the size of an integer one, which matters for whole genomes.
  nodes <- matrix(as.raw(0L), cap, L)
  nodes[seq_len(k), ] <- as.raw(H)
  row_of <- function(i) as.integer(nodes[i, ])
  # Bit-packed copy of `nodes` (see .pack_seqs) for fast distances.
  P <- .pack_seqs(rbind(H, matrix(0L, cap - k, L)))
  n <- k
  adj <- vector("list", cap)
  for (i in seq_len(cap)) adj[[i]] <- integer(0)
  # Look up nodes by sequence. Keys list the sites that differ from the first
  # haplotype, so they stay short for long alignments; R limits environment
  # names to 10,000 bytes, so long keys are bucketed under a prefix.
  keys <- new.env(hash = TRUE, size = cap)
  base <- H[1L, ]
  node_key <- function(s) {
    d <- which(s != base)
    paste0(paste(d, collapse = ","), ":", paste(s[d], collapse = ","))
  }
  find_key <- function(key) {
    b <- get0(substr(key, 1L, 5000L), envir = keys, inherits = FALSE)
    if (is.null(b)) return(NULL)
    hit <- b[key]
    if (is.na(hit)) NULL else unname(hit)
  }
  store_key <- function(key, i) {
    pre <- substr(key, 1L, 5000L)
    b <- get0(pre, envir = keys, inherits = FALSE)
    assign(pre, c(b, stats::setNames(i, key)), envir = keys)
  }
  for (i in seq_len(k)) store_key(node_key(H[i, ]), i)
  edges <- list()

  # Counts of each state per site among sampled haplotypes, used to order
  # the changes along a long connection (move towards common states first,
  # which recovers shared missing ancestors).
  # Counts are cached per site and state, since long connections ask for the
  # same columns again and again.
  support_cache <- matrix(NA_real_, 31L, L)
  site_support <- function(s, state) {
    v <- support_cache[state, s]
    if (is.na(v)) {
      v <- sum(bitwAnd(H[, s], state) != 0L)
      support_cache[state, s] <<- v
    }
    v
  }

  add_edge <- function(u, v, level, beyond) {
    adj[[u]] <<- c(adj[[u]], v)
    adj[[v]] <<- c(adj[[v]], u)
    edges[[length(edges) + 1L]] <<- c(u, v, level, beyond)
  }
  origin <- integer(cap)   # node an intermediate was copied from
  add_node <- function(s, from) {
    key <- node_key(s)
    hit <- find_key(key)
    if (!is.null(hit)) return(hit)
    if (n == nrow(nodes)) {
      nodes <<- rbind(nodes, matrix(as.raw(0L), nrow(nodes), L))
      P <<- rbind(P, matrix(0L, nrow(P), ncol(P)))
      adj <<- c(adj, rep(list(integer(0)), length(adj)))
      origin <<- c(origin, integer(length(origin)))
    }
    n <<- n + 1L
    nodes[n, ] <<- as.raw(s)
    P[n, ] <<- .pack_seqs(matrix(s, 1L))
    origin[n] <<- from
    store_key(key, n)
    n
  }

  # Connect a and b (delta steps apart) unless the network already joins them
  # by a path of at most delta steps. The new path starts at a node v already
  # on a shortest a-to-b route and ends at such a node w, so existing
  # intermediates are reused.
  connect <- function(a, b, delta, beyond) {
    ga <- .bfs_dist(adj, a, n)
    if (ga[b] >= 0L && ga[b] <= delta) return(invisible())
    gb <- .bfs_dist(adj, b, n)
    sa <- .diff_packed(P, P[a, ], integer(0), n)
    sb <- .diff_packed(P, P[b, ], integer(0), n)
    on_geo <- sa + sb == delta
    V <- which(on_geo & ga == sa)
    W <- which(on_geo & gb == sb)
    best <- c(a, b)
    best_d <- delta
    for (v in V) {
      dw <- .diff_packed(P, P[v, ], W, 0L)
      ok <- which(sa[v] + dw + sb[W] == delta & dw > 0L)
      if (length(ok)) {
        j <- ok[which.min(dw[ok])]
        if (dw[j] < best_d) { best <- c(v, W[j]); best_d <- dw[j] }
      }
    }
    v <- best[1]; w <- best[2]
    sv <- row_of(v); sw <- row_of(w)
    diff_sites <- which(sv != 0L & sw != 0L & bitwAnd(sv, sw) == 0L)
    if (length(diff_sites) > 1L) {
      support <- vapply(diff_sites, function(s) site_support(s, sw[s]),
                        numeric(1))
      diff_sites <- diff_sites[order(-support, diff_sites)]
    }
    cur <- v
    s <- sv
    for (site in diff_sites[-length(diff_sites)]) {
      s[site] <- sw[site]
      nxt <- add_node(s, v)
      if (!(nxt %in% adj[[cur]])) add_edge(cur, nxt, delta, beyond)
      cur <- nxt
    }
    if (!(w %in% adj[[cur]])) add_edge(cur, w, delta, beyond)
    invisible()
  }

  if (k < 2L) return(list(nodes = nodes[seq_len(n), , drop = FALSE],
                          edges = matrix(integer(0), 0, 4), n_sampled = k,
                          origin = origin[seq_len(n)]))

  # Union-find over sampled haplotypes (Bandelt-style level-wise joining).
  parent <- seq_len(k)
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }

  ut <- which(upper.tri(D), arr.ind = TRUE)
  dv <- D[ut]
  levels <- sort(unique(dv[dv > 0L]))
  if (!connect_all) levels <- levels[levels <= lim]

  for (delta in levels) {
    idx <- which(dv == delta)
    pairs <- ut[idx, , drop = FALSE]
    roots <- vapply(seq_len(k), find, integer(1))
    pairs <- pairs[roots[pairs[, 1]] != roots[pairs[, 2]], , drop = FALSE]
    if (!nrow(pairs)) next
    beyond <- as.integer(delta > lim)
    for (p in seq_len(nrow(pairs))) {
      a <- pairs[p, 1]
      b <- pairs[p, 2]
      if (delta == 1L) {
        if (!(b %in% adj[[a]])) add_edge(a, b, delta, beyond)
      } else {
        connect(a, b, delta, beyond)
      }
    }
    for (p in seq_len(nrow(pairs))) {
      ra <- find(pairs[p, 1]); rb <- find(pairs[p, 2])
      if (ra != rb) parent[rb] <- ra
    }
  }

  list(nodes = nodes[seq_len(n), , drop = FALSE],
       edges = do.call(rbind, edges), n_sampled = k,
       origin = origin[seq_len(n)])
}

# Full-length sequence of every node: sampled haplotypes as observed, and
# intermediates as the node they were copied from (see `origin`) with the
# connection's changes at the variable sites.
.node_sequences <- function(H, nodes, sites, origin) {
  k <- nrow(H)
  lut <- c("N", "A", "C", "M", "G", "R", "S", "V", "T", "W", "Y", "H",
           "K", "D", "B", "N", "-")
  dec <- function(v) lut[v + 1L]
  out <- character(nrow(nodes))
  for (i in seq_len(k)) out[i] <- paste(dec(H[i, ]), collapse = "")
  if (nrow(nodes) > k) {
    # An intermediate differs from the sampled haplotype at the root of its
    # `origin` chain only at variable sites, which `nodes` holds in full.
    root <- origin
    for (i in (k + 1L):nrow(nodes)) {
      r <- origin[i]
      while (r > k) r <- origin[r]
      root[i] <- r
    }
    full_of <- function(i) {
      s <- H[root[i], ]
      s[sites] <- as.integer(nodes[i, ])
      s
    }
    for (i in (k + 1L):nrow(nodes)) out[i] <- paste(dec(full_of(i)), collapse = "")
  }
  out
}
