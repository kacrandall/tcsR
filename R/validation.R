#' Simulate sequences on a coalescent genealogy with a known haplotype tree
#'
#' Simulates a Kingman coalescent tree for `n` sequences and drops
#' mutations on it, keeping the true genealogy so that estimated networks
#' can be checked against it. Used by the validation suite
#' (`system.file("validation", package = "tcsR")`).
#'
#' @param n Number of sequences.
#' @param L Sequence length.
#' @param theta Population mutation rate per site (expected pairwise
#'   differences per site).
#' @param model `"infinite"` (every mutation at a new site, so the true
#'   genealogy has no homoplasy) or `"jc"` (Jukes-Cantor: sites can mutate
#'   more than once).
#' @param seed Random seed.
#' @return A list with `sequences` (named character vector), `tree` (the
#'   `ape` tree), `mutations` (data frame: tree `edge`, `site`, `from`,
#'   `to`), `true_length` (number of mutations on the tree) and `splits`
#'   (one per tree edge carrying mutations: the sequence names below it).
#' @export
simulate_coalescent <- function(n = 50, L = 1000, theta = 0.01,
                                model = c("infinite", "jc"), seed = 1) {
  model <- match.arg(model)
  if (!requireNamespace("ape", quietly = TRUE)) stop("needs the 'ape' package")
  set.seed(seed)
  tr <- ape::rcoal(n)
  # rcoal time is in units of 2N generations; expected pairwise
  # difference per site is theta, so scale branches by theta * L / 2
  tr$edge.length <- tr$edge.length * theta * L / 2
  bases <- c("A", "C", "G", "T")
  ntip <- ape::Ntip(tr)
  seqs <- vector("list", ntip + tr$Nnode)
  seqs[[ntip + 1]] <- sample(bases, L, replace = TRUE)
  used <- logical(L)
  muts <- list()
  ord <- ape::reorder.phylo(tr, "cladewise")
  for (i in seq_len(nrow(ord$edge))) {
    p <- ord$edge[i, 1]; ch <- ord$edge[i, 2]
    s <- seqs[[p]]
    k <- stats::rpois(1, ord$edge.length[i])
    if (k) {
      at <- if (model == "infinite") {
        free <- which(!used)
        if (length(free) < k) stop("too many mutations for infinite sites; raise L")
        at <- free[sample.int(length(free), k)]
        used[at] <- TRUE
        at
      } else sample.int(L, k, replace = TRUE)
      for (a in at) {
        old <- s[a]
        s[a] <- sample(setdiff(bases, old), 1)
        muts[[length(muts) + 1L]] <- data.frame(edge = ch, site = a, from = old,
                                                to = s[a])
      }
    }
    seqs[[ch]] <- s
  }
  x <- vapply(seqs[seq_len(ntip)], paste, "", collapse = "")
  names(x) <- tr$tip.label
  mu <- if (length(muts)) do.call(rbind, muts) else
    data.frame(edge = integer(0), site = integer(0), from = character(0),
               to = character(0))
  desc <- function(node) {
    if (node <= ntip) return(tr$tip.label[node])
    unlist(lapply(tr$edge[tr$edge[, 1] == node, 2], desc))
  }
  splits <- lapply(unique(mu$edge), desc)
  list(sequences = x, tree = tr, mutations = mu, true_length = nrow(mu),
       splits = splits)
}

#' Compare an estimated network with the true genealogy
#'
#' Measures how well a network recovers a genealogy simulated by
#' [simulate_coalescent()].
#'
#' @param net A `tcs_network` built from `sim$sequences`.
#' @param sim The [simulate_coalescent()] result.
#' @return A one-row data frame: `n_haplotypes`, `n_networks`,
#'   `network_length` (links), `true_length` (mutations on the true tree),
#'   `excess_steps` (`network_length - true_length`), `loops` (independent
#'   cycles), `split_recall` (share of the true tree's informative splits,
#'   among sampled haplotypes, that are a single link of the network) and
#'   `distance_match` (share of pairs of haplotypes in the same network whose
#'   path length in the network equals their number of differences).
#'
#'   Three further columns measure the *precision* of the links rather than
#'   their recall, which matters for `connect_all = TRUE`, where links are
#'   added beyond the parsimony limit and recall can only rise:
#'   `split_precision` (share of the network's own bridge links whose split
#'   is a true split), `beyond_limit_links` (links added beyond the limit)
#'   and `beyond_limit_true` (how many of those recover a true split). The
#'   false-link rate of the relaxed mode is
#'   `1 - beyond_limit_true / beyond_limit_links`.
#' @export
compare_to_truth <- function(net, sim) {
  g <- net$graph
  hp <- net$haplotypes
  hap_of <- net$assignment
  # true informative splits as sets of haplotypes
  true_sp <- unique(lapply(sim$splits, function(s) sort(unique(hap_of[s]))))
  nh <- nrow(hp)
  true_sp <- Filter(function(s) length(s) >= 2 && length(s) <= nh - 2, true_sp)
  # splits of the network: bridges, as sets of sampled haplotypes
  br <- igraph::bridges(g)
  sampled <- igraph::V(g)$name[igraph::V(g)$type == "sampled"]
  # one split per bridge edge, taken from the side holding its first endpoint
  br_side <- lapply(as.integer(br), function(e) {
    h <- igraph::delete_edges(g, e)
    cm <- igraph::components(h)$membership
    v <- igraph::ends(g, e, names = FALSE)[1]
    sort(intersect(igraph::V(g)$name[cm == cm[v]], sampled))
  })
  net_sp <- br_side
  canon <- function(s) {
    other <- sort(setdiff(hp$id, s))
    if (length(s) > length(other) || (length(s) == length(other) &&
                                       paste(s, collapse = ",") > paste(other, collapse = ","))) s <- other
    paste(sort(s), collapse = ",")
  }
  tk <- vapply(true_sp, canon, "")
  nk <- vapply(net_sp, canon, "")
  recall <- if (length(tk)) mean(tk %in% nk) else NA_real_
  # precision of the network's own links, overall and for the links that the
  # relaxed mode adds beyond the parsimony limit
  # Precision is judged on informative splits only, the same set the true
  # splits were filtered to: a link to a single haplotype carries no split
  # information and cannot be scored either way.
  informative <- function(k) {
    sz <- lengths(strsplit(k, ",", fixed = TRUE))
    sz >= 2 & sz <= nh - 2
  }
  nk_inf <- unique(nk[informative(nk)])
  precision <- if (length(nk_inf)) mean(nk_inf %in% tk) else NA_real_
  bl <- igraph::E(g)$beyond_limit
  bl_idx <- if (is.null(bl)) integer(0) else which(bl)
  on_bridge <- match(bl_idx, as.integer(br))
  # one entry per connection, not per edge: a long branch is a chain of
  # inferred intermediates whose edges all carry the same split
  bl_all <- unique(nk[stats::na.omit(on_bridge)])
  bl_keys <- bl_all[informative(bl_all)]
  # path distance vs differences
  D <- net$distances
  P <- igraph::distances(g, hp$id, hp$id)
  same <- outer(hp$network, hp$network, "==") & upper.tri(D)
  dm <- if (any(same)) mean(P[same] == D[same]) else NA_real_
  data.frame(n_haplotypes = nh, n_networks = length(unique(hp$network)),
             network_length = igraph::ecount(g), true_length = sim$true_length,
             excess_steps = igraph::ecount(g) - sim$true_length,
             loops = igraph::ecount(g) - igraph::vcount(g) +
               igraph::components(g)$no,
             split_recall = recall, distance_match = dm,
             split_precision = precision,
             beyond_limit_links = length(bl_keys),
             beyond_limit_true = sum(bl_keys %in% tk))
}

#' Compare a network with TCS 1.21 output
#'
#' Reads the GML file written by the TCS program (Clement, Posada and
#' Crandall 2000) and compares it with a tcsR network built from the same
#' alignment: whether the same sequences are grouped into haplotypes, and
#' whether the path lengths between haplotypes (in mutational steps) agree.
#' Node labels in the GML must contain the sequence names, as TCS writes
#' them.
#'
#' @param net A `tcs_network`.
#' @param gml Path to the TCS `.gml` file.
#' @return A list with `haplotypes_match` (logical), `unmatched`
#'   (sequences TCS and tcsR group differently), `distance_agreement`
#'   (share of haplotype pairs whose path length is the same in both),
#'   `differences` (the pairs that differ), and `edges` (number of links in
#'   each).
#' @export
compare_tcs_gml <- function(net, gml) {
  tg <- .read_tcs_gml(gml)
  seqs <- names(net$assignment)
  # map TCS nodes to sequence names found in their labels
  lab <- tg$nodes$label
  tok <- lapply(lab, function(l) {
    l <- gsub("\\\\n|<br>|\\n", " ", l)
    intersect(strsplit(l, "[[:space:],;]+")[[1]], seqs)
  })
  tcs_hap <- rep(NA_character_, length(seqs)); names(tcs_hap) <- seqs
  for (i in seq_along(tok)) tcs_hap[tok[[i]]] <- tg$nodes$id[i]
  ok <- !is.na(tcs_hap)
  ours <- net$assignment[seqs]
  # same grouping?
  pair_same <- function(v) outer(v, v, "==")
  ps_t <- pair_same(tcs_hap[ok]); ps_o <- pair_same(ours[ok])
  bad <- names(which(rowSums(ps_t != ps_o) > 0))
  # path distances between sequences
  h <- igraph::graph_from_data_frame(tg$edges, directed = FALSE,
                                     vertices = data.frame(name = tg$nodes$id))
  pd <- function(gr, v) {
    u <- unique(v)
    igraph::distances(gr, u, u)[match(v, u), match(v, u), drop = FALSE]
  }
  dt <- pd(h, tcs_hap[ok])
  do <- pd(net$graph, ours[ok])
  ut <- upper.tri(dt)
  diff_pairs <- which(ut & (dt != do), arr.ind = TRUE)
  sn <- seqs[ok]
  list(haplotypes_match = !length(bad) && all(ok), unmatched = c(bad, seqs[!ok]),
       distance_agreement = mean(dt[ut] == do[ut]),
       differences = data.frame(seq1 = sn[diff_pairs[, 1]],
                                seq2 = sn[diff_pairs[, 2]],
                                tcs = dt[diff_pairs], tcsR = do[diff_pairs]),
       edges = c(tcs = nrow(tg$edges), tcsR = igraph::ecount(net$graph)))
}

.read_tcs_gml <- function(file) {
  txt <- paste(readLines(file, warn = FALSE), collapse = "\n")
  blocks <- function(kind) {
    m <- gregexpr(paste0("\\b", kind, "\\s*\\["), txt)[[1]]
    if (m[1] < 0) return(character(0))
    vapply(m, function(st) {
      i <- st + attr(m, "match.length")[1]; depth <- 1
      j <- i
      while (depth > 0 && j <= nchar(txt)) {
        ch <- substr(txt, j, j)
        if (ch == "[") depth <- depth + 1 else if (ch == "]") depth <- depth - 1
        j <- j + 1
      }
      substr(txt, i, j - 2)
    }, "")
  }
  field <- function(b, key) {
    m <- regmatches(b, regexec(paste0("\\b", key, "\\s+(\"[^\"]*\"|[^[:space:]]+)"), b))
    vapply(m, function(z) if (length(z) > 1) gsub("^\"|\"$", "", z[2]) else NA_character_, "")
  }
  nb <- blocks("node"); eb <- blocks("edge")
  nodes <- data.frame(id = field(nb, "id"), label = field(nb, "label"),
                      stringsAsFactors = FALSE)
  nodes$label[is.na(nodes$label)] <- ""
  edges <- data.frame(from = field(eb, "source"), to = field(eb, "target"),
                      stringsAsFactors = FALSE)
  list(nodes = nodes, edges = edges)
}

#' Validate tcsR on a data set with known results
#'
#' Runs the network on a validation data set and checks it against the
#' expected results in its `expected.yaml` file. A data set is a folder
#' holding an alignment, optionally a metadata file and TCS 1.21 output,
#' and `expected.yaml`, for example:
#'
#' ```
#' alignment: alignment.fasta     # FASTA or NEXUS
#' prob: 0.95                     # optional
#' n_haplotypes: 12
#' limit: 9
#' n_networks: 1
#' network_length: 12             # optional
#' tcs_gml: tcs_output.gml        # optional, written by TCS 1.21
#' ```
#'
#' Paths are relative to the folder. Any key left out is not checked.
#'
#' @param dir A data set folder, or a folder of data set folders.
#' @return A data frame with one row per check: `dataset`, `check`,
#'   `expected`, `observed` and `pass`.
#' @export
validate_dataset <- function(dir) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("needs the 'yaml' package")
  if (!file.exists(file.path(dir, "expected.yaml"))) {
    subs <- list.dirs(dir, recursive = FALSE)
    subs <- subs[file.exists(file.path(subs, "expected.yaml"))]
    if (!length(subs)) stop("no expected.yaml in ", dir, " or its subfolders")
    return(do.call(rbind, lapply(subs, validate_dataset)))
  }
  ex <- yaml::read_yaml(file.path(dir, "expected.yaml"))
  name <- ex$name %||% basename(dir)
  aln <- read_alignment(file.path(dir, ex$alignment))
  net <- tcs(aln, prob = ex$prob %||% 0.95, gaps = ex$gaps %||% "missing")
  obs <- list(n_haplotypes = nrow(net$haplotypes), limit = net$limit,
              n_networks = length(unique(net$haplotypes$network)),
              network_length = igraph::ecount(net$graph),
              n_intermediates = sum(igraph::V(net$graph)$type != "sampled"))
  rows <- list()
  for (k in intersect(names(obs), names(ex))) {
    rows[[length(rows) + 1L]] <- data.frame(
      dataset = name, check = k, expected = as.character(ex[[k]]),
      observed = as.character(obs[[k]]), pass = isTRUE(all.equal(as.numeric(ex[[k]]), as.numeric(obs[[k]]))))
  }
  if (!is.null(ex$tcs_gml)) {
    cmp <- compare_tcs_gml(net, file.path(dir, ex$tcs_gml))
    rows[[length(rows) + 1L]] <- data.frame(
      dataset = name, check = "TCS 1.21 haplotypes", expected = "same grouping",
      observed = if (cmp$haplotypes_match) "same grouping" else
        paste(length(cmp$unmatched), "sequences differ"),
      pass = cmp$haplotypes_match)
    rows[[length(rows) + 1L]] <- data.frame(
      dataset = name, check = "TCS 1.21 path lengths", expected = "1",
      observed = format(round(cmp$distance_agreement, 4)),
      pass = cmp$distance_agreement == 1)
  }
  do.call(rbind, rows)
}
