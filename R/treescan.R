#' Tree scanning for phenotype or trait associations
#'
#' Tree scanning (Templeton et al. 2005) cuts each branch of the haplotype
#' network in turn. The cut splits the haplotypes into two allelic classes,
#' A and B, and the association between those classes and a phenotype is
#' tested. A numeric phenotype is tested with the one-way ANOVA F statistic;
#' a categorical one (for example location, host or disease status) with the
#' Pearson contingency chi-square. Significance comes from permuting the
#' phenotype among individuals, and p-values are corrected for testing many
#' branches with the step-down minP resampling method of Westfall and Young
#' (1993), as in the paper.
#'
#' Haploid data (each sequence is one individual, the default) give two
#' classes per cut, A and B. Diploid data (`individual` names the metadata
#' column that pairs the two sequences of each individual) give the genotypes
#' AA, AB and BB.
#'
#' Significant branches that are adjacent in the network form a set; the
#' branch with the largest effect in each set is its *peak*. With
#' `rounds = 2` (haploid data), the peak branches are cut and each resulting
#' allelic class is scanned again on its own, as in the paper's second round.
#'
#' Only branches whose removal splits the network can define a partition.
#' Edges inside loops are not scanned; resolve loops first if they matter.
#' Runs of unsampled intermediates define one partition and are tested once.
#'
#' @param net A `tcs_network` with metadata.
#' @param phenotype Metadata column with the phenotype.
#' @param individual Optional metadata column identifying diploid
#'   individuals (two sequences each). `NULL` treats each sequence as an
#'   individual.
#' @param B Number of permutations.
#' @param min_count Skip a branch when the rarer allele has `min_count` or
#'   fewer observations (the paper's c).
#' @param alpha Significance level for peaks and the second round.
#' @param rounds 1 or 2.
#' @param seed Random seed.
#' @return An object of class `tree_scan`: a list with `branches` (one row
#'   per tested branch: the haplotypes on each side, counts, statistic, the
#'   proportion of phenotypic variance explained `pvk` for numeric
#'   phenotypes, raw and adjusted p-values, and whether it is a peak), and
#'   `round2` (a list of scans within each allele class) when `rounds = 2`.
#' @references Templeton AR, Maxwell T, Posada D, Stengard JH, Boerwinkle E,
#'   Sing CF (2005) Tree scanning. Genetics 169:441-453.
#'   Westfall PH, Young SS (1993) Resampling-Based Multiple Testing. Wiley.
#' @export
tree_scan <- function(net, phenotype, individual = NULL, B = 999,
                      min_count = 0, alpha = 0.05, rounds = 1, seed = 1) {
  set.seed(seed)
  dat <- .scan_data(net, phenotype, individual)
  res <- .scan_once(net$graph, dat, B, min_count, alpha)
  out <- list(branches = res, phenotype = phenotype,
              type = if (is.numeric(dat$y)) "numeric" else "categorical",
              ploidy = dat$ploidy, B = B, n_individuals = length(dat$y),
              loop_edges = sum(!.is_bridge(net$graph)))
  if (rounds >= 2 && nrow(res) && any(res$peak)) {
    if (dat$ploidy == 2) {
      warning("a second round is implemented for haploid data only")
    } else {
      g <- net$graph
      cut <- unlist(res$edge_ids[res$peak])
      g2 <- igraph::delete_edges(g, cut)
      memb <- igraph::components(g2)$membership
      out$round2 <- list()
      for (k in unique(memb)) {
        vk <- which(memb == k)
        haps <- intersect(igraph::V(g)$name[vk], dat$hap_levels)
        keep <- dat$hap1 %in% haps
        if (sum(keep) < 4 || length(haps) < 2) next
        sub <- dat
        sub$y <- dat$y[keep]; sub$hap1 <- dat$hap1[keep]
        sg <- igraph::induced_subgraph(g, vk)
        r2 <- .scan_once(sg, sub, B, min_count, alpha)
        if (nrow(r2)) out$round2[[paste(sort(haps), collapse = ",")]] <- r2
      }
    }
  }
  class(out) <- "tree_scan"
  out
}

#' @export
print.tree_scan <- function(x, ...) {
  cat(sprintf("Tree scan of '%s' (%s, %s), %d individuals, %d permutations\n",
              x$phenotype, x$type, if (x$ploidy == 2) "diploid" else "haploid",
              x$n_individuals, x$B))
  b <- x$branches
  cat(sprintf("  %d branches tested; %d significant after step-down correction\n",
              nrow(b), sum(b$p_adjusted <= 0.05)))
  if (x$loop_edges > 0) {
    cat(sprintf("  %d edges in loops were not scanned\n", x$loop_edges))
  }
  if (nrow(b)) {
    show <- b[order(b$p_adjusted, b$p_raw), c("branch", "n_A", "n_B",
                                              "statistic", "pvk", "p_raw",
                                              "p_adjusted", "peak")]
    print(utils::head(show, 10), row.names = FALSE, digits = 3)
  }
  if (length(x$round2)) {
    cat("Second round (within first-round allele classes):\n")
    for (nm in names(x$round2)) {
      r <- x$round2[[nm]]
      cat(sprintf("  class {%s}: %d branches, %d significant\n",
                  if (nchar(nm) > 40) paste0(substr(nm, 1, 37), "...") else nm,
                  nrow(r), sum(r$p_adjusted <= 0.05)))
    }
  }
  invisible(x)
}

# Individuals, their haplotype(s) and phenotype.
.scan_data <- function(net, phenotype, individual) {
  s <- net$samples
  w <- s$weight
  if (any(abs(w - round(w)) > 1e-8)) {
    stop("tree scanning needs sequence counts, not NGS frequencies", call. = FALSE)
  }
  idx <- rep(seq_len(nrow(s)), round(w))
  s <- s[idx, , drop = FALSE]
  y <- .sequence_meta(s, net$metadata, phenotype)
  if (is.null(individual)) {
    ok <- !is.na(y)
    return(list(y = y[ok], hap1 = s$haplotype[ok], hap2 = NULL, ploidy = 1,
                hap_levels = net$haplotypes$id))
  }
  ind <- .sequence_meta(s, net$metadata, individual)
  tab <- table(ind)
  if (any(tab != 2)) stop("each individual needs exactly two sequences")
  o <- order(ind)
  s <- s[o, ]; y <- y[o]; ind <- ind[o]
  first <- seq(1, nrow(s), by = 2)
  if (any(y[first] != y[first + 1L], na.rm = TRUE)) {
    stop("phenotype differs between the two sequences of an individual")
  }
  ok <- !is.na(y[first])
  list(y = y[first][ok], hap1 = s$haplotype[first][ok],
       hap2 = s$haplotype[first + 1L][ok], ploidy = 2,
       hap_levels = net$haplotypes$id)
}

.is_bridge <- function(g) {
  br <- if (exists("bridges", envir = asNamespace("igraph"))) {
    as.integer(igraph::bridges(g))
  } else integer(0)
  seq_len(igraph::ecount(g)) %in% br
}

# Candidate partitions: one per bridge chain.
.scan_partitions <- function(g, haps) {
  is_br <- .is_bridge(g)
  name <- igraph::V(g)$name
  parts <- list()
  seen <- character(0)
  for (e in which(is_br)) {
    memb <- igraph::components(igraph::delete_edges(g, e))$membership
    ends <- igraph::ends(g, e, names = FALSE)
    sideA <- name[memb == memb[ends[1]]]
    a <- sort(intersect(sideA, haps))
    b <- sort(setdiff(haps, a))
    if (!length(a) || !length(b)) next
    key <- paste(if (haps[1] %in% a) a else b, collapse = ",")
    hit <- match(key, seen)
    if (!is.na(hit)) {
      parts[[hit]]$edges <- c(parts[[hit]]$edges, e)
      next
    }
    seen <- c(seen, key)
    parts[[length(parts) + 1L]] <- list(A = a, B = b, edges = e)
  }
  parts
}

.scan_once <- function(g, dat, B, min_count, alpha) {
  haps <- intersect(dat$hap_levels, unique(c(dat$hap1, dat$hap2)))
  parts <- .scan_partitions(g, haps)
  geno <- list(); keep <- logical(0)
  for (p in parts) {
    gB <- as.integer(dat$hap1 %in% p$B) +
      if (!is.null(dat$hap2)) as.integer(dat$hap2 %in% p$B) else 0L
    nB <- sum(gB); nA <- length(gB) * (if (is.null(dat$hap2)) 1 else 2) - nB
    keep <- c(keep, min(nA, nB) > min_count)
    geno[[length(geno) + 1L]] <- gB
  }
  parts <- parts[keep]; geno <- geno[keep]
  if (!length(parts)) return(.empty_scan())
  y <- dat$y
  numeric_y <- is.numeric(y)
  if (!numeric_y) y <- as.integer(factor(y))
  stat <- function(yy) vapply(geno, function(gB) .assoc_stat(yy, gB, numeric_y), 0)
  obs <- stat(y)
  perm <- matrix(0, B, length(obs))
  for (b in seq_len(B)) perm[b, ] <- stat(sample(y))
  p_raw <- (colSums(perm >= rep(obs, each = B) - 1e-10) + 1) / (B + 1)
  p_adj <- .stepdown_minp(obs, perm)
  pvk <- if (numeric_y) vapply(geno, function(gB) .pvk(dat$y, gB), 0) else NA_real_
  nm <- igraph::V(g)$name
  label <- vapply(parts, function(p) {
    e <- p$edges[1]
    ends <- nm[igraph::ends(g, e, names = FALSE)]
    .branch_label(g, p$edges)
  }, "")
  res <- data.frame(
    branch = label,
    side_A = vapply(parts, function(p) paste(p$A, collapse = ","), ""),
    side_B = vapply(parts, function(p) paste(p$B, collapse = ","), ""),
    n_A = vapply(geno, function(gB) sum(if (is.null(dat$hap2)) gB == 0 else 2 - gB), 0),
    n_B = vapply(geno, sum, 0),
    statistic = obs, pvk = pvk, p_raw = p_raw, p_adjusted = p_adj,
    stringsAsFactors = FALSE)
  res$edge_ids <- I(lapply(parts, `[[`, "edges"))
  res$peak <- .peaks(g, res, alpha, numeric_y)
  res
}

.empty_scan <- function() {
  data.frame(branch = character(0), side_A = character(0),
             side_B = character(0), n_A = numeric(0), n_B = numeric(0),
             statistic = numeric(0), pvk = numeric(0), p_raw = numeric(0),
             p_adjusted = numeric(0), edge_ids = I(list()), peak = logical(0))
}

# Label a branch by the sampled haplotypes (or branch points) at the ends of
# the run of edges it belongs to.
.branch_label <- function(g, edges) {
  nm <- igraph::V(g)$name
  type <- igraph::V(g)$type
  deg <- igraph::degree(g)
  key <- type == "sampled" | deg != 2
  walk <- function(from, prev) {
    cur <- from
    while (!key[cur]) {
      nb <- setdiff(as.integer(igraph::neighbors(g, cur)), prev)
      if (!length(nb)) break
      prev <- cur; cur <- nb[1]
    }
    nm[cur]
  }
  ends <- igraph::ends(g, edges[1], names = FALSE)
  paste(walk(ends[1], ends[2]), walk(ends[2], ends[1]), sep = "--")
}

.assoc_stat <- function(y, g, numeric_y) {
  if (numeric_y) {
    lv <- unique(g)
    k <- length(lv)
    n <- length(y)
    if (k < 2 || n <= k) return(0)
    m <- mean(y)
    gm <- tapply(y, g, mean); gn <- tapply(y, g, length)
    ssb <- sum(gn * (gm - m)^2)
    ssw <- sum((y - gm[as.character(g)])^2)
    if (ssw <= 0) return(if (ssb > 0) Inf else 0)
    (ssb / (k - 1)) / (ssw / (n - k))
  } else {
    tab <- table(g, y)
    e <- outer(rowSums(tab), colSums(tab)) / sum(tab)
    sum(ifelse(e > 0, (tab - e)^2 / e, 0))
  }
}

# Boerwinkle & Sing (1986) bias-corrected genetic variance / total variance.
.pvk <- function(y, g) {
  n <- length(y); k <- length(unique(g))
  m <- mean(y)
  gm <- tapply(y, g, mean); gn <- tapply(y, g, length)
  ssw <- sum((y - gm[as.character(g)])^2)
  s2g <- sum(gn * (gm - m)^2) / n - (k - 1) / n * ssw / (n - k)
  s2g / stats::var(y)
}

# Westfall-Young step-down minP adjusted p-values from a permutation matrix.
.stepdown_minp <- function(obs, perm) {
  B <- nrow(perm); m <- ncol(perm)
  # permutation p-values of every permuted statistic within its column
  pp <- apply(perm, 2, function(col) {
    r <- rank(-col, ties.method = "max")
    (r + 1) / (B + 1)
  })
  if (is.null(dim(pp))) pp <- matrix(pp, nrow = B)
  p_obs <- (colSums(perm >= rep(obs, each = B) - 1e-10) + 1) / (B + 1)
  ord <- order(p_obs)
  adj <- numeric(m)
  q <- rep(Inf, B)
  for (i in rev(seq_len(m))) {
    j <- ord[i]
    q <- pmin(q, pp[, j])
    adj[j] <- (sum(q <= p_obs[j] + 1e-12) + 1) / (B + 1)
  }
  adj <- adj[ord]
  adj <- cummax(adj)
  out <- numeric(m); out[ord] <- pmin(adj, 1)
  out
}

# Peak branches: among significant branches, group those adjacent in the
# network (sharing a vertex at the ends of their edge runs) and pick the one
# with the largest effect in each group.
.peaks <- function(g, res, alpha, numeric_y) {
  sig <- which(res$p_adjusted <= alpha)
  peak <- logical(nrow(res))
  if (!length(sig)) return(peak)
  ends <- lapply(res$branch[sig], function(b) strsplit(b, "--", fixed = TRUE)[[1]])
  adj <- matrix(FALSE, length(sig), length(sig))
  for (i in seq_along(sig)) for (j in seq_along(sig)) {
    adj[i, j] <- length(intersect(ends[[i]], ends[[j]])) > 0
  }
  comp <- igraph::components(igraph::graph_from_adjacency_matrix(adj,
                                                                 mode = "undirected"))$membership
  eff <- if (numeric_y) res$pvk[sig] else res$statistic[sig]
  for (k in unique(comp)) {
    i <- which(comp == k)
    peak[sig[i[which.max(eff[i])]]] <- TRUE
  }
  peak
}
