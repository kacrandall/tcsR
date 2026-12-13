#' Community detection with omeClust and association with metadata
#'
#' Runs omeClust (Rahnavard et al. 2021), a multi-resolution clustering
#' method, on the genetic distances between sequences, then tests whether
#' the detected communities are associated with metadata variables. The
#' association is measured by normalised mutual information (NMI, as
#' omeClust reports it) between community and variable, and tested by
#' permuting the variable among sequences. Numeric variables are split into
#' quartiles first.
#'
#' omeClust is a Python program. Install it with
#' `pip install omeClust` (or `reticulate::py_install("omeClust", pip = TRUE)`),
#' and make the `omeClust` command visible on the `PATH` or set
#' `options(tcsR.omeclust = "/path/to/omeClust")`.
#'
#' @param net A `tcs_network` (or `tcs_input`) with metadata.
#' @param by Metadata columns to test (and to pass to omeClust for its own
#'   enrichment scores).
#' @param resolution omeClust resolution: `"low"`, `"medium"` or `"high"`.
#' @param linkage Hierarchical clustering linkage passed to omeClust.
#' @param distance `"p"` (proportion of differing sites, default) or
#'   `"count"` (number of differences).
#' @param B Number of permutations for the association tests.
#' @param out_dir Directory for omeClust input and output.
#' @param seed Random seed.
#' @return A list of class `omeclust_result` with `clusters` (omeClust's
#'   cluster table), `assignment` (community of each sequence), `tests`
#'   (NMI and permutation p-value for each variable) and, when `net` is a
#'   network, `net` with a new metadata column `omeclust` so the network can
#'   be coloured by community: `plot(res$net, color_by = "omeclust")`.
#' @references Rahnavard A, Chatterjee S, Sayoldin B, Crandall KA,
#'   Tekola-Ayele F, Mallick H (2021) Omics community detection using
#'   multi-resolution clustering. Bioinformatics 37:3588-3594.
#' @export
omeclust_test <- function(net, by, resolution = c("low", "medium", "high"),
                          linkage = "average", distance = c("p", "count"),
                          B = 999, out_dir = file.path(tempdir(), "omeclust"),
                          seed = 1) {
  resolution <- match.arg(resolution)
  distance <- match.arg(distance)
  exe <- getOption("tcsR.omeclust", "")
  if (!nzchar(exe)) exe <- Sys.which("omeClust")
  if (!nzchar(exe)) {
    stop("omeClust was not found. Install it with `pip install omeClust` ",
         "and put it on the PATH, or set options(tcsR.omeclust = ...).",
         call. = FALSE)
  }
  d <- .stats_data(net)
  if (any(abs(d$weights - round(d$weights)) > 1e-8)) {
    stop("omeClust analysis needs sequence counts, not NGS frequencies")
  }
  ids <- make.unique(rownames(d$aln))
  code <- .encode(d$aln, gaps = "fifth", ambiguity = "missing")
  code[code == 16L] <- 0L
  code <- code[, colSums(code == 0L) == 0L, drop = FALSE]
  D <- .pairwise_diff(code)
  if (distance == "p") D <- D / ncol(code)
  dimnames(D) <- list(ids, ids)

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  dfile <- file.path(out_dir, "distance.tsv")
  mfile <- file.path(out_dir, "metadata.tsv")
  odir <- file.path(out_dir, "output")
  utils::write.table(cbind(feature = ids, as.data.frame(D)), dfile, sep = "\t",
                     quote = FALSE, row.names = FALSE)
  meta <- data.frame(feature = ids, stringsAsFactors = FALSE)
  for (b in by) meta[[b]] <- .sequence_meta(d$samples, d$metadata, b)
  utils::write.table(meta, mfile, sep = "\t", quote = FALSE, row.names = FALSE)
  .run(exe, c("-i", dfile, "-o", odir, "--metadata", mfile,
              "--resolution", resolution, "-c", linkage))
  cf <- file.path(odir, "clusters.txt")
  if (!file.exists(cf)) stop("omeClust did not write ", cf)
  clusters <- read_omeclust(cf)

  assignment <- rep(NA_character_, length(ids))
  names(assignment) <- ids
  for (r in seq_len(nrow(clusters))) {
    assignment[clusters$members[[r]]] <- clusters$cluster[r]
  }
  set.seed(seed)
  tests <- do.call(rbind, lapply(by, function(b) {
    v <- meta[[b]]
    ok <- !is.na(v) & !is.na(assignment)
    if (is.numeric(v)) {
      v <- cut(v, unique(stats::quantile(v[ok], 0:4 / 4)), include.lowest = TRUE)
    }
    obs <- .nmi(assignment[ok], v[ok])
    perm <- vapply(seq_len(B), function(i) .nmi(assignment[ok], sample(v[ok])), 0)
    data.frame(variable = b, nmi = obs,
               p_value = (sum(perm >= obs - 1e-12) + 1) / (B + 1))
  }))
  res <- list(clusters = clusters, assignment = assignment, tests = tests)
  if (inherits(net, "tcs_network")) {
    # add the community to the metadata, by sample (majority community)
    s <- net$samples
    comm <- tapply(assignment[make.unique(s$sequence)], s$sample, function(z) {
      z <- z[!is.na(z)]
      if (length(z)) names(sort(table(z), decreasing = TRUE))[1] else NA_character_
    })
    md <- net$metadata
    if (is.null(md)) md <- data.frame(sample = unique(s$sample))
    md$omeclust <- unname(comm[md$sample])
    net$metadata <- md
    res$net <- net
  }
  class(res) <- "omeclust_result"
  res
}

#' Read an omeClust `clusters.txt` file
#'
#' @param file Path to `clusters.txt`.
#' @return A data frame with `cluster`, `members` (list), `n`,
#'   `resolution_score`, `branch_condensed_distance` and any metadata
#'   enrichment columns.
#' @export
read_omeclust <- function(file) {
  x <- utils::read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
  names(x)[1:2] <- c("cluster", "members")
  x$members <- I(strsplit(x$members, ";", fixed = TRUE))
  x
}

#' @export
print.omeclust_result <- function(x, ...) {
  cat(sprintf("omeClust: %d communities over %d sequences\n",
              nrow(x$clusters), length(x$assignment)))
  print(x$tests, row.names = FALSE, digits = 3)
  invisible(x)
}

# Normalised mutual information (arithmetic-mean normalisation, as in
# scikit-learn's default used by omeClust).
.nmi <- function(a, b) {
  tab <- table(a, b) / length(a)
  pa <- rowSums(tab); pb <- colSums(tab)
  nz <- tab > 0
  mi <- sum(tab[nz] * log(tab[nz] / outer(pa, pb)[nz]))
  ha <- -sum(pa[pa > 0] * log(pa[pa > 0]))
  hb <- -sum(pb[pb > 0] * log(pb[pb > 0]))
  if (ha + hb == 0) return(1)
  mi / ((ha + hb) / 2)
}
