#' Collapse sequences into haplotypes
#'
#' Identical sequences are merged. A sequence with missing data (N, ?, gaps
#' when gaps are treated as missing, or ambiguity codes when they are treated
#' as missing) is merged into a more complete haplotype only when it is
#' compatible with exactly one such haplotype, as in TCS. Sequences
#' compatible with several haplotypes are kept as their own haplotype and
#' flagged as ambiguous.
#'
#' @param code Encoded alignment (see `.encode`).
#' @param sites Columns that can differ between sequences (see
#'   `.variable_sites`). Other columns never add to a distance, so
#'   compatibility is checked on these only, which is much faster for long
#'   alignments such as whole genomes.
#' @return A list with `rep` (row index of each haplotype's representative
#'   sequence), `membership` (haplotype index of every sequence) and
#'   `ambiguous` (logical per haplotype).
#' @keywords internal
#' @noRd
.collapse <- function(code, sites = seq_len(ncol(code)), nmiss = NULL) {
  if (is.null(nmiss)) nmiss <- .site_row_summary(code)$nmiss
  first <- .first_identical_row(code)
  uniq <- which(first == seq_along(first))
  ord <- uniq[order(nmiss[uniq], uniq)]
  # Bit-packed variable sites of every sequence; distances to the current
  # representatives are computed in place, without copying rows.
  P <- .pack_seqs(code[, sites, drop = FALSE])

  reps <- integer(0)
  ambiguous <- logical(0)
  assign_u <- integer(length(first))   # haplotype index for each unique row
  for (u in ord) {
    hap <- 0L
    if (length(reps) && nmiss[u] > 0L) {
      d <- .diff_packed(P, P[u, ], reps, 0L)
      hit <- which(d == 0L)
      if (length(hit) == 1L) hap <- hit
    }
    if (hap == 0L) {
      reps <- c(reps, u)
      amb <- FALSE
      if (length(reps) > 1L && nmiss[u] > 0L) {
        d <- .diff_packed(P, P[u, ], reps[-length(reps)], 0L)
        amb <- sum(d == 0L) > 1L
      }
      ambiguous <- c(ambiguous, amb)
      hap <- length(reps)
    }
    assign_u[u] <- hap
  }
  list(rep = reps, membership = assign_u[first], ambiguous = ambiguous)
}

# Columns where two sequences can differ: those with more than one distinct
# non-missing state. Every other column adds nothing to any distance.
.variable_sites <- function(code) {
  v <- .site_row_summary(code)$sites
  if (!length(v)) v <- 1L
  v
}
