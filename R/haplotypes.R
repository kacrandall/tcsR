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
#' @return A list with `rep` (row index of each haplotype's representative
#'   sequence), `membership` (haplotype index of every sequence) and
#'   `ambiguous` (logical per haplotype).
#' @keywords internal
#' @noRd
.collapse <- function(code) {
  key <- apply(code, 1L, paste, collapse = ".")
  first <- match(key, key)
  uniq <- which(first == seq_along(first))
  nmiss <- rowSums(code[uniq, , drop = FALSE] == 0L)
  ord <- uniq[order(nmiss, uniq)]

  reps <- integer(0)
  ambiguous <- logical(0)
  assign_u <- integer(length(key))   # haplotype index for each unique row
  for (u in ord) {
    hap <- 0L
    if (length(reps) && any(code[u, ] == 0L)) {
      d <- .diff_to_all(code[reps, , drop = FALSE], code[u, ], length(reps))
      hit <- which(d == 0L)
      if (length(hit) == 1L) hap <- hit
    }
    if (hap == 0L) {
      reps <- c(reps, u)
      amb <- FALSE
      if (length(reps) > 1L && any(code[u, ] == 0L)) {
        d <- .diff_to_all(code[reps[-length(reps)], , drop = FALSE],
                          code[u, ], length(reps) - 1L)
        amb <- sum(d == 0L) > 1L
      }
      ambiguous <- c(ambiguous, amb)
      hap <- length(reps)
    }
    assign_u[u] <- hap
  }
  list(rep = reps, membership = assign_u[first], ambiguous = ambiguous)
}
