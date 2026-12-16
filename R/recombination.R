#' Test for recombination between haplotype networks
#'
#' The cladogram-based test for recombination of Crandall and Templeton
#' (1999). Statistical parsimony splits the haplotypes into separate
#' networks when they differ by more than the parsimony limit; if all
#' haplotypes fall in one network there is no evidence for recombination
#' from this test. Otherwise, a network that arose by recombination between
#' two others is expected to be joined to them by two branches that meet at
#' a common node, and the mutations on the two branches should be
#' physically clustered: all the sites the recombinant shares with one
#' parental network lie 5' of all the sites it shares with the other.
#'
#' For each candidate recombinant network R and each pair of other networks
#' (P1, P2), the haplotypes r, p1 and p2 that give the shortest three-branch
#' tree are chosen. At sites where p1 and p2 differ, r matches p1 (`alpha`
#' sites, on the branch to P2) or p2 (`beta` sites, on the branch to P1).
#' The sites are ordered 5' to 3' and the number of `alpha` sites among the
#' first `alpha` sites (`kappa`) is compared with the hypergeometric
#' distribution of equation 5.3, \eqn{P(K \ge \kappa)}{P(K >= kappa)}. Both
#' orientations (alpha first or beta first) are tried; `p_one_sided` is the
#' tail probability of the observed orientation, as in the paper, and
#' `p_value` doubles the smaller of the two to allow for choosing the
#' orientation. The same test covers the paper's second case, a recombinant
#' joined by a single branch: the homoplasies it shares with a third network
#' are the sites at which it matches that network.
#'
#' @section The tail of equation 5.3:
#' Equation 5.3 of Crandall and Templeton (1999) is written as the inclusive
#' tail \eqn{P(K \ge \kappa)}{P(K >= kappa)}, and that is what this function
#' reports. The worked example of that chapter gives `p = 0.0008` for
#' `alpha = 18`, `beta = 6`, `kappa = 16`, whereas the inclusive tail of the
#' hypergeometric distribution for those values is `0.0179`; the published
#' number is the strict tail, `P(K >= 17) = 0.00081`. The chapter's text and
#' its worked number therefore disagree by one step, and `tcsR` follows the
#' equation rather than the example: for a discrete statistic the inclusive
#' tail is the one that keeps the test at or below its nominal level, and
#' the simulations in the validation report (`inst/validation/validation_report.Rmd`) confirm a family-wise false
#' positive rate at or under 0.05 with it.
#'
#' Sites where r differs from both parents (`private`) are mutations that
#' accumulated after the recombination event; when there are none, the
#' recombinant could also be a PCR artefact (Crandall and Templeton 1999).
#'
#' @param net A `tcs_network` built with the parsimony limit (not
#'   `connect_all = TRUE`), so that separate networks are kept apart.
#' @param neighbours Number of nearest networks (by minimum distance) to
#'   consider as parents of each candidate recombinant.
#' @param min_sites Minimum number of informative sites (`alpha + beta`).
#' @param alpha_level Level used to flag significant tests after Holm
#'   adjustment.
#' @return A data frame of class `recombination_test` with one row per
#'   tested triplet: the `recombinant` network and the `parent_1` and
#'   `parent_2` networks, the haplotypes used, `alpha`, `beta`, `kappa`,
#'   `orientation`, the breakpoint interval (`break_after`, `break_before`,
#'   alignment columns), `private` mutations, `p_one_sided`, `p_value` and
#'   the Holm-adjusted `p_adjusted`.
#' @references Crandall KA, Templeton AR (1999) Statistical methods for
#'   detecting recombination. In: Crandall KA (ed) The Evolution of HIV,
#'   pp 153-176. Johns Hopkins University Press, Baltimore.
#' @export
recombination_test <- function(net, neighbours = 3, min_sites = 4,
                               alpha_level = 0.05) {
  if (isTRUE(net$settings$connect_all)) {
    stop("build the network with the parsimony limit (connect_all = FALSE)")
  }
  hp <- net$haplotypes
  comp <- hp$network
  nets <- sort(unique(comp))
  empty <- .empty_recomb()
  if (length(nets) < 3) {
    attr(empty, "message") <- if (length(nets) == 1)
      "All haplotypes form one network: no evidence for recombination." else
        "Only two networks: a recombinant needs two parental networks."
    attr(empty, "networks") <- length(nets)
    return(empty)
  }
  seqs <- net$sequences[hp$id]
  code <- .encode(do.call(rbind, strsplit(toupper(seqs), "")),
                  gaps = "fifth", ambiguity = "missing")
  single <- code %in% c(1L, 2L, 4L, 8L, 16L)
  dim(single) <- dim(code)
  D <- .pairwise_diff(code)
  # minimum distance between networks
  nd <- matrix(Inf, length(nets), length(nets))
  for (a in seq_along(nets)) for (b in seq_along(nets)) if (a != b) {
    nd[a, b] <- min(D[comp == nets[a], comp == nets[b], drop = FALSE])
  }
  rows <- list()
  for (a in seq_along(nets)) {
    near <- order(nd[a, ])[seq_len(min(neighbours, length(nets) - 1))]
    if (length(near) < 2) next
    pr <- utils::combn(near, 2)
    for (j in seq_len(ncol(pr))) {
      b <- pr[1, j]; c <- pr[2, j]
      ia <- which(comp == nets[a]); ib <- which(comp == nets[b])
      ic <- which(comp == nets[c])
      # shortest three-branch tree: r in R with its nearest p1, p2
      best <- NULL
      for (r in ia) {
        p1 <- ib[which.min(D[r, ib])]; p2 <- ic[which.min(D[r, ic])]
        len <- D[r, p1] + D[r, p2] + D[p1, p2]
        if (is.null(best) || len < best$len) best <- list(r = r, p1 = p1, p2 = p2, len = len)
      }
      t <- .recomb_triplet(code, single, best$r, best$p1, best$p2)
      if (t$alpha + t$beta < min_sites || t$alpha == 0 || t$beta == 0) next
      rows[[length(rows) + 1L]] <- data.frame(
        recombinant = nets[a], parent_1 = nets[b], parent_2 = nets[c],
        haplotype = hp$id[best$r], parent_1_haplotype = hp$id[best$p1],
        parent_2_haplotype = hp$id[best$p2],
        alpha = t$alpha, beta = t$beta, kappa = t$kappa,
        orientation = t$orientation, break_after = t$break_after,
        break_before = t$break_before, private = t$private,
        p_one_sided = t$p_one, p_value = t$p, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) {
    attr(empty, "message") <- "No triplet of networks had enough informative sites."
    attr(empty, "networks") <- length(nets)
    return(empty)
  }
  res <- do.call(rbind, rows)
  # each unordered triplet with the same recombinant once
  key <- paste(res$recombinant, pmin(res$parent_1, res$parent_2),
               pmax(res$parent_1, res$parent_2))
  res <- res[!duplicated(key), ]
  res$p_adjusted <- stats::p.adjust(res$p_value, "holm")
  res$significant <- res$p_adjusted <= alpha_level
  res <- res[order(res$p_value), ]
  rownames(res) <- NULL
  attr(res, "networks") <- length(nets)
  class(res) <- c("recombination_test", "data.frame")
  res
}

# alpha/beta sites, kappa and hypergeometric tails for one triplet.
.recomb_triplet <- function(code, single, r, p1, p2) {
  ok <- single[r, ] & single[p1, ] & single[p2, ]
  dif <- ok & code[p1, ] != code[p2, ]
  a_sites <- which(dif & code[r, ] == code[p1, ])   # r matches parent 1
  b_sites <- which(dif & code[r, ] == code[p2, ])   # r matches parent 2
  private <- sum(ok & code[r, ] != code[p1, ] & code[r, ] != code[p2, ])
  al <- length(a_sites); be <- length(b_sites)
  pos <- sort(c(a_sites, b_sites))
  is_a <- pos %in% a_sites
  k_a <- sum(is_a[seq_len(al)])                     # alpha among first alpha
  k_b <- sum(!is_a[seq_len(be)])                    # beta among first beta
  p_a <- stats::phyper(k_a - 1, al, be, al, lower.tail = FALSE)
  p_b <- stats::phyper(k_b - 1, be, al, be, lower.tail = FALSE)
  a_first <- p_a <= p_b
  # breakpoint: split that best separates the two kinds of sites
  first <- if (a_first) is_a else !is_a
  score <- vapply(0:length(pos), function(s)
    sum(first[seq_len(s)]) + sum(!first[seq_len(length(pos) - s) + s]), 0)
  s <- which.max(score) - 1
  list(alpha = al, beta = be, kappa = if (a_first) k_a else k_b,
       orientation = if (a_first) "parent_1 5', parent_2 3'" else
         "parent_2 5', parent_1 3'",
       break_after = if (s > 0) pos[s] else NA_integer_,
       break_before = if (s < length(pos)) pos[s + 1] else NA_integer_,
       private = private, p_one = min(p_a, p_b),
       p = min(1, 2 * min(p_a, p_b)))
}

.empty_recomb <- function() {
  structure(data.frame(recombinant = integer(0), parent_1 = integer(0),
                       parent_2 = integer(0), p_value = numeric(0)),
            class = c("recombination_test", "data.frame"))
}

#' @export
print.recombination_test <- function(x, n = 10, ...) {
  nn <- attr(x, "networks")
  cat(sprintf("Recombination test (Crandall & Templeton 1999): %s networks\n",
              if (is.null(nn)) "?" else nn))
  if (!nrow(x)) {
    cat(attr(x, "message") %||% "No tests.", "\n")
    return(invisible(x))
  }
  cat(sprintf("%d triplets tested, %d significant after Holm adjustment\n\n",
              nrow(x), sum(x$significant)))
  y <- utils::head(as.data.frame(x), n)
  y$breakpoint <- ifelse(is.na(y$break_after) | is.na(y$break_before), "",
                         paste0(y$break_after, "-", y$break_before))
  y$p_value <- signif(y$p_value, 3); y$p_adjusted <- signif(y$p_adjusted, 3)
  print(y[, c("recombinant", "parent_1", "parent_2", "haplotype", "alpha",
              "beta", "kappa", "breakpoint", "private", "p_value", "p_adjusted")],
        row.names = FALSE)
  invisible(x)
}
