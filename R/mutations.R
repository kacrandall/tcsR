#' Mutations on the links of a network
#'
#' Lists, for every link of the network, the alignment column(s) at which
#' the two haplotypes it joins differ, with the character states at each
#' end. Every link in a statistical parsimony network is one mutational
#' step, so a branch of k steps through unsampled intermediates shows k
#' links, each with its own character change. Sites where either end has
#' missing data are not counted as changes.
#'
#' The same information is shown when hovering over a link in the
#' interactive plot (`plot(net, interactive = TRUE)`) and can be printed on
#' the links of the static plot (`plot(net, mutations = TRUE)`).
#'
#' @param net A `tcs_network`.
#' @param offset Number added to alignment column numbers, for example to
#'   give positions in reference-genome coordinates.
#' @param frame For protein-coding alignments, the alignment column where
#'   the first complete codon starts (1, 2 or 3). Adds the amino-acid change
#'   and whether each change is synonymous or nonsynonymous (standard
#'   genetic code; codons with gaps or missing data give `NA`).
#' @return A data frame with one row per change: `from`, `to` (vertex
#'   names, as in the network's edge list), `site`, `from_state`,
#'   `to_state`, `label` (for example `"A123G"`), `type` (transition,
#'   transversion or indel) and `beyond_limit`.
#' @examples
#' f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
#' net <- tcs(read_alignment(f))
#' head(edge_mutations(net))
#' @export
edge_mutations <- function(net, offset = 0, frame = NULL) {
  g <- net$graph
  el <- igraph::as_edgelist(g, names = TRUE)
  beyond <- igraph::E(g)$beyond_limit
  if (is.null(beyond)) beyond <- rep(FALSE, nrow(el))
  empty <- data.frame(from = character(0), to = character(0), site = integer(0),
                      from_state = character(0), to_state = character(0),
                      label = character(0), type = character(0),
                      beyond_limit = logical(0))
  if (!nrow(el)) return(empty)
  ch <- .pair_changes(net, el[, 1], el[, 2], offset)
  rows <- lapply(seq_len(nrow(el)), function(i) {
    d <- ch[[i]]
    if (!nrow(d)) return(NULL)
    data.frame(from = el[i, 1], to = el[i, 2], site = d$site,
               from_state = d$from_state, to_state = d$to_state,
               label = paste0(d$from_state, d$site, d$to_state),
               type = .change_type(d$from_state, d$to_state),
               beyond_limit = beyond[i], stringsAsFactors = FALSE)
  })
  out0 <- do.call(rbind, rows)
  if (!is.null(frame) && !is.null(out0)) {
    out0 <- cbind(out0, .codon_effect(net, out0, frame, offset))
  }
  rows <- list(out0)
  out <- do.call(rbind, rows)
  if (is.null(out)) return(empty)
  rownames(out) <- NULL
  out
}

# Character changes between pairs of vertices (by name); used for drawn
# edges, which may stand for collapsed runs of several steps.
.pair_changes <- function(net, from, to, offset = 0) {
  s <- net$sequences
  m <- do.call(rbind, strsplit(toupper(s), ""))
  rownames(m) <- names(s)
  code <- .encode(m, gaps = net$settings$gaps %||% "missing",
                  ambiguity = "missing")
  rownames(code) <- names(s)
  lapply(seq_along(from), function(i) {
    a <- code[from[i], ]; b <- code[to[i], ]
    d <- which(a > 0L & b > 0L & bitwAnd(a, b) == 0L)
    data.frame(site = d + offset, from_state = m[from[i], d],
               to_state = m[to[i], d], stringsAsFactors = FALSE)
  })
}

# One label per edge of graph g (several changes joined), in edge order.
.edge_labels <- function(net, g, sep = ", ", offset = 0, max_sites = Inf) {
  el <- igraph::as_edgelist(g, names = TRUE)
  ch <- .pair_changes(net, el[, 1], el[, 2], offset)
  vapply(ch, function(d) {
    if (!nrow(d)) return("")
    lab <- paste0(d$from_state, d$site, d$to_state)
    if (length(lab) > max_sites) "" else paste(lab, collapse = sep)
  }, "")
}

# Transition (A<->G, C<->T), transversion, or gap change.
.change_type <- function(from, to) {
  pur <- c("A", "G"); pyr <- c("C", "T")
  ifelse(from == "-" | to == "-", "indel",
         ifelse((from %in% pur & to %in% pur) | (from %in% pyr & to %in% pyr),
                "transition", "transversion"))
}

#' Homoplasious sites in a network
#'
#' Sites that change on more than one link of the network. With no
#' recombination, these are parallel or reverse mutations (homoplasies);
#' many homoplasies clustered along the sequence can point to recombination
#' (see [recombination_test()]).
#'
#' A loop in the network is drawn because the data allow more than one
#' path, so every site that changes along the loop changes on both sides of
#' it, and it is not known which of those sites is the homoplastic one.
#' Such sites are marked `loop_only`: all their changes lie on links that
#' are part of a loop. Sites with changes outside loops are homoplastic on
#' every resolution of the network.
#'
#' @section Accuracy, and when not to use this:
#' On simulated genealogies with rate variation among sites and no
#' recombination, this function recovers 70-75% of the sites that truly
#' mutated more than once, and 76-85% of the sites it calls outside loops
#' are true homoplasies (500 replicates per condition; see
#' the validation report, `inst/validation/validation_report.Rmd`).
#'
#' Under recombination it is not usable. Recombination makes the sites'
#' genealogies conflict, so a single network cannot satisfy them all and the
#' extra changes it is forced to draw look exactly like repeat mutation:
#' precision outside loops falls from 0.76 with no recombination to 0.17,
#' 0.07 and 0.04 at rho = 2, 10 and 50, while recall rises, so
#' nearly every call is a false positive. Test for recombination first with
#' [recombination_test()], and treat these calls as evidence of conflict
#' rather than of repeat mutation whenever that test is significant or the
#' network carries many loops.
#'
#' @inheritParams edge_mutations
#' @return A data frame with one row per site that changes more than once:
#'   `site`, number of `changes`, the `changes` themselves, the links they
#'   are on and `loop_only`.
#' @export
homoplasy_sites <- function(net, offset = 0) {
  mu <- edge_mutations(net, offset = offset)
  if (!nrow(mu)) {
    return(data.frame(site = integer(0), n_changes = integer(0),
                      changes = character(0), links = character(0),
                      loop_only = logical(0)))
  }
  g <- net$graph
  br <- igraph::ends(g, igraph::bridges(g))
  bridge_key <- c(paste(br[, 1], br[, 2]), paste(br[, 2], br[, 1]))
  mu$in_loop <- !paste(mu$from, mu$to) %in% bridge_key
  sp <- split(mu, mu$site)
  out <- do.call(rbind, lapply(sp, function(d) data.frame(
    site = d$site[1], n_changes = nrow(d),
    changes = paste(unique(paste0(d$from_state, ">", d$to_state)), collapse = ", "),
    links = paste(paste(d$from, d$to, sep = "-"), collapse = "; "),
    loop_only = all(d$in_loop),
    stringsAsFactors = FALSE)))
  out <- out[out$n_changes > 1, , drop = FALSE]
  out <- out[order(-out$n_changes, out$site), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.genetic_code <- local({
  b <- c("T", "C", "A", "G")
  codons <- paste0(rep(b, each = 16), rep(rep(b, each = 4), 4), rep(b, 16))
  aa <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
  stats::setNames(aa, codons)
})

# Amino-acid change and synonymous/nonsynonymous for each row of `mu`.
.codon_effect <- function(net, mu, frame, offset) {
  s <- toupper(net$sequences)
  col <- mu$site - offset
  start <- col - ((col - frame) %% 3)
  get_codon <- function(v, st) substr(s[[v]], st, st + 2)
  fc <- mapply(get_codon, mu$from, start)
  tc <- mapply(get_codon, mu$to, start)
  fa <- unname(.genetic_code[fc]); ta <- unname(.genetic_code[tc])
  ok <- start >= frame & !is.na(fa) & !is.na(ta)
  data.frame(codon = ifelse(ok, (start - frame) %/% 3 + 1, NA_integer_),
             aa_change = ifelse(ok, paste0(fa, (start - frame) %/% 3 + 1, ta), NA),
             effect = ifelse(!ok, NA, ifelse(fa == ta, "synonymous", "nonsynonymous")),
             stringsAsFactors = FALSE)
}
