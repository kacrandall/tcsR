#' Simulate sequences with recombination and homoplasy
#'
#' Simulates `n` sequences under the coalescent with recombination
#' (Hudson 1983), with mutations under the Jukes-Cantor model and optional
#' gamma-distributed rate variation among sites. Recombination makes
#' different parts of the sequence follow different genealogies; strong
#' rate variation makes a few sites mutate many times (homoplasy). The true
#' history is returned so networks and tests can be checked against it.
#'
#' Time is in units of 4N generations, as in Hudson's ms: `theta` is the
#' expected number of pairwise differences per site, and `rho` = 4Nr is the
#' population recombination rate for the whole sequence.
#'
#' @param n Number of sequences.
#' @param L Number of sites.
#' @param theta Mutation rate per site.
#' @param rho Recombination rate for the whole sequence (0 for none).
#' @param gamma_shape Shape of the gamma distribution of rates among sites
#'   (mean 1). Small values (0.1-0.5) concentrate mutations on a few sites
#'   and produce homoplasy; `Inf` gives equal rates.
#' @param seed Random seed.
#' @return A list with `sequences`, `mutations` (site, `child` node, `from`,
#'   `to`, `time`), `homoplasy_sites` (sites that mutated more than once),
#'   `breakpoints` (first site of each new marginal genealogy),
#'   `recombinations` (number of recombination events in the history),
#'   `true_length` (number of mutations) and `rates` (per site).
#' @references Hudson RR (1983) Properties of a neutral allele model with
#'   intragenic recombination. Theor Popul Biol 23:183-201.
#' @export
simulate_arg <- function(n = 30, L = 1000, theta = 0.01, rho = 0,
                         gamma_shape = Inf, seed = 1) {
  set.seed(seed)
  rates <- if (is.finite(gamma_shape)) stats::rgamma(L, gamma_shape, gamma_shape) else rep(1, L)
  # lineages: per-site node id (0 = no ancestral material) and sample count
  lin_node <- lapply(seq_len(n), function(i) rep(i, L))
  lin_cnt <- lapply(seq_len(n), function(i) rep(1L, L))
  node_time <- rep(0, n)
  edges <- list()
  t <- 0
  n_rec <- 0L
  span <- function(v) { w <- which(v > 0); if (length(w)) max(w) - min(w) else 0 }
  while (length(lin_node) > 1) {
    k <- length(lin_node)
    spans <- vapply(lin_node, span, 0)
    r_rec <- rho / 2 * sum(spans) / max(L - 1, 1)
    r_coal <- k * (k - 1) / 2
    t <- t + stats::rexp(1, r_coal + r_rec)
    if (stats::runif(1) < r_rec / (r_coal + r_rec)) {
      i <- sample.int(k, 1, prob = spans)
      w <- which(lin_node[[i]] > 0)
      bp <- if (max(w) - min(w) == 1) max(w) else sample((min(w) + 1):max(w), 1)
      left <- seq_len(L) < bp
      a_node <- ifelse(left, lin_node[[i]], 0L); a_cnt <- ifelse(left, lin_cnt[[i]], 0L)
      b_node <- ifelse(!left, lin_node[[i]], 0L); b_cnt <- ifelse(!left, lin_cnt[[i]], 0L)
      lin_node[[i]] <- a_node; lin_cnt[[i]] <- a_cnt
      lin_node[[k + 1]] <- b_node; lin_cnt[[k + 1]] <- b_cnt
      n_rec <- n_rec + 1L
      keep <- vapply(lin_node, function(v) any(v > 0), TRUE)
      lin_node <- lin_node[keep]; lin_cnt <- lin_cnt[keep]
    } else {
      ij <- sample.int(k, 2)
      new <- length(node_time) + 1L
      node_time[new] <- t
      for (j in ij) {
        v <- lin_node[[j]]
        s <- which(v > 0)
        if (length(s)) {
          # record one edge per maximal run of consecutive sites
          brk <- c(TRUE, diff(s) != 1 | diff(v[s]) != 0)
          grp <- cumsum(brk)
          for (gi in unique(grp)) {
            ss <- s[grp == gi]
            edges[[length(edges) + 1L]] <- c(new, v[ss[1]], min(ss), max(ss))
          }
        }
      }
      a <- ij[1]; b <- ij[2]
      cnt <- lin_cnt[[a]] + lin_cnt[[b]]
      node <- ifelse(lin_node[[a]] > 0 | lin_node[[b]] > 0, new, 0L)
      done <- cnt == n
      node[done] <- 0L; cnt[done] <- 0L
      lin_node[[a]] <- node; lin_cnt[[a]] <- cnt
      lin_node <- lin_node[-b]; lin_cnt <- lin_cnt[-b]
      keep <- vapply(lin_node, function(v) any(v > 0), TRUE)
      lin_node <- lin_node[keep]; lin_cnt <- lin_cnt[keep]
      if (!length(lin_node)) break
    }
  }
  E <- do.call(rbind, edges)
  colnames(E) <- c("parent", "child", "left", "right")
  # mutations and sequences, site by site
  bases <- c("A", "C", "G", "T")
  seqs <- matrix("", n, L)
  muts <- list()
  topo <- character(L)
  splits <- list()
  for (s in seq_len(L)) {
    n_mu_before <- length(muts)
    e <- E[E[, "left"] <= s & E[, "right"] >= s, , drop = FALSE]
    e <- e[order(-node_time[e[, "parent"]]), , drop = FALSE]
    state <- integer(length(node_time))
    root <- setdiff(e[, "parent"], e[, "child"])
    state[root] <- sample.int(4, 1)
    topo[s] <- paste(e[order(e[, "child"]), "parent"], collapse = ".")
    for (r in seq_len(nrow(e))) {
      p <- e[r, "parent"]; ch <- e[r, "child"]
      len <- node_time[p] - node_time[ch]
      m <- stats::rpois(1, theta / 2 * rates[s] * len)
      st <- state[p]
      if (m) for (q in seq_len(m)) {
        new_st <- sample(setdiff(1:4, st), 1)
        muts[[length(muts) + 1L]] <- data.frame(site = s, child = ch,
                                                from = bases[st], to = bases[new_st],
                                                time = node_time[ch] + stats::runif(1) * len)
        st <- new_st
      }
      state[ch] <- st
    }
    seqs[, s] <- bases[state[seq_len(n)]]
    # samples below each mutated branch at this site (the true splits)
    hit <- if (length(muts) > n_mu_before) unique(vapply(
      muts[seq.int(n_mu_before + 1L, length(muts))], function(m) as.numeric(m$child), 0)) else numeric(0)
    for (ch in hit) {
      below <- ch; frontier <- ch
      while (length(frontier)) {
        frontier <- e[e[, "parent"] %in% frontier, "child"]
        below <- c(below, frontier)
      }
      splits[[length(splits) + 1L]] <- sort(below[below <= n])
    }
  }
  mu <- if (length(muts)) do.call(rbind, muts) else
    data.frame(site = integer(0), child = integer(0), from = character(0),
               to = character(0), time = numeric(0))
  x <- apply(seqs, 1, paste, collapse = "")
  names(x) <- paste0("s", seq_len(n))
  tab <- table(mu$site)
  list(sequences = x, mutations = mu,
       homoplasy_sites = as.integer(names(tab)[tab > 1]),
       breakpoints = which(topo[-1] != topo[-L]) + 1L,
       recombinations = n_rec, true_length = nrow(mu), rates = rates,
       splits = lapply(unique(lapply(splits, function(v) paste0("s", v))), identity))
}
