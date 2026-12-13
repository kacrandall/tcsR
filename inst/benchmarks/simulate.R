# Simulate aligned sequences on a coalescent genealogy (Jukes-Cantor-like
# substitutions on a random coalescent tree). Used for benchmarks only.
simulate_alignment <- function(n = 100, L = 1000, theta = 0.01, seed = 1,
                               npop = 3) {
  set.seed(seed)
  tr <- ape::rcoal(n)
  tr$edge.length <- tr$edge.length * theta * L / 2
  bases <- c("A", "C", "G", "T")
  root <- sample(bases, L, replace = TRUE)
  ntip <- ape::Ntip(tr)
  seqs <- vector("list", ntip + tr$Nnode)
  seqs[[ntip + 1]] <- root
  ord <- ape::reorder.phylo(tr, "cladewise")
  for (i in seq_len(nrow(ord$edge))) {
    p <- ord$edge[i, 1]; ch <- ord$edge[i, 2]
    s <- seqs[[p]]
    k <- rpois(1, ord$edge.length[i])
    if (k) {
      at <- sample.int(L, k, replace = TRUE)
      for (a in at) s[a] <- sample(setdiff(bases, s[a]), 1)
    }
    seqs[[ch]] <- s
  }
  x <- vapply(seqs[seq_len(ntip)], paste, "", collapse = "")
  names(x) <- paste0(tr$tip.label, "_pop", sample(LETTERS[seq_len(npop)], ntip, TRUE))
  x
}
