# Compare tcsR with pegas::haploNet and haplotypes::parsimnet on simulated
# alignments. Run from the package root: Rscript inst/benchmarks/benchmark.R
suppressPackageStartupMessages({
  library(tcsR); library(ape); library(pegas); library(haplotypes)
})
source("inst/benchmarks/simulate.R")
tm <- function(expr) {
  t <- system.time(r <- try(expr, silent = TRUE))[["elapsed"]]
  if (inherits(r, "try-error")) NA else t
}
grid <- data.frame(n = c(100, 500, 1000, 2000, 500, 1000), L = c(1000, 1000, 1500, 1500, 1000, 1000),
                   theta = c(0.005, 0.005, 0.004, 0.004, 0.05, 0.05))
res <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  x <- simulate_alignment(g$n, g$L, g$theta, seed = i)
  m <- do.call(rbind, strsplit(tolower(x), "")); rownames(m) <- names(x)
  dna <- as.DNAbin(m)
  t_tcsR <- tm(net <- tcs(x))
  t_pegas <- tm({ h <- pegas::haplotype(dna); pegas::haploNet(h, getProb = TRUE) })
  t_hap <- tm(haplotypes::parsimnet(as.dna(do.call(rbind, strsplit(x, "")))))
  res[[i]] <- data.frame(g, haplotypes = nrow(net$haplotypes),
                         limit = net$limit,
                         intermediates = sum(igraph::V(net$graph)$type == "intermediate"),
                         tcsR_s = t_tcsR, pegas_haploNet_s = t_pegas,
                         haplotypes_parsimnet_s = t_hap)
  print(res[[i]])
}
res <- do.call(rbind, res)
dir.create("inst/benchmarks/results", showWarnings = FALSE)
write.csv(res, "inst/benchmarks/results/benchmark.csv", row.names = FALSE)
