# Compare a tcsR network (rds from run_tcsr.R) with a fastHaN network (json).
# usage: Rscript compare.R tcsr.rds fasthan.json out.csv [dataset label]
suppressPackageStartupMessages({library(igraph); library(jsonlite)})
a <- commandArgs(TRUE)
tr <- readRDS(a[1]); fj <- fromJSON(a[2]); out <- a[3]
label <- if (length(a) > 3) a[4] else basename(a[1])
set.seed(1)

## fastHaN graph
nodes <- fj$nodes; edges <- fj$edges
is_int <- grepl("^IN[0-9]+$", nodes$title1)
gf <- graph_from_data_frame(
  data.frame(from = as.character(edges$source), to = as.character(edges$target),
             weight = edges$change),
  directed = FALSE,
  vertices = data.frame(name = as.character(nodes$id),
                        type = ifelse(is_int, "intermediate", "sampled")))
f_members <- strsplit(nodes$title2[!is_int], ";", fixed = TRUE)
f_hap <- rep(as.character(nodes$id[!is_int]), lengths(f_members))
names(f_hap) <- unlist(f_members)

## tcsR graph (every edge is one mutational step)
gt <- tr$graph
E(gt)$weight <- 1
t_hap <- tr$assignment

summ <- function(g, nhap) {
  comp <- components(g)
  samp <- V(g)$type == "sampled"
  data.frame(haplotypes = nhap, intermediates = sum(!samp),
             implied_intermediates = sum(!samp) + sum(E(g)$weight - 1),
             edges = ecount(g), total_steps = sum(E(g)$weight),
             networks = length(unique(comp$membership[samp])),
             cycles = ecount(g) - vcount(g) + comp$no)
}
st <- summ(gt, nrow(tr$haplotypes)); sf <- summ(gf, sum(!is_int))

## haplotype partitions of the same sequences
ids <- intersect(names(t_hap), names(f_hap))
tp <- t_hap[ids]; fp <- f_hap[ids]
ari <- function(x, y) {
  tab <- table(x, y); ch <- function(n) n * (n - 1) / 2
  s <- sum(ch(tab)); sa <- sum(ch(rowSums(tab))); sb <- sum(ch(colSums(tab)))
  e <- sa * sb / ch(length(x)); (s - e) / ((sa + sb) / 2 - e)
}
key <- function(p) vapply(split(names(p), p), function(v) paste(sort(v), collapse = ","), "")
kt <- key(tp); kf <- key(fp)
shared <- intersect(kt, kf)
same_haps <- length(shared)

## shortest-path distances between haplotypes that are identical in both
tv <- names(kt)[match(shared, kt)]; fv <- names(kf)[match(shared, kf)]
if (length(tv) > 2000) { i <- sort(sample(length(tv), 2000)); tv <- tv[i]; fv <- fv[i] }
dt <- distances(gt, v = tv, to = tv); df <- distances(gf, v = fv, to = fv)
up <- upper.tri(dt)
conn_t <- is.finite(dt[up]); conn_f <- is.finite(df[up])
both <- conn_t & conn_f
res <- data.frame(
  dataset = label, sequences = length(ids),
  tcsR_haplotypes = st$haplotypes, fastHaN_haplotypes = sf$haplotypes,
  identical_haplotypes = same_haps, partition_ARI = round(ari(tp, fp), 4),
  tcsR_intermediates = st$intermediates, fastHaN_intermediates = sf$intermediates,
  tcsR_implied_intermediates = st$implied_intermediates,
  fastHaN_implied_intermediates = sf$implied_intermediates,
  tcsR_edges = st$edges, fastHaN_edges = sf$edges,
  tcsR_steps = st$total_steps, fastHaN_steps = sf$total_steps,
  tcsR_networks = st$networks, fastHaN_networks = sf$networks,
  tcsR_cycles = st$cycles, fastHaN_cycles = sf$cycles,
  pairs_compared = sum(up),
  same_connectivity = round(mean(conn_t == conn_f), 4),
  same_path_length = round(mean(dt[up][both] == df[up][both]), 4),
  mean_abs_path_diff = round(mean(abs(dt[up][both] - df[up][both])), 3))
print(t(res))
write.csv(res, out, row.names = FALSE)
