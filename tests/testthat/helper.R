mutate_at <- function(s, sites, to = "T") {
  ch <- strsplit(s, "")[[1]]
  ch[sites] <- to
  paste(ch, collapse = "")
}
base_seq <- function(n = 200) paste(rep("A", n), collapse = "")
loops <- function(g) igraph::ecount(g) - igraph::vcount(g) + igraph::components(g)$no
