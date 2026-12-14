test_that("identical sequences collapse and missing data merge into one haplotype", {
  b <- base_seq(60)
  x <- c(a = b, b = b, c = mutate_at(b, 1), d = mutate_at(b, 60, "N"))
  net <- tcs(x)
  expect_equal(nrow(net$haplotypes), 2)
  expect_equal(sort(net$haplotypes$frequency), c(1, 3))
  expect_equal(unname(net$assignment[c("a", "b", "d")]), rep("H1", 3))
})

test_that("a missing common ancestor is inferred once and shared (star, not triangle)", {
  b <- base_seq()
  x <- c(t1 = mutate_at(b, 1:2), t2 = mutate_at(b, 3:4), t3 = mutate_at(b, 5:6))
  net <- tcs(x)
  g <- net$graph
  expect_equal(loops(g), 0)
  expect_equal(sum(igraph::V(g)$type == "intermediate"), 4)
  hub <- which(net$sequences == b)
  expect_length(hub, 1)
  expect_equal(igraph::degree(g)[[names(net$sequences)[hub]]], 3)
})

test_that("alternative one-step connections form a loop", {
  b <- base_seq(60)
  x <- c(a = b, b = mutate_at(b, 1), c = mutate_at(b, 2), d = mutate_at(b, 1:2))
  net <- tcs(x)
  expect_equal(loops(net$graph), 1)
  expect_equal(igraph::ecount(net$graph), 4)
})

test_that("networks beyond the limit stay separate unless connect_all", {
  b <- base_seq(100)
  far <- mutate_at(b, 1:30)
  x <- c(a = b, b = mutate_at(b, 50), c = far, d = mutate_at(far, 60))
  net <- tcs(x)
  expect_equal(length(unique(net$haplotypes$network)), 2)
  expect_equal(igraph::components(net$graph)$no, 2)

  net2 <- tcs(x, connect_all = TRUE)
  expect_equal(igraph::components(net2$graph)$no, 1)
  expect_true(any(igraph::E(net2$graph)$beyond_limit))
  # the long joining path is a chain of 30 unit steps between the groups
  expect_equal(sum(igraph::E(net2$graph)$beyond_limit), 30)
})

test_that("gaps can be missing data or a fifth state", {
  b <- base_seq(60)
  x <- c(a = b, b = sub("^A", "-", b))
  expect_equal(nrow(tcs(x)$haplotypes), 1)
  expect_equal(nrow(tcs(x, gaps = "fifth")$haplotypes), 2)
})

test_that("population table and export work", {
  f <- system.file("extdata", "toy.fasta", package = "tcsR")
  aln <- read_alignment(f)
  net <- tcs(f, pop = sub(".*_", "", rownames(aln)))
  expect_equal(sum(net$pop_table), nrow(aln))
  expect_equal(sum(outgroup_weights(net)), 1)
  tmp <- tempfile()
  out <- export_network(net, tmp, "csv")
  expect_true(all(file.exists(out)))
  export_network(net, paste0(tmp, ".gml"))
  expect_true(file.exists(paste0(tmp, ".gml")))
})

test_that("plots build", {
  f <- system.file("extdata", "toy.fasta", package = "tcsR")
  aln <- read_alignment(f)
  net <- tcs(f, pop = sub(".*_", "", rownames(aln)))
  expect_s3_class(plot(net), "ggplot")
  expect_s3_class(plot(net, interactive = TRUE), "visNetwork")
})

test_that("scale bar and step labels", {
  b <- base_seq()
  x <- c(t1 = mutate_at(b, 1:2), t2 = mutate_at(b, 3:4), t3 = mutate_at(b, 5:6))
  net <- tcs(x)
  ch <- tcsR:::.step_chains(net$graph)
  expect_equal(nrow(ch), 3)            # hub to each tip, 2 steps each
  expect_equal(ch$steps, c(2L, 2L, 2L))
  expect_s3_class(plot(net, scale_bar = TRUE, step_labels = TRUE), "ggplot")
  expect_s3_class(plot(net, scale_bar = TRUE, scale_steps = 3), "ggplot")
})

test_that("edge mutations give one change per link and drive the plots", {
  net <- tcs(read_alignment(system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")))
  m <- edge_mutations(net)
  expect_equal(nrow(m), igraph::ecount(net$graph))   # one step per link
  i <- 1
  s1 <- strsplit(net$sequences[[m$from[i]]], "")[[1]]
  s2 <- strsplit(net$sequences[[m$to[i]]], "")[[1]]
  expect_equal(c(s1[m$site[i]], s2[m$site[i]]), c(m$from_state[i], m$to_state[i]))
  expect_true(all(m$type %in% c("transition", "transversion", "indel")))
  expect_equal(edge_mutations(net, offset = 100)$site, m$site + 100)
  hs <- homoplasy_sites(net)
  expect_equal(hs$site, 282)
  expect_equal(hs$n_changes, 2)
  p <- plot(net, mutations = TRUE, edge_colour = "type", highlight_sites = 282)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
  w <- plot(net, interactive = TRUE, highlight_sites = 282)
  expect_true(all(grepl("^<b>", w$x$edges$title)))
  expect_equal(sum(w$x$edges$color == "#E4003A"), 2)
  expect_error(plot(net, edge_colour = "effect"), "frame")
})

test_that("codon effects use the standard genetic code", {
  seqs <- c(a = "ATGAAACCC", b = "ATGAAGCCC", c = "ATGAGACCC")
  net <- tcs(seqs)
  m <- edge_mutations(net, frame = 1)
  eff <- stats::setNames(m$effect, m$label)
  expect_equal(unname(eff["A6G"]), "synonymous")      # AAA -> AAG, K -> K
  expect_equal(unname(eff["A5G"]), "nonsynonymous")   # AAA -> AGA, K -> R
  expect_equal(unname(m$aa_change[m$label == "A5G"]), "K2R")
})

test_that("homoplasy_sites marks sites whose changes all lie in loops", {
  s <- simulate_arg(30, 800, 0.01, gamma_shape = 0.1, seed = 5007)
  hs <- homoplasy_sites(tcs(s$sequences, connect_all = TRUE))
  expect_true("loop_only" %in% names(hs))
  expect_equal(hs$site[!hs$loop_only], 291)
  expect_true(all(hs$site[!hs$loop_only] %in% s$homoplasy_sites))
})

test_that("whole-genome-length alignments work (keys over 10,000 bytes)", {
  set.seed(3)
  L <- 30000
  base <- sample(c("A", "C", "G", "T"), L, TRUE)
  mk <- function(sites) { s <- base; s[sites] <- ifelse(s[sites] == "A", "C", "A"); paste(s, collapse = "") }
  x <- c(a = mk(integer(0)), b = mk(5), c = mk(c(5, 20000, 29000)),
         d = mk(c(5, 20000, 29000, 100)), e = mk(c(5, 20000, 29000, 100)))
  substr(x["e"], 10, 50) <- strrep("N", 41)
  net <- tcs(x)
  expect_equal(nrow(net$haplotypes), 4)
  expect_equal(unname(net$assignment[["e"]]), unname(net$assignment[["d"]]))
  expect_equal(sum(igraph::V(net$graph)$type == "intermediate"), 1)
  expect_true(all(nchar(net$sequences) == L))
  expect_equal(unname(net$sequences[net$assignment[["a"]]]), unname(x["a"]))
})
