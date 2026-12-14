sim_recombinant <- function(seed = 4, L = 600) {
  set.seed(seed)
  rs <- function() paste(sample(c("A", "C", "G", "T"), L, TRUE), collapse = "")
  mut <- function(s, k) {
    ch <- strsplit(s, "")[[1]]; i <- sample(L, k)
    ch[i] <- vapply(ch[i], function(b) sample(setdiff(c("A", "C", "G", "T"), b), 1), "")
    paste(ch, collapse = "")
  }
  anc <- rs()
  P1 <- mut(anc, 30); P2 <- mut(anc, 30)
  R <- paste0(substr(P1, 1, 300), substr(P2, 301, L))
  fam <- function(s, n, tag) {
    x <- replicate(n, mut(s, 1)); names(x) <- paste0(tag, seq_len(n)); x
  }
  c(fam(P1, 5, "a"), fam(P2, 5, "b"), fam(R, 4, "r"), fam(mut(anc, 40), 4, "c"))
}

test_that("recombination test finds a simulated recombinant and its breakpoint", {
  seqs <- sim_recombinant()
  net <- tcs(seqs)
  rt <- recombination_test(net)
  expect_s3_class(rt, "recombination_test")
  top <- rt[1, ]
  rec_net <- net$haplotypes$network[match(net$assignment[["r1"]], net$haplotypes$id)]
  expect_equal(top$recombinant, rec_net)
  expect_true(top$significant)
  expect_true(top$break_after <= 300 && top$break_before >= 301)
  expect_lt(top$break_before - top$break_after, 20)
  expect_equal(sum(rt$significant), 1)
  expect_output(print(rt), "Crandall")
})

test_that("recombination test: hypergeometric tail of equation 5.3", {
  # 16 alpha, then 6 beta, then 2 alpha (the example of Crandall & Templeton)
  code <- rbind(r = c(rep(1L, 16), rep(2L, 6), rep(1L, 2)),
                p1 = rep(1L, 24), p2 = rep(2L, 24))
  t <- tcsR:::.recomb_triplet(code, code > 0, 1, 2, 3)
  expect_equal(c(t$alpha, t$beta, t$kappa), c(24 - 6, 6, 16))
  expect_equal(t$p_one, stats::phyper(15, 18, 6, 18, lower.tail = FALSE))
  expect_equal(c(t$break_after, t$break_before), c(16, 17))
})

test_that("a single network gives no evidence for recombination", {
  net <- tcs(read_alignment(system.file("extdata", "toy.fasta", package = "tcsR")))
  rt <- recombination_test(net)
  expect_equal(nrow(rt), 0)
  expect_output(print(rt), "one network")
  expect_error(recombination_test(tcs(read_alignment(
    system.file("extdata", "toy.fasta", package = "tcsR")), connect_all = TRUE)),
    "parsimony limit")
})

test_that("time layers and the temporal network plot", {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  a <- read_alignment(f)
  set.seed(1)
  md <- data.frame(sample = rownames(a),
                   year = sample(c(1990, 2000, 2010), nrow(a), TRUE))
  net <- tcs(input_alignment(f, metadata = md))
  tl <- time_layers(net, "year")
  expect_equal(colnames(tl$table), c("1990", "2000", "2010"))
  expect_equal(sum(tl$table), 42)
  expect_equal(sum(tl$summary$new_haplotypes), 12)
  expect_true(is.na(tl$summary$shared_with_previous[1]))
  tb <- time_layers(net, "year", breaks = c(1980, 1995, 2020))
  expect_equal(ncol(tb$table), 2)
  p <- plot_temporal(net, "year")
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
  p2 <- plot_temporal(net, "year", oldest = "bottom", absent = 0, planes = FALSE)
  expect_s3_class(p2, "ggplot")
  expect_error(plot_temporal(net, "year", layer_labels = "x"), "3 labels")
})
