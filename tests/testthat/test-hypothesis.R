alac_net <- function(seed = 3, effect = 3) {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  a <- read_alignment(f)
  loc <- sub("^[^_]*_", "", rownames(a))
  set.seed(seed)
  md <- data.frame(sample = rownames(a), location = loc,
                   trait = stats::rnorm(nrow(a)) + effect * (loc == "Yaldad"))
  tcs(input_alignment(f, metadata = md))
}

test_that("tree scan finds the branch carrying a simulated effect", {
  net <- alac_net()
  ts <- tree_scan(net, "trait", B = 499)
  expect_s3_class(ts, "tree_scan")
  top <- ts$branches[which.max(ts$branches$pvk), ]
  sides <- list(sort(strsplit(top$side_A, ",")[[1]]),
                sort(strsplit(top$side_B, ",")[[1]]))
  expect_true(any(vapply(sides, identical, TRUE,
                         c("H07", "H08", "H09", "H10", "H11"))))
  expect_true(top$p_adjusted <= 0.05)
  expect_true(top$peak)
  expect_true(all(ts$branches$p_adjusted >= ts$branches$p_raw - 1e-12))
  ts2 <- tree_scan(net, "trait", B = 199, rounds = 2)
  expect_true(length(ts2$round2) >= 1)
  # categorical phenotype
  tl <- tree_scan(net, "location", B = 199)
  expect_true(any(tl$branches$p_adjusted <= 0.05))
})

test_that("tree scan handles diploid individuals", {
  net <- alac_net()
  md <- net$metadata
  md$individual <- rep(seq_len(21), each = 2)
  md$trait <- rep(stats::rnorm(21), each = 2)
  net$metadata <- md
  ts <- tree_scan(net, "trait", individual = "individual", B = 99)
  expect_equal(ts$ploidy, 2)
  expect_equal(ts$n_individuals, 21)
})

test_that("step-down minP adjustment is monotone and >= raw p", {
  set.seed(1)
  perm <- matrix(stats::rnorm(2000), 200, 10)
  obs <- c(3, 2.5, 0.1, -1, 0, 1, 2, 0.5, 1.5, -0.5)
  adj <- tcsR:::.stepdown_minp(obs, perm)
  raw <- (colSums(perm >= rep(obs, each = 200)) + 1) / 201
  expect_true(all(adj >= raw - 1e-12))
  o <- order(raw)
  expect_true(all(diff(adj[o]) >= -1e-12))
})

test_that("nested clade design nests a star into tip clades and then one clade", {
  b <- paste(rep("A", 200), collapse = "")
  mut <- function(s, i) { for (k in i) substr(s, k, k) <- "T"; s }
  net <- tcs(c(t1 = mut(b, 1:2), t2 = mut(b, 3:4), t3 = mut(b, 5:6)))
  d <- nest_clades(net)
  top <- d$clades[d$clades$level == d$levels, ]
  expect_equal(nrow(top), 1)
  expect_setequal(top$members[[1]], c("H1", "H2", "H3"))
  l1 <- d$clades[d$clades$level == 1 & lengths(d$clades$members) > 0, ]
  expect_equal(nrow(l1), 3)
})

test_that("nested clade analysis on A. alacalufi", {
  net <- alac_net()
  d <- nest_clades(net)
  expect_equal(d$levels, 3)
  res <- nca_test(net, "location", design = d, B = 199)
  expect_true(nrow(res) >= 3)
  expect_true(res$p_value[res$clade == "3-1"] <= 0.05)
  rq <- nca_test(net, "trait", design = d, B = 199)
  expect_equal(attr(rq, "test"), "ANOVA F (permutation)")
})

test_that("omeClust output is parsed and NMI behaves", {
  cl <- read_omeclust(system.file("extdata", "omeclust", "clusters_HIV_LA.txt",
                                  package = "tcsR"))
  expect_equal(sum(cl$n), 132)
  expect_equal(sum(lengths(cl$members)), 132)
  expect_equal(tcsR:::.nmi(c(1, 1, 2, 2), c("a", "a", "b", "b")), 1)
  expect_equal(tcsR:::.nmi(c(1, 2, 1, 2), c("a", "a", "b", "b")), 0)
})

test_that("omeClust end to end (if installed)", {
  exe <- getOption("tcsR.omeclust", Sys.which("omeClust"))
  skip_if(!nzchar(exe), "omeClust not installed")
  hiv <- system.file("extdata", "HIV_LA_env.fasta", package = "tcsR")
  h <- read_alignment(hiv)
  net <- tcs(input_alignment(hiv, metadata = data.frame(
    sample = rownames(h), group = sub(".*_", "", rownames(h)))))
  r <- omeclust_test(net, by = "group", B = 99)
  expect_true(r$tests$nmi > 0.5)
  expect_true(r$tests$p_value <= 0.05)
  expect_s3_class(plot(r$net, color_by = "omeclust", labels = FALSE), "ggplot")
})
