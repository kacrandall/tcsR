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

test_that("nested ANOVA on the cladogram matches lm() and finds the effect", {
  net <- alac_net()
  d <- nest_clades(net)
  expect_equal(d$levels, 3)
  res <- nested_anova(net, "trait", design = d, B = 199)
  expect_s3_class(res, "nested_anova")
  lab <- tcsR:::.clade_labels(d, net$samples$haplotype)
  y <- net$metadata$trait[match(net$samples$sample, net$metadata$sample)]
  df <- data.frame(y = y, h = factor(lab[, 1]), c1 = factor(lab[, 2]),
                   c2 = factor(lab[, 3]))
  ref <- stats::anova(stats::lm(y ~ c2 + c2:c1 + c2:c1:h, df))
  tab <- res$table
  lvl <- tab[is.na(tab$clade) & tab$source != "Error", ]
  expect_equal(lvl$source, c("2-step clades", "1-step clades", "0-step clades"))
  expect_equal(c(lvl$SS, tab$SS[tab$source == "Error"]),
               unname(ref[["Sum Sq"]]), tolerance = 1e-8)
  expect_equal(lvl$statistic, unname(ref[["F value"]][1:3]), tolerance = 1e-8)
  expect_equal(lvl$p_F, unname(ref[["Pr(>F)"]][1:3]), tolerance = 1e-8)
  expect_true(all(lvl$p_perm[1:2] <= 0.01))
  expect_true(lvl$p_perm[3] > 0.05)
  # within-clade rows use the error mean square, as Table 1 of Templeton & Sing
  w22 <- tab[which(tab$clade == "2-2"), ]
  expect_equal(w22$statistic, w22$MS / tab$MS[tab$source == "Error"])
  expect_true(w22$p_perm <= 0.01)
  expect_true(tab$p_perm[which(tab$clade == "2-1")] > 0.05)
  expect_output(print(res), "within 2-2")

  cat_res <- nested_anova(net, "location", design = d, B = 99)
  expect_equal(cat_res$test, "nested exact contingency analysis")
  ct <- cat_res$table
  expect_equal(ct$statistic[ct$source == "1-step clades"],
               sum(ct$statistic[ct$clade %in% c("2-1", "2-2")]))
  expect_null(cat_res$table$SS)
})

test_that("diploid nested ANOVA uses clade genotypes", {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  a <- read_alignment(f)
  set.seed(2)
  ind <- rep(paste0("I", 1:21), each = 2)[sample(42)]
  net <- tcs(a)
  net$samples$sample <- ind[match(net$samples$sequence, rownames(a))]
  dose <- tapply(net$samples$haplotype %in% c("H07", "H08", "H09", "H10", "H11"),
                 net$samples$sample, sum)
  net$metadata <- data.frame(sample = names(dose), bp = 3 * dose + stats::rnorm(21, sd = 0.3))
  res <- nested_anova(net, "bp", ploidy = "diploid", B = 199)
  expect_equal(res$n, 21)
  expect_null(res$table$p_F)
  top <- res$table[res$table$source == "2-step clades", ]
  expect_true(top$p_perm <= 0.01)
  expect_equal(sum(res$table$df[is.na(res$table$clade)]), 11)  # 12 haplotypes - 1
  expect_equal(res$test, "nested permutational analysis of average excesses")
  # eq. 4 of Templeton et al. (1988): S(M) = sum_i p_i a_i^2 within clade M
  y <- net$metadata$bp[match(net$samples$sample, net$metadata$sample)]
  lab <- tcsR:::.clade_labels(nest_clades(net), net$samples$haplotype)
  i <- lab[, 3] == "2-2"
  m <- tapply(y[i], lab[i, 2], mean); p <- table(lab[i, 2]) / sum(i)
  S22 <- sum(p * (m - mean(y[i]))^2)
  expect_equal(res$table$statistic[which(res$table$clade == "2-2")], unname(S22))
  # the top-level split makes the lower levels permute within categories
  expect_equal(res$table$permuted_within[1], "all individuals")
  expect_match(res$table$permuted_within[2], "categories")
  net$samples$sample[1] <- "lonely"
  expect_error(nested_anova(net, "bp", ploidy = "diploid", B = 9), "two sequences")
})

test_that("adjacent-subclade contrasts localise the effect (Templeton et al. 1988 Table 2)", {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  net <- tcs(read_alignment(f))
  set.seed(5)
  h <- net$samples$haplotype
  net$metadata <- data.frame(sample = net$samples$sample,
                             y = stats::rnorm(42) + 4 * (h == "H03"))
  d <- nest_clades(net)
  # clade 1-1 is a star around H02
  adj <- tcsR:::.adjacent_subclades(d, 0, c("H02", "H03", "H05", "H06"), "1-1")
  expect_equal(unname(adj), rbind(c(1L, 2L), c(1L, 3L), c(1L, 4L)))
  r <- nested_anova(net, "y", design = d, B = 199)
  ct <- r$contrasts[r$contrasts$clade == "1-1", ]
  expect_equal(nrow(ct), 3)
  expect_true(ct$p_perm[grepl("H03", ct$contrast)] <= 0.01)
  expect_true(all(ct$p_perm[!grepl("H03", ct$contrast)] > 0.05))
  expect_output(print(r), "Contrasts")
})

test_that("deepBreaks reports are read and mapped to alignment columns", {
  dir <- system.file("extdata", "deepbreaks", package = "tcsR")
  r <- read_deepbreaks(dir)
  expect_s3_class(r, "deepbreaks_result")
  expect_true(all(c("site", "importance") %in% names(r$sites)))
  expect_equal(r$features$group[1], "G1")
  expect_false(is.unsorted(rev(r$features$importance)))
  r2 <- read_deepbreaks(dir, sites = 1000L + seq_len(2000))
  expect_equal(r2$sites$site, r$sites$site + 1000L)
  expect_output(print(r), "collinear")
})

test_that("deepbreaks_test runs end to end when deepBreaks is installed", {
  exe <- getOption("tcsR.deepbreaks", Sys.which("deepBreaks"))
  skip_if(!nzchar(exe), "deepBreaks not installed")
  skip_on_cran()
  net <- alac_net()
  r <- deepbreaks_test(net, "location", cv = 3,
                       out_dir = file.path(tempdir(), "dbtest"))
  expect_s3_class(r, "deepbreaks_result")
  expect_true(all(r$sites$site <= ncol(net$alignment)))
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
