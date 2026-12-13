alac <- function() {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  a <- read_alignment(f)
  input_alignment(f, metadata = data.frame(sample = rownames(a),
                                           location = sub("^[^_]*_", "", rownames(a)),
                                           size = seq_len(nrow(a))))
}
complete_dna <- function(a) {
  code <- tcsR:::.encode(a, gaps = "fifth")
  keep <- colSums(code == 0L | code == 16L) == 0
  ape::as.DNAbin(tolower(a[, keep]))
}

test_that("diversity statistics match pegas", {
  skip_if_not_installed("pegas")
  x <- alac()
  st <- diversity_stats(x)
  dna <- complete_dna(x$alignment)
  expect_equal(st$pi, pegas::nuc.div(dna) * st$sites, tolerance = 1e-8)
  expect_equal(st$theta_W, pegas::theta.s(dna), tolerance = 1e-8)
  expect_equal(st$Hd, pegas::hap.div(dna), tolerance = 1e-8)
  expect_equal(st$tajima_D, pegas::tajima.test(dna)$D, tolerance = 1e-8)
  expect_equal(st$R2, pegas::R2.test(dna, B = 1, plot = FALSE, quiet = TRUE)$R2,
               tolerance = 1e-8)
  odd <- input_alignment(x$alignment[1:41, ])
  expect_equal(diversity_stats(odd)$tajima_p,
               pegas::tajima.test(complete_dna(odd$alignment))$Pval.beta,
               tolerance = 1e-8)
})

test_that("Fu's Fs matches the Ewens formula with exact Stirling numbers", {
  st1 <- function(n) {
    S <- matrix(0, n + 1, n + 1); S[1, 1] <- 1
    for (m in 1:n) for (j in 1:m) S[m + 1, j + 1] <- S[m, j] + (m - 1) * S[m, j + 1]
    S[n + 1, -1]
  }
  for (k in c(2, 5)) {
    n <- 12; th <- 3.1
    p <- st1(n) * th^(1:n) / prod(th + 0:(n - 1))
    sp <- sum(p[k:n])
    expect_equal(tcsR:::.fu_fs(n, k, th), log(sp / (1 - sp)), tolerance = 1e-10)
  }
})

test_that("grouped stats, private haplotypes and frequency-weighted input", {
  x <- alac()
  st <- diversity_stats(x, by = "location")
  expect_equal(nrow(st), 7)
  expect_true(all(st$private_h[-1] <= st$h[-1]))
  calls <- read_calls(system.file("extdata", "calls", "cliquesnv.fasta",
                                  package = "tcsR"), "cliquesnv")
  ng <- diversity_stats(input_calls(calls))
  expect_true(is.na(ng$theta_W))
  expect_equal(ng$Hd, 1 - sum(c(0.6, 0.3, 0.1)^2))
  expect_equal(ng$shannon, -sum(c(0.6, 0.3, 0.1) * log(c(0.6, 0.3, 0.1))))
})

test_that("AMOVA matches pegas; F_ST, Snn and mismatch run", {
  skip_if_not_installed("pegas")
  x <- alac()
  am <- amova_test(x, "location", B = 19)
  dna <- complete_dna(x$alignment)
  pop <- factor(x$metadata$location)
  dd <- ape::dist.dna(dna, "N")
  r <- pegas::amova(dd ~ pop, nperm = 0, is.squared = TRUE)
  expect_equal(am$table$sigma2[1:2], unname(r$varcomp), tolerance = 1e-8)
  pf <- pairwise_fst(x, "location", B = 19)
  expect_equal(nrow(pf), 15)
  expect_true(all(pf$fst <= 1))
  expect_true(snn_test(x, "location", B = 19)$snn > 0.5)
  mm <- mismatch_distribution(x, by = "location")
  expect_equal(sum(mm$observed[mm$location == "Yaldad"]), 1)
  expect_s3_class(plot(mm), "ggplot")
})

test_that("exact HWE test matches enumeration; HWE needs two sequences per individual", {
  # enumerate genotype configurations for n = 10, 6 copies of the rare allele
  n <- 10; rare <- 6
  hets <- seq(rare %% 2, rare, by = 2)
  lp <- vapply(hets, function(h) {
    homr <- (rare - h) / 2; homc <- n - h - homr
    lfactorial(n) - lfactorial(h) - lfactorial(homr) - lfactorial(homc) +
      h * log(2) + lfactorial(rare) + lfactorial(2 * n - rare) - lfactorial(2 * n)
  }, 0)
  pr <- exp(lp) / sum(exp(lp))
  for (h in hets) {
    homr <- (rare - h) / 2
    expect_equal(tcsR:::.hwe_exact(h, n - h - homr, homr),
                 sum(pr[pr <= pr[hets == h] * (1 + 1e-7)]), tolerance = 1e-10)
  }
  b <- paste(rep("A", 20), collapse = "")
  mut <- function(s, i) { substr(s, i, i) <- "T"; s }
  seqs <- c(i1a = b, i1b = b, i2a = mut(b, 3), i2b = mut(b, 3),
            i3a = b, i3b = mut(b, 3), i4a = b, i4b = b)
  inp <- input_alignment(seqs, sample_from = "^(i[0-9])")
  hw <- hwe_test(inp, individual = "sample", B = 199)
  expect_equal(nrow(hw$sites), 1)
  expect_equal(hw$sites$het, 1)
  expect_error(hwe_test(input_alignment(seqs[-1], sample_from = "^(i[0-9])")),
               "exactly two")
})

test_that("plot colours by a metadata column (categorical and numeric)", {
  x <- alac()
  net <- tcs(x)
  expect_s3_class(plot(net, color_by = "location"), "ggplot")
  expect_s3_class(plot(net, color_by = "size"), "ggplot")
  expect_s3_class(plot(net, color_by = "location", interactive = TRUE), "visNetwork")
  expect_error(plot(net, color_by = "nope"), "not a metadata column")
  expect_equal(sum(group_table(net, "location")), 42)
})
