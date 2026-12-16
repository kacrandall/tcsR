test_that("the connection limit can follow TCS 1.21 (b = 3) without failing", {
  # Equation 6 of Templeton et al. (1992) stops being a probability above
  # q = 0.634 when b * r = 3, which used to make .pitman_q() return NaN.
  expect_true(is.finite(parsimony_limit(500, b = 3)$limit))
  expect_equal(parsimony_limit(500, b = 3)$limit, parsimony_limit(500, b = 2)$limit)
  f <- system.file("extdata", "toy.fasta", package = "tcsR")
  expect_equal(tcs(f, b = 3)$settings$b, 3)
})

test_that("equation 5.3 of Crandall and Templeton (1999) uses the inclusive tail", {
  # the chapter's worked example (alpha = 18, beta = 6, kappa = 16) reports
  # 0.0008, which is the strict tail P(K >= 17); the inclusive tail is 0.0179
  expect_equal(stats::phyper(15, 18, 6, 18, lower.tail = FALSE), 0.01786086, tolerance = 1e-6)
  expect_equal(stats::phyper(16, 18, 6, 18, lower.tail = FALSE), 0.0008098309, tolerance = 1e-6)
})

test_that("compare_to_truth scores link precision as well as recall", {
  sim <- simulate_arg(20, 600, 0.01, seed = 7)
  cmp <- compare_to_truth(tcs(sim$sequences, connect_all = TRUE), sim)
  expect_true(all(c("split_precision", "beyond_limit_links", "beyond_limit_true")
                  %in% names(cmp)))
  expect_true(cmp$beyond_limit_true <= cmp$beyond_limit_links)
  expect_true(is.na(cmp$split_precision) ||
                (cmp$split_precision >= 0 && cmp$split_precision <= 1))
})

test_that("simulated reads recover the haplotypes they were drawn from", {
  sim <- simulate_coalescent(6, 400, 0.02, seed = 3)
  r <- simulate_reads(sim, coverage = 40, read_length = 120, seed = 1)
  expect_true(file.exists(r$fastq1))
  expect_equal(length(readLines(r$fastq1)) / 4, r$n_reads)
  expect_equal(sum(r$frequencies), 1)
  perfect <- score_calls(r$haplotypes, r, r$frequencies)
  expect_equal(perfect$recall, 1)
  expect_equal(perfect$precision, 1)
  expect_equal(perfect$frequency_error, 0)
  half <- score_calls(r$haplotypes[1:2], r)
  expect_lt(half$recall, 1)
  expect_equal(half$spurious, 0)
})

test_that("Phi_ST matches pegas once the squared-distance convention is reconciled", {
  skip_if_not_installed("pegas")
  skip_if_not_installed("ape")
  sim <- simulate_coalescent(20, 400, 0.01, seed = 401)
  g <- rep(c("A", "B"), 10)
  md <- data.frame(sample = names(sim$sequences), pop = g)
  net <- tcs(sim$sequences, metadata = md)
  am <- amova_test(net, "pop", B = 0)
  m <- do.call(rbind, strsplit(sim$sequences, ""))
  D <- as.matrix(ape::dist.dna(ape::as.DNAbin(m), model = "N"))
  # pegas squares the distances it is given; Excoffier et al. (1992) enter the
  # number of differences directly as the squared distance, as tcsR does
  dd <- stats::as.dist(sqrt(D))
  pop <- factor(g)
  sig <- as.numeric(pegas::amova(dd ~ pop, nperm = 0)$varcomp)
  expect_equal(am$phi_st, sig[1] / sum(sig), tolerance = 1e-10)
})
