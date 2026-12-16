test_that("Pitman estimates match brute-force integration", {
  grid_q <- function(j, m, br) {
    q <- seq(1e-9, 0.2, length.out = 2e5)
    l <- tcsR:::.log_L(q, j, m, br)
    w <- exp(l - max(l))
    sum(q * w) / sum(w)
  }
  for (j in c(3, 10)) {
    expect_equal(tcsR:::.pitman_q(j, 1000 - j, 2), grid_q(j, 1000 - j, 2),
                 tolerance = 1e-4)
  }
})

test_that("connection limit grows with sequence length and agrees with haplotypes for short alignments", {
  lims <- vapply(c(100, 500, 2000), function(s) parsimony_limit(s)$limit, 1L)
  expect_true(all(diff(lims) > 0))
  skip_if_not_installed("haplotypes")
  for (s in c(100, 300, 500)) {
    expect_equal(parsimony_limit(s)$limit,
                 length(haplotypes:::steplimit(s)))
  }
})

test_that("long alignments are numerically stable", {
  p <- parsimony_limit(30000)
  expect_true(p$limit > 50)
  expect_false(anyNA(p$probs$probability))
})

test_that("parsimony_limit works for b > 2 and matches TCS 1.21 up to 10 kb", {
  # TCS 1.21 (Utils.calcPars, b = 3) gives these limits; values from
  # inst/validation/tcs121/compare_tcs121.R.
  L <- c(100, 500, 1000, 5000, 10000)
  tcs121 <- c(4, 9, 13, 31, 44)
  expect_equal(vapply(L, function(x) parsimony_limit(x, b = 3)$limit, 0), tcs121)
  expect_equal(vapply(L, function(x) parsimony_limit(x, b = 2)$limit, 0), tcs121)
})
