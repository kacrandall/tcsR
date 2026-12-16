test_that("networks recover simulated genealogies at low diversity", {
  skip_if_not_installed("ape")
  for (s in 1:3) {
    sim <- simulate_coalescent(40, 1000, 0.002, seed = s)
    cmp <- compare_to_truth(tcs(sim$sequences), sim)
    expect_equal(cmp$n_networks, 1)
    expect_equal(cmp$excess_steps, 0)
    expect_equal(cmp$loops, 0)
    expect_true(is.na(cmp$split_recall) || cmp$split_recall == 1)
    expect_equal(cmp$distance_match, 1)
  }
})

test_that("TCS GML output is compared by grouping and path lengths", {
  aln <- read_alignment(system.file("extdata", "toy.fasta", package = "tcsR"))
  net <- tcs(aln)
  # write a GML in the style of TCS: labels hold the sequence names
  v <- igraph::V(net$graph)$name
  mem <- split(names(net$assignment), net$assignment)
  lab <- vapply(v, function(x)
    if (is.null(mem[[x]])) "" else paste(mem[[x]], collapse = " "), "")
  el <- igraph::as_edgelist(net$graph, names = FALSE)
  gml <- c("graph [", sprintf('  node [ id %d label "%s" ]', seq_along(v), lab),
           sprintf("  edge [ source %d target %d ]", el[, 1], el[, 2]), "]")
  f <- tempfile(fileext = ".gml"); writeLines(gml, f)
  cmp <- compare_tcs_gml(net, f)
  expect_true(cmp$haplotypes_match)
  expect_equal(cmp$distance_agreement, 1)
  # a different network is detected
  gml2 <- gml[!grepl("edge", gml)][-length(gml[!grepl("edge", gml)])]
  gml2 <- c(gml2, sprintf("  edge [ source %d target %d ]", el[-1, 1], el[-1, 2]),
            sprintf("  edge [ source %d target %d ]", 1, length(v)), "]")
  writeLines(gml2, f)
  expect_lt(compare_tcs_gml(net, f)$distance_agreement, 1)
})

test_that("validation data sets pass", {
  skip_if_not_installed("yaml")
  res <- validate_dataset(system.file("validation", "datasets", package = "tcsR"))
  expect_true(nrow(res) >= 10)
  expect_true(all(res$pass))
})

test_that("simulate_arg gives the expected number of mutations and no breakpoints without recombination", {
  s <- simulate_arg(10, 200, theta = 0.01, seed = 1)
  expect_length(s$sequences, 10)
  expect_equal(unique(nchar(s$sequences)), 200)
  expect_equal(s$recombinations, 0)
  expect_length(s$breakpoints, 0)
  m <- vapply(1:60, function(r) simulate_arg(10, 200, 0.01, seed = r)$true_length, 0)
  expect_lt(abs(mean(m) - 0.01 * 200 * sum(1 / 1:9)), 4 * stats::sd(m) / sqrt(60))
})

test_that("simulate_arg produces recombination and homoplasy when asked", {
  s <- simulate_arg(20, 500, theta = 0.01, rho = 20, seed = 2)
  expect_gt(s$recombinations, 0)
  expect_gt(length(s$breakpoints), 0)
  h <- simulate_arg(20, 500, theta = 0.02, gamma_shape = 0.1, seed = 3)
  expect_gt(length(h$homoplasy_sites), 0)
  tab <- table(h$mutations$site)
  expect_setequal(h$homoplasy_sites, as.integer(names(tab)[tab > 1]))
  net <- tcs(simulate_arg(20, 500, 0.01, seed = 4)$sequences, connect_all = TRUE)
  expect_s3_class(net, "tcs_network")
})
