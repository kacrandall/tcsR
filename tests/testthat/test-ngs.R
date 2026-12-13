xf <- function(...) system.file("extdata", "calls", ..., package = "tcsR")

test_that("CliqueSNV, PredictHaplo and ShoRAH outputs are parsed", {
  c1 <- read_calls(xf("cliquesnv.fasta"), "cliquesnv", sample = "s1")
  expect_s3_class(c1, "ngs_haplotypes")
  expect_equal(c1$frequency, c(0.6, 0.3, 0.1))
  expect_equal(unique(nchar(c1$sequence)), 40)

  c2 <- read_calls(xf("ph_1_40.fas"), "predicthaplo", sample = "s2")
  expect_equal(c2$frequency, c(0.75, 0.25))
  expect_equal(c2$start, c(1L, 1L))
  expect_equal(c2$end, c(40L, 40L))
  expect_false(any(grepl(";", c2$sequence)))

  c3 <- read_calls(xf("w-ref-1-40.reads-support.fas"), "shorah", sample = "s3")
  expect_equal(nrow(c3), 2)          # posterior 0.4 dropped
  expect_equal(c3$frequency, c(0.75, 0.25))
})

test_that("generic FASTA with percentages reads the flu ground truth", {
  tr <- read_calls(xf("flu_truth.fasta"), "fasta", sample = "flu")
  expect_equal(nrow(tr), 10)
  expect_equal(tr$frequency[1:2] / tr$frequency[2], c(2, 1), tolerance = 1e-6)
})

test_that("calls from several samples become a weighted, population-labelled network", {
  c1 <- read_calls(xf("cliquesnv.fasta"), "cliquesnv", sample = "s1")
  c2 <- read_calls(xf("ph_1_40.fas"), "predicthaplo", sample = "s2")
  inp <- combine_calls(c1, c2)
  expect_equal(sum(inp$weights), 2)
  net <- tcs(inp$sequences, weights = inp$weights, pop = inp$pop)
  # s1 hap 0 and s2 hap 0 are the same sequence -> 4 haplotypes
  expect_equal(nrow(net$haplotypes), 4)
  expect_equal(sum(net$haplotypes$frequency), 2)
  shared <- net$pop_table[rowSums(net$pop_table > 0) == 2, , drop = FALSE]
  expect_equal(nrow(shared), 1)
  expect_equal(unname(shared[1, ]), c(0.6, 0.75))
})

test_that("weights must be valid", {
  b <- paste(rep("A", 30), collapse = "")
  expect_error(tcs(c(a = b, b = b), weights = c(1, -1)), "non-negative")
})

test_that("pileup strings are counted correctly", {
  bases <- c("..,,A", "^]..+2AG.-1C,$", "*Tt#")
  m <- tcsR:::.pileup_counts(bases, c("C", "G", "A"))
  expect_equal(unname(m[1, ]), c(1L, 4L, 0L, 0L))
  expect_equal(unname(m[2, ]), c(0L, 0L, 4L, 0L))
  expect_equal(unname(m[3, ]), c(0L, 0L, 0L, 2L))
})

test_that("diversity from a pileup file and caller recommendation", {
  pu <- tempfile()
  writeLines(c(
    paste("r", 1, "A", 40, strrep(".", 40), strrep("I", 40), sep = "\t"),
    paste("r", 2, "C", 40, paste0(strrep(".", 20), strrep("T", 20)),
          strrep("I", 40), sep = "\t"),
    paste("r", 3, "G", 40, paste0(strrep(".", 39), "A"), strrep("I", 40),
          sep = "\t")), pu)
  d <- read_diversity(pileup = pu, min_freq = 0.05)
  expect_equal(d$sites, 3)
  expect_equal(d$segregating_sites, 1)   # 1/40 at site 3 is below min_freq
  expect_equal(d$pi, 0.5 / 3)

  expect_equal(recommend_caller(0.001, available = c("cliquesnv", "predicthaplo"))$caller, "cliquesnv")
  expect_equal(recommend_caller(0.02, available = c("cliquesnv", "predicthaplo"))$caller, "predicthaplo")
  expect_equal(recommend_caller(0.02, available = "cliquesnv")$caller, "cliquesnv")
  expect_equal(recommend_caller(0.02, goal = "count",
                                available = c("cliquesnv", "shorah"))$caller, "shorah")
  expect_equal(recommend_caller(0.2, available = "predicthaplo")$level, "high")
})

test_that("missing tools give a helpful error", {
  withr_path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = withr_path))
  Sys.setenv(PATH = "")
  expect_error(tcsR:::.need_tool("definitely-not-a-tool"), "bioconda")
})
