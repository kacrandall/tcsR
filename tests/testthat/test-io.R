test_that("NEXUS (interleaved, matchchar, comments) equals the FASTA version", {
  fa <- read_alignment(system.file("extdata", "toy.fasta", package = "tcsR"))
  nx <- read_alignment(system.file("extdata", "toy.nex", package = "tcsR"))
  fa[fa == "N"] <- "?"
  expect_equal(nx, fa)
  expect_equal(nrow(tcs(system.file("extdata", "toy.nex", package = "tcsR"))$haplotypes), 6)
})

test_that("sequential NEXUS with wrapped lines, quoted names and custom symbols", {
  f <- tempfile(fileext = ".nex")
  writeLines(c(
    "#NEXUS",
    "begin data;",
    " dimensions ntax=3 nchar=12;",
    " format datatype=dna missing=N gap=~;",
    " matrix",
    " 'taxon one' ACGTAC",
    "   GTACGT",
    " 'Bob''s seq' ACGTACGTAC~~",
    " t3 ACGTNCGTACGT",
    " ;",
    "end;"), f)
  aln <- read_alignment(f)
  expect_equal(rownames(aln), c("taxon one", "Bob's seq", "t3"))
  expect_equal(ncol(aln), 12)
  expect_equal(unname(aln[2, 11:12]), c("-", "-"))
  expect_equal(unname(aln[3, 5]), "?")
})

test_that("format is detected from the extension or the contents", {
  f <- tempfile(fileext = ".txt")
  file.copy(system.file("extdata", "toy.nex", package = "tcsR"), f)
  expect_equal(nrow(read_alignment(f)), 8)
  g <- tempfile(fileext = ".txt")
  writeLines("hello", g)
  expect_error(read_alignment(g), "FASTA .* NEXUS")
})

test_that("NEXUS reader agrees with ape on a sequential file", {
  skip_if_not_installed("ape")
  f <- tempfile(fileext = ".nex")
  fa <- read_alignment(system.file("extdata", "toy.fasta", package = "tcsR"))
  fa[fa == "N"] <- "?"
  ape::write.nexus.data(lapply(split(fa, row(fa)), identity) |>
                          stats::setNames(rownames(fa)), f, format = "dna",
                        interleaved = FALSE)
  nx <- read_alignment(f)
  expect_equal(nx, fa)
})
