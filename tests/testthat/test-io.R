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

test_that("old Mac (CR-only) line endings and MacClade-style comments are read", {
  f <- tempfile(fileext = ".nex")
  txt <- paste(c(
    "#NEXUS ", "[MacClade 4.08 registered to someone]", "", "",
    "BEGIN DATA;", "\tDIMENSIONS  NTAX=3 NCHAR=10;",
    "\tFORMAT DATATYPE=DNA  MISSING=? GAP=- ;", "MATRIX",
    "[            10 ]", "[            .  ]", "",
    "seqA  ACGTACGTAC  [10]", "seqB  ACGTACGTA-  [9]", "seqC  ACG?ACGTTC  [9]",
    ";", "END;", "", "BEGIN MacClade;", "\tVersion 4.0  84;", "END;"),
    collapse = "\r")
  writeBin(charToRaw(txt), f)
  aln <- read_alignment(f)
  expect_equal(dim(aln), c(3L, 10L))
  expect_equal(rownames(aln), c("seqA", "seqB", "seqC"))
  expect_equal(unname(aln[2, 10]), "-")
  expect_equal(nrow(tcs(f)$haplotypes), 2)  # seqB differs from seqA only by a gap
})

test_that("the A. alacalufi 16S MacClade file reads and gives the expected network", {
  f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
  aln <- read_alignment(f)
  expect_equal(dim(aln), c(42L, 496L))
  net <- tcs(f, pop = sub("^[^_]*_", "", rownames(aln)))
  expect_equal(nrow(net$haplotypes), 12)
  expect_equal(net$limit, 9L)
  expect_equal(length(unique(net$haplotypes$network)), 1)
  expect_equal(sort(colnames(net$pop_table)),
               c("Amarillo", "Coinco", "Ralun", "Riesco", "Rosselot", "Yaldad"))
})

test_that("a NEXUS file is read even when format = 'fasta' is forced", {
  f <- system.file("extdata", "toy.nex", package = "tcsR")
  expect_equal(nrow(read_alignment(f, format = "fasta")), 8)
})

test_that("unaligned FASTA gives a clear error, or is aligned with MAFFT", {
  f <- tempfile(fileext = ".fasta")
  writeLines(c(">a", "ACGTACGTACGTACGTACGT", ">b", "ACGTACGTTACGTACGTACGT",
               ">c", "ACGTACGTACGTACGAACGT"), f)
  expect_error(read_alignment(f), "align = TRUE")
  skip_if(!nzchar(Sys.which("mafft")), "MAFFT not installed")
  aln <- read_alignment(f, align = TRUE)
  expect_equal(nrow(aln), 3)
  expect_equal(sum(aln == "-"), 2)   # one inserted T -> one gap in a and c
})

test_that("HIV-1 env example (PNAS 2002) gives the expected networks", {
  f <- system.file("extdata", "HIV_LA_env.fasta", package = "tcsR")
  aln <- read_alignment(f)
  expect_equal(dim(aln), c(132L, 939L))
  grp <- sub(".*_", "", rownames(aln))
  net <- tcs(f, pop = grp)
  expect_equal(nrow(net$haplotypes), 124)
  expect_equal(net$limit, 13L)
  expect_equal(length(unique(net$haplotypes$network)), 30)
  # patient and victim sequences fall in separate networks at the 95% limit
  pops <- apply(net$pop_table > 0, 1, function(r) paste(names(r)[r], collapse = "+"))
  expect_false(any(grepl("Patient\\+Victim", pops)))
  net2 <- tcs(f, pop = grp, connect_all = TRUE)
  expect_equal(igraph::components(net2$graph)$no, 1)
  expect_s3_class(plot(net2, labels = FALSE), "ggplot")
})
