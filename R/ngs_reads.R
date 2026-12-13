#' Map reads to a reference
#'
#' Aligns single- or paired-end FASTQ reads to a reference with minimap2 and
#' writes a sorted, indexed BAM file with samtools. Both programs must be on
#' the `PATH` (for example from Bioconda).
#'
#' @param fastq1 FASTQ file (gzipped is fine).
#' @param fastq2 Optional mate file for paired-end reads.
#' @param reference Reference FASTA.
#' @param out_dir Output directory.
#' @param sample Sample name, used for file names.
#' @param threads Number of threads.
#' @param preset minimap2 preset: `"sr"` for short reads (Illumina),
#'   `"map-ont"` or `"map-pb"` for long reads.
#' @return Path to the sorted BAM file.
#' @export
map_reads <- function(fastq1, fastq2 = NULL, reference, out_dir = tempdir(),
                      sample = sub("\\.f(ast)?q(\\.gz)?$", "", basename(fastq1)),
                      threads = 1L, preset = "sr") {
  mm2 <- .need_tool("minimap2")
  st <- .need_tool("samtools")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sam <- file.path(out_dir, paste0(sample, ".sam"))
  bam <- file.path(out_dir, paste0(sample, ".bam"))
  args <- c("-ax", preset, "-t", threads, reference, fastq1, fastq2)
  .run(mm2, args, stdout = sam)
  .run(st, c("sort", "-@", threads, "-o", bam, sam))
  .run(st, c("index", bam))
  unlink(sam)
  bam
}

#' Estimate genetic diversity from mapped reads
#'
#' Builds a pileup with `samtools mpileup` and computes, at each site with
#' enough coverage, the expected heterozygosity of the base counts after
#' removing alleles below `min_freq` (treated as sequencing error). The mean
#' over sites estimates nucleotide diversity (pi) within the sample, which is
#' what [recommend_caller()] uses to choose a haplotype caller.
#'
#' @param bam Sorted, indexed BAM file.
#' @param reference Reference FASTA used for mapping.
#' @param min_depth Minimum read depth for a site to be used.
#' @param min_freq Alleles below this frequency at a site are ignored.
#' @param min_baseq Minimum base quality.
#' @param pileup Optionally, an existing `samtools mpileup` output file to use
#'   instead of running samtools.
#' @return A list of class `read_diversity` with `pi`, `segregating_sites`,
#'   `sites` (number of sites used), `mean_depth` and per-site `counts`.
#' @export
read_diversity <- function(bam = NULL, reference = NULL, min_depth = 20,
                           min_freq = 0.01, min_baseq = 20, pileup = NULL) {
  if (is.null(pileup)) {
    st <- .need_tool("samtools")
    pileup <- tempfile(fileext = ".pileup")
    on.exit(unlink(pileup), add = TRUE)
    .run(st, c("mpileup", "-B", "-d", "0", "-Q", min_baseq, "-f", reference,
               bam), stdout = pileup)
  }
  pu <- utils::read.delim(pileup, header = FALSE, quote = "",
                          colClasses = "character", comment.char = "",
                          col.names = c("chrom", "pos", "ref", "depth",
                                        "bases", "quals"))
  counts <- .pileup_counts(pu$bases, pu$ref)
  depth <- rowSums(counts)
  keep <- depth >= min_depth
  p <- counts[keep, , drop = FALSE] / depth[keep]
  p[p < min_freq] <- 0
  p <- p / rowSums(p)
  het <- 1 - rowSums(p^2)
  structure(list(
    pi = if (any(keep)) mean(het) else NA_real_,
    segregating_sites = sum(het > 0),
    sites = sum(keep),
    mean_depth = if (any(keep)) mean(depth[keep]) else 0,
    counts = data.frame(chrom = pu$chrom, pos = as.integer(pu$pos),
                        ref = pu$ref, counts, depth = depth)
  ), class = "read_diversity")
}

#' @export
print.read_diversity <- function(x, ...) {
  cat(sprintf(
    "Read-based diversity: pi = %.4f, %d segregating sites over %d sites (mean depth %.0f)\n",
    x$pi, x$segregating_sites, x$sites, x$mean_depth))
  invisible(x)
}

# ---- helpers -------------------------------------------------------------

.need_tool <- function(name, option = NULL) {
  path <- if (!is.null(option)) getOption(option, "") else ""
  if (!nzchar(path)) path <- Sys.which(name)
  if (!nzchar(path)) {
    stop("'", name, "' was not found on the PATH",
         if (!is.null(option)) paste0(" (or set options(", option, " = ...))"),
         ". It can be installed with conda from the bioconda channel.",
         call. = FALSE)
  }
  unname(path)
}

.run <- function(cmd, args, stdout = "", stderr = "", wd = NULL) {
  if (!is.null(wd)) {
    old <- setwd(wd)
    on.exit(setwd(old), add = TRUE)
  }
  log <- tempfile()
  status <- system2(cmd, shQuote(as.character(args)), stdout = stdout,
                    stderr = if (identical(stderr, "")) log else stderr)
  if (!identical(status, 0L) && !identical(status, 0)) {
    msg <- if (file.exists(log)) utils::tail(readLines(log, warn = FALSE), 15)
    stop(basename(cmd), " failed (exit status ", status, "):\n",
         paste(msg, collapse = "\n"), call. = FALSE)
  }
  invisible(status)
}
