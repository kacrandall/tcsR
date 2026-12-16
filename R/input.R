#' Read a sample metadata file
#'
#' Reads a table with one row per sample (CSV, TSV or tab/semicolon
#' delimited text). One column identifies the sample; the others describe it,
#' for example geographic location, collection date, host, or a phenotype.
#' These columns can be used to colour the network (`plot(net, color_by =)`),
#' to compute summary statistics by group, and as the variables in
#' hypothesis tests.
#'
#' For aligned sequences the sample identifier is the sequence label (or a
#' prefix of it, see `input_alignment(sample_from =)`). For NGS data it is the
#' sample name given to each set of reads. An `individual` column (several
#' sequences, e.g. the two phased haplotypes of a diploid, per individual)
#' is used by [hwe_test()].
#'
#' @param file Path to the metadata table.
#' @param id_col Name or number of the column holding sample identifiers.
#' @return A data frame with the identifier column renamed to `sample`.
#' @export
read_metadata <- function(file, id_col = 1) {
  first <- readLines(file, n = 1L, warn = FALSE)
  sep <- if (grepl("\t", first)) "\t" else if (grepl(";", first) &&
                                               !grepl(",", first)) ";" else ","
  md <- utils::read.table(file, header = TRUE, sep = sep, quote = "\"",
                          comment.char = "", check.names = FALSE,
                          stringsAsFactors = FALSE, strip.white = TRUE,
                          na.strings = c("", "NA"))
  .as_metadata(md, id_col)
}

.as_metadata <- function(md, id_col = 1) {
  md <- as.data.frame(md, stringsAsFactors = FALSE)
  if (is.numeric(id_col)) id_col <- names(md)[id_col]
  if (!id_col %in% names(md)) stop("no column '", id_col, "' in the metadata")
  names(md)[names(md) == id_col] <- "sample"
  md$sample <- as.character(md$sample)
  if (anyDuplicated(md$sample)) {
    stop("sample identifiers in the metadata must be unique; duplicated: ",
         paste(utils::head(unique(md$sample[duplicated(md$sample)]), 5),
               collapse = ", "))
  }
  md[, c("sample", setdiff(names(md), "sample")), drop = FALSE]
}

#' Prepare haplotype input
#'
#' The two ways into an analysis. Both return a `tcs_input` object that
#' [tcs()], [diversity_stats()] and the hypothesis tests accept.
#'
#' * **Option 1, `input_alignment()`**: aligned sequences (FASTA or NEXUS).
#'   Haplotypes are identical sequences, and each sequence counts once.
#' * **Option 2, `input_ngs()`**: NGS reads or BAM files per sample.
#'   Haplotypes are called with a haplotype caller (see
#'   [call_haplotypes()]), and their within-sample frequencies become the
#'   weights.
#'
#' @param file Aligned FASTA (`.fasta`) or NEXUS (`.nex`) file, or sequences
#'   in any form [as_alignment()] accepts.
#' @param metadata Optional metadata: a file path (see [read_metadata()]) or
#'   a data frame with a `sample` column.
#' @param sample_from How to get each sequence's sample identifier from its
#'   label: `"label"` (the whole label, default), a regular expression with
#'   one capture group (e.g. `"^([^_]+)_"`), or a character vector of sample
#'   ids, one per sequence.
#' @param align Align unaligned FASTA with MAFFT.
#' @return A `tcs_input` object.
#' @name tcs_input
#' @export
#' @examples
#' f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
#' x <- input_alignment(f)
#' x
input_alignment <- function(file, metadata = NULL, sample_from = "label",
                            align = FALSE) {
  aln <- if (is.character(file) && length(file) == 1L && is.null(dim(file)) &&
             file.exists(file)) read_alignment(file, align = align)
         else as_alignment(file)
  labels <- rownames(aln)
  sample <- if (length(sample_from) == length(labels) && length(labels) > 1L) {
    as.character(sample_from)
  } else if (identical(sample_from, "label")) {
    labels
  } else {
    m <- regmatches(labels, regexec(sample_from, labels))
    vapply(seq_along(m), function(i)
      if (length(m[[i]]) >= 2) m[[i]][2] else labels[i], "")
  }
  .new_input(aln, weights = rep(1, nrow(aln)), sample = sample,
             metadata = metadata, source = "alignment")
}

#' @rdname tcs_input
#' @param samples For `input_ngs()`: a data frame with one row per sample and
#'   columns `sample` and either `bam`, or `fastq1` (and optionally
#'   `fastq2`). Or a named character vector of BAM files.
#' @param reference Reference FASTA for mapping and calling.
#' @param caller Haplotype caller: `"auto"` (chosen per sample from its read
#'   diversity) or one of `"cliquesnv"`, `"predicthaplo"`, `"shorah"`,
#'   `"viloca"`.
#' @param weight `"frequency"` (each sample weighs the same) or `"reads"`
#'   (frequencies times mean read depth).
#' @param out_dir Working directory for mapping and caller output.
#' @param threads Threads for mapping and calling.
#' @param ... Passed to [call_haplotypes()] (e.g. `min_freq`, `goal`,
#'   `reads`, `window`).
#' @export
input_ngs <- function(samples, reference, metadata = NULL, caller = "auto",
                      weight = c("frequency", "reads"),
                      out_dir = file.path(tempdir(), "tcsR_ngs"),
                      threads = 1L, ...) {
  weight <- match.arg(weight)
  if (is.character(samples)) {
    samples <- data.frame(sample = names(samples) %||% sub("\\.bam$", "",
                                                           basename(samples)),
                          bam = unname(samples), stringsAsFactors = FALSE)
  }
  if (!"sample" %in% names(samples)) stop("`samples` needs a `sample` column")
  calls <- list()
  depth <- numeric(0)
  for (i in seq_len(nrow(samples))) {
    s <- samples$sample[i]
    bam <- if ("bam" %in% names(samples) && !is.na(samples$bam[i])) {
      samples$bam[i]
    } else {
      map_reads(samples$fastq1[i],
                if ("fastq2" %in% names(samples)) samples$fastq2[i] else NULL,
                reference = reference, out_dir = file.path(out_dir, "bam"),
                sample = s, threads = threads)
    }
    if (weight == "reads") depth[s] <- read_diversity(bam, reference)$mean_depth
    calls[[s]] <- call_haplotypes(bam, reference, caller = caller, sample = s,
                                  out_dir = file.path(out_dir, s),
                                  threads = threads, ...)
  }
  input_calls(calls, metadata = metadata, weight = weight,
              depth = if (weight == "reads") depth else NULL)
}

#' @rdname tcs_input
#' @param calls For `input_calls()`: `ngs_haplotypes` objects (from
#'   [call_haplotypes()] or [read_calls()]), or a list of them, for haplotype
#'   calls made earlier or outside R.
#' @param depth Named read depth per sample, for `weight = "reads"`.
#' @export
input_calls <- function(calls, metadata = NULL,
                        weight = c("frequency", "reads"), depth = NULL) {
  weight <- match.arg(weight)
  cmb <- combine_calls(calls, weight = weight, depth = depth)
  aln <- as_alignment(cmb$sequences)
  .new_input(aln, weights = unname(cmb$weights[rownames(aln)]),
             sample = unname(cmb$pop[rownames(aln)]), metadata = metadata,
             source = "ngs")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.new_input <- function(aln, weights, sample, metadata, source) {
  if (!is.null(metadata)) {
    md <- if (is.character(metadata) && length(metadata) == 1L) {
      read_metadata(metadata)
    } else .as_metadata(metadata, if ("sample" %in% names(metadata)) "sample" else 1)
    miss <- setdiff(unique(sample), md$sample)
    if (length(miss)) {
      warning(length(miss), " sample(s) have no metadata row, e.g. ",
              paste(utils::head(miss, 3), collapse = ", "), call. = FALSE)
    }
  } else md <- NULL
  structure(list(alignment = aln, weights = as.numeric(weights),
                 sample = as.character(sample), metadata = md,
                 source = source), class = "tcs_input")
}

#' @export
print.tcs_input <- function(x, ...) {
  cat(sprintf("tcsR input (%s): %d sequences from %d samples, %d sites\n",
              if (x$source == "ngs") "NGS haplotype calls" else "aligned sequences",
              nrow(x$alignment), length(unique(x$sample)), ncol(x$alignment)))
  if (!is.null(x$metadata)) {
    cat("  metadata columns:", paste(setdiff(names(x$metadata), "sample"),
                                     collapse = ", "), "\n")
  }
  invisible(x)
}

# Metadata value of `column` for each sequence of a network or input.
.sequence_meta <- function(samples, metadata, column) {
  if (column %in% c("sample", "haplotype")) return(samples[[column]])
  if (is.null(metadata) || !column %in% names(metadata)) {
    stop("'", column, "' is not a metadata column",
         if (!is.null(metadata)) paste0(" (available: ", paste(
           setdiff(names(metadata), "sample"), collapse = ", "), ")"))
  }
  metadata[[column]][match(samples$sample, metadata$sample)]
}

#' Haplotype-by-group table
#'
#' Sums sequence weights for each haplotype and each value of a metadata
#' column (or of the sample itself).
#'
#' @param net A `tcs_network`.
#' @param by Metadata column name, or `"sample"`.
#' @return An `xtabs` table, haplotypes in rows and groups in columns.
#' @export
group_table <- function(net, by) {
  s <- net$samples
  grp <- .sequence_meta(s, net$metadata, by)
  grp[is.na(grp)] <- "(missing)"
  lv <- unique(as.character(grp))
  num <- suppressWarnings(as.numeric(sub("^[^0-9]*", "", lv)))
  lv <- if (!anyNA(num) && all(grepl("^[^0-9]*[0-9]+$", lv))) lv[order(num)] else sort(lv)
  grp <- factor(grp, levels = lv)
  stats::xtabs(w ~ haplotype + group,
               data = data.frame(w = s$weight,
                                 haplotype = factor(s$haplotype,
                                                    levels = net$haplotypes$id),
                                 group = grp))
}
