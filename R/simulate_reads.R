#' Simulate sequencing reads from a known haplotype set
#'
#' Draws reads from a set of haplotypes at given frequencies, with a uniform
#' per-base substitution error rate, and writes them as FASTQ. The truth is
#' returned with the reads, so a haplotype caller can be scored end to end:
#' reads in, called haplotypes out, compared with the haplotypes the reads
#' were drawn from.
#'
#' Reads are drawn uniformly along the haplotype, so coverage is flat apart
#' from the ends; paired-end reads are drawn as two mates separated by a gap
#' of `insert - 2 * read_length` bases. Quality strings are constant and
#' encode `error_rate`, so callers that use base qualities (VILOCA, ShoRAH)
#' see the error rate that was actually simulated.
#'
#' @param haplotypes Named character vector of aligned or unaligned
#'   haplotype sequences, or a `simulate_coalescent()` / `simulate_arg()`
#'   result (its `sequences` are used).
#' @param frequencies Relative frequency of each haplotype (recycled and
#'   normalised; equal by default).
#' @param coverage Mean per-base read depth.
#' @param read_length Read length in bases.
#' @param paired If `TRUE`, write two mate files.
#' @param insert Mean fragment length for paired-end reads.
#' @param error_rate Per-base substitution error rate.
#' @param out_dir Directory for the FASTQ files.
#' @param sample Sample name, used for the file names.
#' @param seed Random seed.
#' @return A list with `fastq1`, `fastq2` (or `NULL`), `reference` (a FASTA
#'   of the first haplotype, for [map_reads()]), `haplotypes` (the truth),
#'   `frequencies` (normalised), `n_reads` and `settings`.
#' @export
#' @examples
#' sim <- simulate_coalescent(6, 300, 0.02, seed = 1)
#' r <- simulate_reads(sim, coverage = 20, read_length = 150, seed = 1)
#' r$n_reads
simulate_reads <- function(haplotypes, frequencies = NULL, coverage = 500,
                           read_length = 250L, paired = FALSE, insert = 600L,
                           error_rate = 0.001, out_dir = tempdir(),
                           sample = "sim", seed = 1) {
  if (is.list(haplotypes) && !is.null(haplotypes$sequences)) {
    haplotypes <- haplotypes$sequences
  }
  stopifnot(length(haplotypes) >= 1, error_rate >= 0, error_rate < 1)
  haplotypes <- toupper(as.character(haplotypes))
  if (is.null(names(haplotypes))) {
    names(haplotypes) <- paste0("hap", seq_along(haplotypes))
  }
  freq <- if (is.null(frequencies)) rep(1, length(haplotypes)) else
    rep_len(as.numeric(frequencies), length(haplotypes))
  stopifnot(all(freq >= 0), sum(freq) > 0)
  freq <- freq / sum(freq)
  # identical haplotypes cannot be told apart by any caller: collapse them
  # and add their frequencies, so recall is not capped below 1 by duplicates
  if (anyDuplicated(haplotypes)) {
    keep <- !duplicated(haplotypes)
    freq <- vapply(haplotypes[keep], function(h) sum(freq[haplotypes == h]), 0)
    haplotypes <- haplotypes[keep]
    names(freq) <- names(haplotypes)
  }
  L <- nchar(haplotypes[1])
  if (any(nchar(haplotypes) != L)) stop("haplotypes must be the same length")
  if (read_length > L) stop("read_length is longer than the haplotypes")
  set.seed(seed)
  n_reads <- max(1L, round(coverage * L / (read_length * (1 + paired))))
  from <- sample(seq_along(haplotypes), n_reads, replace = TRUE, prob = freq)
  bases <- c("A", "C", "G", "T")
  # one read (or mate pair) per draw; errors are applied after cutting
  cut <- function(h, start, len) substr(h, start, start + len - 1L)
  mutate <- function(s) {
    v <- strsplit(s, "", fixed = TRUE)[[1]]
    k <- which(stats::runif(length(v)) < error_rate & v %in% bases)
    if (length(k)) {
      v[k] <- vapply(v[k], function(b) sample(setdiff(bases, b), 1L), "")
    }
    paste(v, collapse = "")
  }
  revcomp <- function(s) {
    v <- rev(strsplit(s, "", fixed = TRUE)[[1]])
    paste(c(A = "T", C = "G", G = "C", T = "A")[v], collapse = "")
  }
  span <- if (paired) min(insert, L) else read_length
  starts <- sample.int(L - span + 1L, n_reads, replace = TRUE)
  r1 <- character(n_reads); r2 <- if (paired) character(n_reads) else NULL
  for (i in seq_len(n_reads)) {
    h <- haplotypes[[from[i]]]
    r1[i] <- mutate(cut(h, starts[i], read_length))
    if (paired) {
      s2 <- starts[i] + span - read_length
      r2[i] <- mutate(revcomp(cut(h, s2, read_length)))
    }
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  qual <- paste(rep(rawToChar(as.raw(33 + min(40, round(-10 *
    log10(max(error_rate, 1e-4)))))), read_length), collapse = "")
  write_fq <- function(seqs, path, mate) {
    ids <- paste0("@read", seq_along(seqs), "_", names(haplotypes)[from],
                  if (!is.null(mate)) paste0("/", mate) else "")
    writeLines(as.vector(rbind(ids, seqs, "+", qual)), path)
    path
  }
  f1 <- write_fq(r1, file.path(out_dir, paste0(sample, "_1.fastq")),
                 if (paired) 1L else NULL)
  f2 <- if (paired) write_fq(r2, file.path(out_dir, paste0(sample, "_2.fastq")), 2L)
  ref <- file.path(out_dir, paste0(sample, "_reference.fasta"))
  writeLines(c(paste0(">", names(haplotypes)[1]), haplotypes[[1]]), ref)
  list(fastq1 = f1, fastq2 = f2, reference = ref,
       haplotypes = haplotypes, frequencies = freq, n_reads = n_reads,
       settings = list(coverage = coverage, read_length = read_length,
                       paired = paired, insert = insert,
                       error_rate = error_rate, seed = seed))
}

#' Score called haplotypes against the haplotypes reads were drawn from
#'
#' Compares a caller's output with the truth of [simulate_reads()]: how many
#' true haplotypes were recovered exactly, how many called haplotypes are
#' spurious, and how far the called frequencies are from the true ones.
#' Sequences are compared over the sites the caller reports, so a caller
#' that returns a window of the genome is not penalised for its length:
#' with `start` (from an `ngs_haplotypes` result, or given), the truth is cut
#' to the same reference positions, and true haplotypes that are identical
#' over the window are merged, with their frequencies added.
#'
#' @param called Named character vector of called haplotype sequences, an
#'   `ngs_haplotypes` result of [call_haplotypes()] or [read_calls()] (its
#'   sequences, frequencies and window start are used), or a `tcs_input`
#'   from [input_calls()].
#' @param truth A [simulate_reads()] result.
#' @param frequencies Optional called frequencies, in the order of `called`.
#' @param start Reference position (1-based) of the first called site;
#'   defaults to 1, or to the window start of an `ngs_haplotypes` result.
#' @return A one-row data frame: `true_haplotypes`, `called_haplotypes`,
#'   `recovered` (true haplotypes matched exactly), `recall`, `precision`,
#'   `spurious`, `frequency_error` (total variation distance between the
#'   true and called frequency distributions over the matched haplotypes),
#'   `start` and `end` (the reference span compared).
#' @export
score_calls <- function(called, truth, frequencies = NULL, start = NULL) {
  if (inherits(called, "ngs_haplotypes")) {
    if (length(unique(paste(called$start, called$end))) > 1L) {
      stop("calls from several windows; score one window at a time",
           call. = FALSE)
    }
    frequencies <- frequencies %||% called$frequency
    start <- start %||% called$start[1]
    called <- stats::setNames(called$sequence, called$haplotype)
  }
  if (inherits(called, "tcs_input")) {
    frequencies <- frequencies %||% called$weights
    called <- called$sequences
  }
  if (is.null(start) || is.na(start)) start <- 1L
  called <- toupper(as.character(called))
  w <- .truth_window(truth, start, nchar(called[1]))
  tc <- w$haplotypes
  cc <- substr(called, 1, nchar(tc[1]))
  hit <- tc %in% cc
  pf <- if (is.null(frequencies)) rep(1 / length(cc), length(cc)) else
    as.numeric(frequencies) / sum(as.numeric(frequencies))
  tv <- NA_real_
  if (any(hit)) {
    pc <- vapply(tc[hit], function(h) sum(pf[cc == h]), 0)
    tv <- 0.5 * sum(abs(w$frequencies[hit] - pc)) +
      0.5 * sum(w$frequencies[!hit])
  }
  data.frame(true_haplotypes = length(tc), called_haplotypes = length(cc),
             recovered = sum(hit), recall = mean(hit),
             precision = mean(cc %in% tc), spurious = sum(!cc %in% tc),
             frequency_error = tv, start = w$start, end = w$end)
}

# The true haplotypes of a simulate_reads() result over reference positions
# start .. start + len - 1, with haplotypes identical there merged (the first
# name is kept and frequencies are added).
.truth_window <- function(truth, start = 1L, len = NULL) {
  true <- truth$haplotypes
  L <- nchar(true[1])
  if (is.null(len)) len <- L
  end <- min(L, start + len - 1L)
  tw <- substr(true, start, end)
  key <- match(tw, unique(tw))
  first <- !duplicated(tw)
  freq <- vapply(seq_along(unique(tw)),
                 function(i) sum(truth$frequencies[key == i]), 0)
  hap <- stats::setNames(tw[first], names(true)[first])
  list(haplotypes = hap, frequencies = stats::setNames(freq, names(hap)),
       members = split(names(true), names(hap)[key]),
       start = as.integer(start), end = as.integer(end))
}
