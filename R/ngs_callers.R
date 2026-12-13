#' Recommend a haplotype caller
#'
#' Chooses a caller from the read-based diversity of a sample, following
#' Eliseev, Gibson et al. (2020). CliqueSNV was most accurate at low
#' diversity. PredictHaplo gave the best precision, recall and UniFrac
#' distance across HIV-1-like intra-host diversity, with CliqueSNV close
#' behind. All callers underestimated the number of haplotypes at high
#' diversity, and ShoRAH came closest to the true number, so it is suggested
#' when the goal is counting or finding rare haplotypes.
#'
#' The cut-offs that turn the paper's mutation-rate scenarios into
#' read-based diversity (pi) are provisional and are arguments so they can be
#' calibrated.
#'
#' @param diversity A [read_diversity()] result or a number (pi).
#' @param goal `"accuracy"` (default) for the most reliable haplotype
#'   sequences and frequencies, or `"count"` to recover as many haplotypes as
#'   possible.
#' @param thresholds Named numeric vector with `low` and `high` pi cut-offs.
#' @param available Callers that are installed; defaults to those found.
#' @return A list with `caller`, `level` and `reason`.
#' @references Eliseev A, Gibson KM, et al. (2020) Evaluation of haplotype
#'   callers for next-generation sequencing of viruses. Infection, Genetics
#'   and Evolution 82:104277.
#' @export
recommend_caller <- function(diversity, goal = c("accuracy", "count"),
                             thresholds = c(low = 0.005, high = 0.05),
                             available = available_callers()) {
  goal <- match.arg(goal)
  pi <- if (inherits(diversity, "read_diversity")) diversity$pi else diversity
  level <- if (is.na(pi)) "unknown" else if (pi < thresholds[["low"]]) "low"
           else if (pi <= thresholds[["high"]]) "moderate" else "high"
  pref <- switch(
    level,
    low = c("cliquesnv", "predicthaplo", "shorah"),
    moderate = c("predicthaplo", "cliquesnv", "shorah"),
    high = c("predicthaplo", "cliquesnv", "shorah"),
    unknown = c("predicthaplo", "cliquesnv", "shorah"))
  if (goal == "count") pref <- c("shorah", setdiff(pref, "shorah"))
  pick <- pref[pref %in% available]
  caller <- if (length(pick)) pick[1] else pref[1]
  reason <- switch(
    level,
    low = "low diversity: CliqueSNV was most accurate in Eliseev et al. (2020)",
    moderate = "HIV-1-like diversity: PredictHaplo had the best precision, recall and UniFrac in Eliseev et al. (2020), CliqueSNV close behind",
    high = "high diversity: every caller lost accuracy and underestimated haplotype numbers in Eliseev et al. (2020); treat results with caution",
    unknown = "diversity unknown; using the best overall caller")
  if (goal == "count") {
    reason <- paste0(reason, "; goal is counting haplotypes, and ShoRAH came closest to the true number")
  }
  if (!length(pick)) {
    reason <- paste0(reason, ". None of the callers is installed")
  } else if (pick[1] != pref[1]) {
    reason <- paste0(reason, ". The first choice (", pref[1],
                     ") is not installed, so using ", pick[1])
  }
  list(caller = caller, level = level, pi = pi, reason = reason)
}

#' Haplotype callers found on this computer
#'
#' CliqueSNV is a Java jar: set `options(tcsR.cliquesnv_jar = "/path/clique-snv.jar")`
#' or the `TCSR_CLIQUESNV_JAR` environment variable, or put a `cliquesnv`
#' launcher on the `PATH` (as Bioconda does). PredictHaplo and ShoRAH are
#' looked up on the `PATH`.
#'
#' @return Character vector of available caller names.
#' @export
available_callers <- function() {
  out <- character(0)
  if (nzchar(.cliquesnv_cmd()[1])) out <- c(out, "cliquesnv")
  if (nzchar(Sys.which("predicthaplo"))) out <- c(out, "predicthaplo")
  if (nzchar(Sys.which("shorah"))) out <- c(out, "shorah")
  out
}

.cliquesnv_cmd <- function() {
  jar <- getOption("tcsR.cliquesnv_jar", Sys.getenv("TCSR_CLIQUESNV_JAR"))
  if (nzchar(jar) && file.exists(jar)) {
    java <- Sys.which("java")
    if (nzchar(java)) return(c(unname(java), "-jar", jar))
  }
  launcher <- Sys.which("cliquesnv")
  if (nzchar(launcher)) return(unname(launcher))
  ""
}

#' Call haplotypes from mapped reads
#'
#' Runs a viral haplotype caller on a BAM file and returns the reconstructed
#' haplotypes with their within-sample frequencies. With `caller = "auto"`,
#' read-based diversity is estimated first and [recommend_caller()] picks the
#' caller. Several callers can be given to compare them on the same sample.
#'
#' @param bam Sorted, indexed BAM file (see [map_reads()]).
#' @param reference Reference FASTA used for mapping.
#' @param caller `"auto"`, or one or more of `"cliquesnv"`, `"predicthaplo"`
#'   and `"shorah"`.
#' @param sample Sample name stored with the calls.
#' @param out_dir Working directory for caller output.
#' @param min_freq Minimum haplotype frequency to report.
#' @param threads Number of threads (CliqueSNV).
#' @param goal Passed to [recommend_caller()] when `caller = "auto"`.
#' @param region Optional `c(start, end)` reference positions (1-based,
#'   inclusive) to reconstruct.
#' @return An `ngs_haplotypes` object (a data frame with `sample`,
#'   `haplotype`, `frequency`, `start`, `end`, `sequence`, `caller`), or a
#'   list of them when several callers are run.
#' @export
call_haplotypes <- function(bam, reference, caller = "auto",
                            sample = sub("\\.bam$", "", basename(bam)),
                            out_dir = file.path(tempdir(), sample),
                            min_freq = 0.01, threads = 1L,
                            goal = c("accuracy", "count"), region = NULL) {
  goal <- match.arg(goal)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  rec <- NULL
  if (identical(caller, "auto")) {
    rec <- recommend_caller(read_diversity(bam, reference), goal = goal)
    message("Using ", rec$caller, ": ", rec$reason)
    caller <- rec$caller
  }
  caller <- match.arg(caller, c("cliquesnv", "predicthaplo", "shorah"),
                      several.ok = TRUE)
  res <- lapply(caller, function(cl) {
    od <- file.path(out_dir, cl)
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    calls <- switch(
      cl,
      cliquesnv = .run_cliquesnv(bam, od, min_freq, threads, region),
      predicthaplo = .run_predicthaplo(bam, reference, od, region),
      shorah = .run_shorah(bam, reference, od))
    calls <- calls[calls$frequency >= min_freq, , drop = FALSE]
    calls$frequency <- calls$frequency / sum(calls$frequency)
    calls$sample <- sample
    attr(calls, "recommendation") <- rec
    .as_ngs(calls)
  })
  if (length(res) == 1L) res[[1]] else stats::setNames(res, caller)
}

.run_cliquesnv <- function(bam, out_dir, min_freq, threads, region) {
  cmd <- .cliquesnv_cmd()
  if (!nzchar(cmd[1])) stop("CliqueSNV not found; see ?available_callers")
  args <- c(cmd[-1], "-m", "snv-illumina", "-in", bam, "-outDir", out_dir,
            "-tf", min_freq, "-threads", threads, "-fdf", "short")
  if (!is.null(region)) args <- c(args, "-os", region[1] - 1, "-oe", region[2])
  .run(cmd[1], args)
  fa <- list.files(out_dir, pattern = "\\.fasta$", full.names = TRUE)
  if (!length(fa)) stop("CliqueSNV produced no FASTA output in ", out_dir)
  calls <- read_calls(fa[1], "cliquesnv")
  if (!is.null(region)) { calls$start <- region[1]; calls$end <- region[2] }
  calls
}

.run_predicthaplo <- function(bam, reference, out_dir, region) {
  ph <- .need_tool("predicthaplo")
  st <- .need_tool("samtools")
  sam <- file.path(out_dir, "reads.sam")
  .run(st, c("view", "-h", "-o", sam, bam))
  prefix <- file.path(out_dir, "ph_")
  args <- c("--sam", sam, "--reference", reference, "--prefix", prefix,
            "--visualization_level", 0, "--have_true_haplotypes", 0,
            "--true_haplotypes", "none", "--do_local_Analysis", 1)
  if (!is.null(region)) {
    args <- c(args, "--reconstruction_start", region[1],
              "--reconstruction_stop", region[2])
  }
  .run(ph, args)
  fas <- list.files(out_dir, pattern = "^ph_.*\\.fas$", full.names = TRUE)
  if (!length(fas)) stop("PredictHaplo produced no haplotypes in ", out_dir)
  read_calls(fas[1], "predicthaplo")
}

.run_shorah <- function(bam, reference, out_dir) {
  sh <- .need_tool("shorah")
  .run(sh, c("amplicon", "-b", normalizePath(bam), "-f",
             normalizePath(reference)), wd = out_dir)
  sup <- list.files(out_dir, pattern = "reads-support\\.fas$",
                    full.names = TRUE, recursive = TRUE)
  if (!length(sup)) stop("ShoRAH produced no support file in ", out_dir)
  read_calls(sup[1], "shorah")
}

#' Read haplotype caller output
#'
#' Parses haplotypes and frequencies from a caller's output file, for runs
#' done outside R. Supported formats:
#'
#' * `"cliquesnv"`: FASTA with `>id_fr_frequency` (short) or
#'   `>sample_id_frequency` (extended) headers.
#' * `"predicthaplo"`: `.fas` output with `;Freq:` comment lines. The file
#'   name `prefix<start>_<end>.fas` gives the reference region.
#' * `"shorah"`: a `w-<chrom>-<start>-<end>.reads-support.fas` window file;
#'   haplotypes with posterior at least `min_posterior` are kept, weighted by
#'   `ave_reads`.
#' * `"fasta"`: any FASTA whose headers end in a frequency or count,
#'   e.g. `>hap1_0.25`, `>hap1_25%`, `>hap1 freq=0.25` or `>hap1;size=120`.
#'
#' @param file Output file.
#' @param caller One of the formats above.
#' @param min_posterior ShoRAH posterior threshold.
#' @param sample Sample name.
#' @return An `ngs_haplotypes` data frame.
#' @export
read_calls <- function(file, caller = c("cliquesnv", "predicthaplo", "shorah",
                                        "fasta"),
                       min_posterior = 0.9,
                       sample = sub("\\.[^.]*$", "", basename(file))) {
  caller <- match.arg(caller)
  recs <- .read_fasta_records(file)
  hdr <- recs$header
  start <- NA_integer_
  end <- NA_integer_
  if (caller == "cliquesnv") {
    freq <- suppressWarnings(as.numeric(sub("^.*_", "", hdr)))
  } else if (caller == "predicthaplo") {
    freq <- as.numeric(sub(".*;Freq:\\s*([0-9.eE+-]+).*", "\\1", recs$comment))
    m <- regmatches(basename(file),
                    regexec("([0-9]+)_([0-9]+)\\.fas$", basename(file)))[[1]]
    if (length(m) == 3) { start <- as.integer(m[2]); end <- as.integer(m[3]) }
  } else if (caller == "shorah") {
    post <- as.numeric(sub(".*posterior=([0-9.eE+-]+).*", "\\1", hdr))
    ave <- as.numeric(sub(".*ave_reads=([0-9.eE+-]+).*", "\\1", hdr))
    keep <- post >= min_posterior
    recs <- recs[keep, , drop = FALSE]
    freq <- ave[keep]
    hdr <- recs$header
    m <- regmatches(basename(file),
                    regexec("w-.*-([0-9]+)-([0-9]+)\\.reads-support",
                            basename(file)))[[1]]
    if (length(m) == 3) { start <- as.integer(m[2]); end <- as.integer(m[3]) }
  } else {
    num <- "([0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)%?\\s*$"
    freq <- suppressWarnings(as.numeric(sub("%?\\s*$", "",
      regmatches(hdr, regexpr(num, hdr, perl = TRUE)))))
    if (length(freq) != length(hdr)) {
      stop("could not read a frequency or count at the end of every header")
    }
  }
  if (anyNA(freq)) stop("could not parse frequencies from ", file)
  out <- data.frame(
    sample = sample,
    haplotype = sprintf("%s_h%d", sample, seq_along(freq)),
    frequency = freq / sum(freq),
    start = start, end = end,
    sequence = toupper(recs$sequence),
    caller = caller,
    stringsAsFactors = FALSE)
  .as_ngs(out)
}

.read_fasta_records <- function(file) {
  lines <- readLines(file, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  hdr <- startsWith(lines, ">")
  if (!any(hdr)) stop("no FASTA records in ", file)
  grp <- cumsum(hdr)
  body <- split(lines[!hdr], grp[!hdr])
  ids <- seq_len(sum(hdr))
  seqs <- vapply(ids, function(i) {
    b <- body[[as.character(i)]]
    paste(b[!startsWith(b, ";")], collapse = "")
  }, "")
  comments <- vapply(ids, function(i) {
    b <- body[[as.character(i)]]
    paste(b[startsWith(b, ";")], collapse = "")
  }, "")
  data.frame(header = sub("^>", "", lines[hdr]), comment = comments,
             sequence = gsub("\\s", "", seqs), stringsAsFactors = FALSE)
}

.as_ngs <- function(x) {
  rownames(x) <- NULL
  x <- x[, c("sample", "haplotype", "frequency", "start", "end", "sequence",
             "caller")]
  class(x) <- c("ngs_haplotypes", "data.frame")
  x
}

#' @export
print.ngs_haplotypes <- function(x, ...) {
  need <- c("sample", "haplotype", "frequency", "sequence", "caller")
  if (!all(need %in% names(x))) {
    print(as.data.frame(unclass(x)), ...)
    return(invisible(x))
  }
  cat(sprintf("%d haplotypes from %d sample(s), caller: %s\n", nrow(x),
              length(unique(x$sample)), paste(unique(x$caller), collapse = ", ")))
  show <- as.data.frame(x)
  show$sequence <- ifelse(nchar(show$sequence) > 30,
                          paste0(substr(show$sequence, 1, 27), "..."),
                          show$sequence)
  show$length <- nchar(x$sequence)
  print(utils::head(show[, c("sample", "haplotype", "frequency", "length",
                             "sequence")], 20), row.names = FALSE)
  if (nrow(x) > 20) cat("...\n")
  invisible(x)
}

#' Combine haplotype calls for network estimation
#'
#' Pools haplotype calls from one or more samples into the inputs of
#' [tcs()]: aligned sequences, a weight for each sequence, and the sample
#' each came from (used as `pop`, so the network shows which samples share
#' haplotypes).
#'
#' When the calls cover different reference regions (known `start`/`end`),
#' they are trimmed to the region shared by all. Sequences of unequal length
#' (for example from insertions) are aligned with MAFFT if it is installed.
#'
#' @param ... `ngs_haplotypes` objects, or lists of them.
#' @param weight `"frequency"` gives each sample equal total weight;
#'   `"reads"` multiplies frequencies by each sample's `depth` so that deeper
#'   samples count more.
#' @param depth Named numeric vector of read depths per sample, for
#'   `weight = "reads"`.
#' @return A list with `sequences` (named character vector), `weights` and
#'   `pop`, ready for `tcs(x$sequences, weights = x$weights, pop = x$pop)`.
#' @export
combine_calls <- function(..., weight = c("frequency", "reads"),
                          depth = NULL) {
  weight <- match.arg(weight)
  parts <- list(...)
  parts <- unlist(lapply(parts, function(p)
    if (inherits(p, "ngs_haplotypes")) list(p) else p), recursive = FALSE)
  x <- do.call(rbind, lapply(parts, as.data.frame))
  if (anyDuplicated(x$haplotype)) {
    x$haplotype <- make.unique(paste(x$haplotype, x$caller, sep = "_"))
  }
  seqs <- x$sequence
  if (!anyNA(x$start) && !anyNA(x$end) &&
      length(unique(paste(x$start, x$end))) > 1L) {
    lo <- max(x$start)
    hi <- min(x$end)
    if (lo > hi) stop("the calls share no common reference region")
    if (all(nchar(seqs) == x$end - x$start + 1L)) {
      seqs <- substr(seqs, lo - x$start + 1L, hi - x$start + 1L)
      message("Trimmed haplotypes to the shared region ", lo, "-", hi)
    }
  }
  if (length(unique(nchar(seqs))) > 1L) {
    seqs <- .mafft(stats::setNames(seqs, x$haplotype))
  }
  w <- x$frequency
  if (weight == "reads") {
    if (is.null(depth)) stop("give `depth` per sample for weight = 'reads'")
    w <- w * depth[x$sample]
  }
  list(sequences = stats::setNames(seqs, x$haplotype),
       weights = stats::setNames(w, x$haplotype),
       pop = stats::setNames(x$sample, x$haplotype))
}

.mafft <- function(seqs) {
  mafft <- Sys.which("mafft")
  if (!nzchar(mafft)) {
    stop("haplotypes have different lengths and need aligning; install MAFFT ",
         "or align them yourself", call. = FALSE)
  }
  inp <- tempfile(fileext = ".fasta")
  out <- tempfile(fileext = ".fasta")
  writeLines(paste0(">", names(seqs), "\n", seqs), inp)
  .run(mafft, c("--auto", "--quiet", inp), stdout = out)
  aln <- read_alignment(out)
  stats::setNames(apply(aln[names(seqs), , drop = FALSE], 1, paste,
                        collapse = ""), names(seqs))
}
