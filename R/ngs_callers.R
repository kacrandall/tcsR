#' Recommend a haplotype caller
#'
#' Chooses a caller from the read-based diversity of a sample and the
#' sequencing platform, following Eliseev, Gibson et al. (2020) for the
#' short-read callers and Fuhrmann et al. (2024) for VILOCA.
#'
#' For short reads, CliqueSNV was most accurate at low diversity.
#' PredictHaplo gave the best precision, recall and UniFrac distance across
#' HIV-1-like intra-host diversity, with CliqueSNV close behind. CliqueSNV is
#' nevertheless preferred at every diversity level here, because PredictHaplo
#' 2.1.4 crashes on most samples of a few kb (see
#' `system.file("validation", "reads_to_network", "RESULTS.md", package = "tcsR")`);
#' PredictHaplo is still used when CliqueSNV is not installed, and
#' [call_haplotypes()] moves on to the next caller if the first one fails. All callers
#' underestimated the number of haplotypes at high diversity, and ShoRAH came
#' closest to the true number. VILOCA, which supersedes ShoRAH and uses the
#' per-base quality scores, recovered more mutations at higher precision than
#' ShoRAH on short reads and was far ahead of every other method on PacBio
#' and Oxford Nanopore data, so it is the recommendation for long reads and
#' when the goal is counting or finding rare haplotypes.
#'
#' The cut-offs that turn the paper's mutation-rate scenarios into
#' read-based diversity (pi) are provisional and are arguments so they can be
#' calibrated. VILOCA was not part of Eliseev et al. (2020), so its place in
#' the ordering rests on its own benchmark.
#'
#' @param diversity A [read_diversity()] result or a number (pi).
#' @param goal `"accuracy"` (default) for the most reliable haplotype
#'   sequences and frequencies, or `"count"` to recover as many haplotypes as
#'   possible.
#' @param reads `"short"` (default) for Illumina data, or `"long"` for PacBio
#'   or Oxford Nanopore data.
#' @param thresholds Named numeric vector with `low` and `high` pi cut-offs.
#' @param available Callers that are installed; defaults to those found.
#' @return A list with `caller`, `level`, `pi`, `reason`, and `fallback`
#'   (the other installed callers in order of preference, which
#'   [call_haplotypes()] tries in turn if the first one fails).
#' @references Eliseev A, Gibson KM, et al. (2020) Evaluation of haplotype
#'   callers for next-generation sequencing of viruses. Infection, Genetics
#'   and Evolution 82:104277.
#'
#'   Fuhrmann L, Langer B, Topolsky I, Beerenwinkel N (2024) VILOCA:
#'   sequencing quality-aware viral haplotype reconstruction and mutation
#'   calling for short-read and long-read data. NAR Genomics and
#'   Bioinformatics 6:lqae152.
#' @export
recommend_caller <- function(diversity, goal = c("accuracy", "count"),
                             reads = c("short", "long"),
                             thresholds = c(low = 0.005, high = 0.05),
                             available = available_callers()) {
  goal <- match.arg(goal)
  reads <- match.arg(reads)
  pi <- if (inherits(diversity, "read_diversity")) diversity$pi else diversity
  level <- if (is.na(pi)) "unknown" else if (pi < thresholds[["low"]]) "low"
           else if (pi <= thresholds[["high"]]) "moderate" else "high"
  # CliqueSNV comes before PredictHaplo at every diversity level even though
  # Eliseev et al. (2020) put PredictHaplo first, because PredictHaplo 2.1.4
  # crashes on most amplicon-sized samples; see
  # inst/validation/reads_to_network/RESULTS.md. It stays in the order, so a
  # build of it that works is still used when CliqueSNV is not installed.
  pref <- switch(
    level,
    low = c("cliquesnv", "predicthaplo", "viloca", "shorah"),
    moderate = c("cliquesnv", "predicthaplo", "viloca", "shorah"),
    high = c("cliquesnv", "predicthaplo", "viloca", "shorah"),
    unknown = c("cliquesnv", "predicthaplo", "viloca", "shorah"))
  if (goal == "count") pref <- c("viloca", "shorah", setdiff(pref, c("viloca", "shorah")))
  if (reads == "long") pref <- c("viloca", setdiff(pref, "viloca"))
  pick <- pref[pref %in% available]
  caller <- if (length(pick)) pick[1] else pref[1]
  reason <- switch(
    level,
    low = "low diversity: CliqueSNV was most accurate in Eliseev et al. (2020)",
    moderate = "HIV-1-like diversity: PredictHaplo had the best precision, recall and UniFrac in Eliseev et al. (2020), CliqueSNV close behind, but PredictHaplo 2.1.4 crashes on most amplicon samples, so CliqueSNV is used first",
    high = "high diversity: every caller lost accuracy and underestimated haplotype numbers in Eliseev et al. (2020); treat results with caution",
    unknown = "diversity unknown; using the most reliable caller")
  if (goal == "count") {
    reason <- paste0(reason, "; goal is counting haplotypes, and VILOCA and ShoRAH came closest to the true number")
  }
  if (reads == "long") {
    reason <- paste0(reason, "; reads are long, and VILOCA is the only caller here benchmarked on PacBio and Nanopore data (Fuhrmann et al. 2024)")
  }
  if (!length(pick)) {
    reason <- paste0(reason, ". None of the callers is installed")
  } else if (pick[1] != pref[1]) {
    reason <- paste0(reason, ". The first choice (", pref[1],
                     ") is not installed, so using ", pick[1])
  }
  list(caller = caller, level = level, pi = pi, reason = reason,
       fallback = pick[-1])
}

#' Haplotype callers found on this computer
#'
#' CliqueSNV is a Java jar: set `options(tcsR.cliquesnv_jar = "/path/clique-snv.jar")`
#' or the `TCSR_CLIQUESNV_JAR` environment variable, or put a `cliquesnv`
#' launcher on the `PATH` (as Bioconda does). PredictHaplo, ShoRAH and VILOCA
#' are looked up on the `PATH`.
#'
#' @return Character vector of available caller names.
#' @export
available_callers <- function() {
  out <- character(0)
  if (nzchar(.cliquesnv_cmd()[1])) out <- c(out, "cliquesnv")
  if (nzchar(Sys.which("predicthaplo"))) out <- c(out, "predicthaplo")
  if (nzchar(Sys.which("shorah"))) out <- c(out, "shorah")
  if (nzchar(Sys.which("viloca"))) out <- c(out, "viloca")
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
#' ShoRAH and VILOCA reconstruct haplotypes window by window along the
#' genome. `window = "best"` keeps the single window with the most read
#' support, which gives one alignable set of haplotypes for [tcs()];
#' `window = "all"` returns every window, with its reference `start` and
#' `end`, for picking a region yourself (see [caller_windows()]).
#'
#' @param bam Sorted, indexed BAM file (see [map_reads()]).
#' @param reference Reference FASTA used for mapping.
#' @param caller `"auto"`, or one or more of `"cliquesnv"`, `"predicthaplo"`,
#'   `"shorah"` and `"viloca"`.
#' @param sample Sample name stored with the calls.
#' @param out_dir Working directory for caller output.
#' @param min_freq Minimum haplotype frequency to report.
#' @param threads Number of threads (CliqueSNV, VILOCA).
#' @param goal Passed to [recommend_caller()] when `caller = "auto"`.
#' @param reads `"short"` or `"long"`; passed to [recommend_caller()] when
#'   `caller = "auto"`, and sets VILOCA's default window size.
#' @param region Optional `c(start, end)` reference positions (1-based,
#'   inclusive) to reconstruct.
#' @param window `"best"` (default) or `"all"`, for the window-based callers
#'   (ShoRAH, VILOCA).
#' @param window_size VILOCA's window size (`-w`), roughly the read length
#'   and the length of the haplotypes produced. Defaults to 201 for short
#'   reads and 1000 for long reads.
#' @param insert_bed Optional BED file of amplicon inserts for VILOCA's
#'   primer tiling mode (`-z`); recommended when the primer scheme is known.
#' @param mode VILOCA inference mode: `"use_quality_scores"` (default),
#'   `"learn_error_params"` when the quality scores are not trustworthy, or
#'   `"shorah"`.
#' @return An `ngs_haplotypes` object (a data frame with `sample`,
#'   `haplotype`, `frequency`, `start`, `end`, `sequence`, `caller`), or a
#'   list of them when several callers are run.
#' @export
call_haplotypes <- function(bam, reference, caller = "auto",
                            sample = sub("\\.bam$", "", basename(bam)),
                            out_dir = file.path(tempdir(), sample),
                            min_freq = 0.01, threads = 1L,
                            goal = c("accuracy", "count"),
                            reads = c("short", "long"), region = NULL,
                            window = c("best", "all"), window_size = NULL,
                            insert_bed = NULL, mode = "use_quality_scores") {
  goal <- match.arg(goal)
  reads <- match.arg(reads)
  window <- match.arg(window)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  rec <- NULL
  if (identical(caller, "auto")) {
    rec <- recommend_caller(read_diversity(bam, reference), goal = goal,
                            reads = reads)
    message("Using ", rec$caller, ": ", rec$reason)
    caller <- rec$caller
  }
  caller <- match.arg(caller,
                      c("cliquesnv", "predicthaplo", "shorah", "viloca"),
                      several.ok = TRUE)
  if (is.null(window_size)) window_size <- if (reads == "long") 1000L else 201L
  run_one <- function(cl) {
    od <- file.path(out_dir, cl)
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    calls <- switch(
      cl,
      cliquesnv = .run_cliquesnv(bam, od, min_freq, threads, region),
      predicthaplo = .run_predicthaplo(bam, reference, od, region),
      shorah = .run_shorah(bam, reference, od, window),
      viloca = .run_viloca(bam, reference, od, region, window, window_size,
                           insert_bed, mode, threads))
    calls <- calls[calls$frequency >= min_freq, , drop = FALSE]
    if (!nrow(calls)) stop(cl, " reported no haplotype above min_freq = ",
                           min_freq, call. = FALSE)
    # frequencies are relative within a window, so renormalise window by window
    grp <- paste(calls$start, calls$end)
    calls$frequency <- unsplit(lapply(split(calls$frequency, grp),
                                     function(f) f / sum(f)), grp)
    calls$sample <- sample
    attr(calls, "recommendation") <- rec
    .as_ngs(calls)
  }
  if (!is.null(rec)) {
    # automatic choice: if the recommended caller fails (PredictHaplo 2.1.4
    # often crashes on amplicons of a few kb), try the next installed one
    tries <- c(caller, rec$fallback)
    for (i in seq_along(tries)) {
      out <- tryCatch(run_one(tries[i]), error = function(e) e)
      if (!inherits(out, "error")) {
        if (i > 1L) {
          attr(out, "recommendation")$caller <- tries[i]
          attr(out, "recommendation")$reason <- paste0(
            rec$reason, ". ", paste(tries[seq_len(i - 1L)], collapse = ", "),
            " failed, so used ", tries[i])
        }
        return(out)
      }
      if (i == length(tries)) stop(out)
      message(tries[i], " failed (", conditionMessage(out), "); trying ",
              tries[i + 1L])
    }
  }
  res <- lapply(caller, run_one)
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
  # PredictHaplo pairs mates by reading them one after the other, so it needs
  # the reads sorted by name; from a coordinate-sorted BAM it reads 0 reads
  # and crashes
  sam <- file.path(out_dir, "reads.sam")
  .run(st, c("sort", "-n", "-O", "sam", "-o", sam, bam))
  prefix <- file.path(out_dir, "ph_")
  args <- c("--sam", sam, "--reference", reference, "--prefix", prefix,
            "--visualization_level", 0, "--have_true_haplotypes", 0,
            "--true_haplotypes", "none", "--do_local_Analysis", 1)
  if (!is.null(region)) {
    args <- c(args, "--reconstruction_start", region[1],
              "--reconstruction_stop", region[2])
  }
  .run(ph, args)
  # one ph_global_<start>_<end>.fas per extension of the global
  # reconstruction; keep the widest, the full-length result
  fas <- list.files(out_dir, pattern = "^ph_global_[0-9]+_[0-9]+\\.fas$",
                    full.names = TRUE)
  if (!length(fas)) stop("PredictHaplo produced no haplotypes in ", out_dir)
  span <- vapply(regmatches(basename(fas), regexec("_([0-9]+)_([0-9]+)\\.fas$",
                                                   basename(fas))),
                 function(m) as.numeric(m[3]) - as.numeric(m[2]), 0)
  read_calls(fas[which.max(span)], "predicthaplo")
}

.run_shorah <- function(bam, reference, out_dir, window = "best") {
  sh <- .need_tool("shorah")
  .run(sh, c("amplicon", "-b", normalizePath(bam), "-f",
             normalizePath(reference)), wd = out_dir)
  sup <- .support_files(out_dir)
  if (!length(sup)) stop("ShoRAH produced no support file in ", out_dir)
  read_calls(sup, "shorah", window = window)
}

.run_viloca <- function(bam, reference, out_dir, region = NULL,
                        window = "best", window_size = 201L,
                        insert_bed = NULL, mode = "use_quality_scores",
                        threads = 1L) {
  vl <- .need_tool("viloca")
  mode <- match.arg(mode, c("use_quality_scores", "learn_error_params",
                            "shorah"))
  args <- c("run", "-b", normalizePath(bam), "-f", normalizePath(reference),
            "-w", window_size, "--mode", mode, "-t", threads)
  if (!is.null(insert_bed)) {
    args <- c(args, "-z", normalizePath(insert_bed))
  }
  if (!is.null(region)) {
    args <- c(args, "-r", sprintf("%s:%d-%d", .reference_name(reference),
                                  region[1], region[2]))
  }
  # VILOCA's multi-process window step (b2w) can lose a race on the BAM file
  # and stop with "b2w run not successful"; it succeeds on a second try, and
  # always single-threaded, so retry once as is and then with one thread
  tries <- c(threads, threads, 1L)
  for (i in seq_along(tries)) {
    args[which(args == "-t") + 1L] <- tries[i]
    ok <- tryCatch({ .run(vl, args, wd = out_dir); TRUE },
                   error = function(e) {
                     if (i == length(tries)) stop(e)
                     message("VILOCA failed (", conditionMessage(e),
                             "); retrying with ", tries[i + 1L], " thread(s)")
                     FALSE
                   })
    if (ok) break
  }
  sup <- .support_files(out_dir)
  if (!length(sup)) stop("VILOCA produced no haplotypes in ", out_dir)
  read_calls(sup, "viloca", window = window)
}

# first sequence name in a FASTA, as VILOCA's -r needs chrom:start-stop
.reference_name <- function(reference) {
  hdr <- grep("^>", readLines(reference, warn = FALSE), value = TRUE)
  if (!length(hdr)) stop("no FASTA records in ", reference, call. = FALSE)
  sub("\\s.*$", "", sub("^>", "", hdr[1]))
}

# per-window haplotype files written by ShoRAH and VILOCA
.support_files <- function(out_dir) {
  list.files(out_dir, pattern = "reads-support\\.fas$", full.names = TRUE,
             recursive = TRUE)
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
#' * `"shorah"` and `"viloca"`: `w-<chrom>-<start>-<end>.reads-support.fas`
#'   window files, which share one format; haplotypes with posterior at least
#'   `min_posterior` are kept, weighted by `ave_reads`. Both callers write one
#'   such file per window, so `file` may also be several files or the output
#'   directory to search (VILOCA puts them in `haplotypes/`), and `window`
#'   says which windows to keep.
#' * `"fasta"`: any FASTA whose headers end in a frequency or count,
#'   e.g. `>hap1_0.25`, `>hap1_25%`, `>hap1 freq=0.25` or `>hap1;size=120`.
#'
#' @param file Output file, or for the window-based callers several files or
#'   a directory holding them.
#' @param caller One of the formats above.
#' @param min_posterior ShoRAH and VILOCA posterior threshold.
#' @param window With several window files, `"best"` (default) keeps only the
#'   window with the most read support, and `"all"` keeps every window.
#' @param sample Sample name; defaults to the first file's name.
#' @return An `ngs_haplotypes` data frame.
#' @export
read_calls <- function(file, caller = c("cliquesnv", "predicthaplo", "shorah",
                                        "viloca", "fasta"),
                       min_posterior = 0.9, window = c("best", "all"),
                       sample = NULL) {
  caller <- match.arg(caller)
  window <- match.arg(window)
  if (length(file) == 1L && dir.exists(file)) {
    file <- .support_files(file)
    if (!length(file)) {
      stop("no '*.reads-support.fas' window files found", call. = FALSE)
    }
  }
  if (is.null(sample)) sample <- sub("\\.[^.]*$", "", basename(file[1]))
  if (length(file) > 1L) {
    return(.read_window_calls(file, caller, min_posterior, window, sample))
  }
  .read_calls_one(file, caller, min_posterior, sample)
}

# haplotypes from the windows of a ShoRAH or VILOCA run
.read_window_calls <- function(files, caller, min_posterior, window, sample) {
  parts <- lapply(files, .read_calls_one, caller = caller,
                  min_posterior = min_posterior, sample = sample)
  keep <- vapply(parts, nrow, 1L) > 0L
  support <- vapply(parts, function(p) attr(p, "support"), 0)[keep]
  parts <- parts[keep]
  if (!length(parts)) {
    stop("no haplotype passed min_posterior = ", min_posterior, " in any of ",
         length(files), " windows", call. = FALSE)
  }
  if (window == "best") {
    best <- parts[[which.max(support)]]
    if (length(parts) > 1L) {
      message("Kept the window ", best$start[1], "-", best$end[1], " of ",
              length(parts), " (most read support); use window = \"all\" ",
              "for every window")
    }
    return(best)
  }
  out <- do.call(rbind, lapply(parts, as.data.frame))
  out <- out[order(out$start, out$end), , drop = FALSE]
  idx <- stats::ave(seq_len(nrow(out)), paste(out$start, out$end),
                    FUN = seq_along)
  out$haplotype <- make.unique(sprintf("%s_%s_h%d", sample, out$start, idx))
  .as_ngs(out)
}

.read_calls_one <- function(file, caller, min_posterior, sample) {
  recs <- .read_fasta_records(file)
  hdr <- recs$header
  start <- NA_integer_
  end <- NA_integer_
  support <- NULL
  if (caller == "cliquesnv") {
    freq <- suppressWarnings(as.numeric(sub("^.*_", "", hdr)))
  } else if (caller == "predicthaplo") {
    freq <- as.numeric(sub(".*;Freq:\\s*([0-9.eE+-]+).*", "\\1", recs$comment))
    m <- regmatches(basename(file),
                    regexec("([0-9]+)_([0-9]+)\\.fas$", basename(file)))[[1]]
    if (length(m) == 3) { start <- as.integer(m[2]); end <- as.integer(m[3]) }
  } else if (caller == "shorah" || caller == "viloca") {
    post <- suppressWarnings(
      as.numeric(sub(".*posterior=([0-9.eE+-]+).*", "\\1", hdr)))
    ave <- suppressWarnings(
      as.numeric(sub(".*ave_reads=([0-9.eE+-]+).*", "\\1", hdr)))
    if (anyNA(post) || anyNA(ave)) {
      stop("could not read 'posterior=' and 'ave_reads=' from every header ",
           "in ", file, call. = FALSE)
    }
    keep <- post >= min_posterior
    recs <- recs[keep, , drop = FALSE]
    freq <- ave[keep]
    support <- sum(ave[keep])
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
  if (is.null(support)) support <- sum(freq)
  out <- data.frame(
    sample = rep(sample, length(freq)),
    haplotype = sprintf("%s_h%d", sample, seq_along(freq)),
    frequency = if (length(freq)) freq / sum(freq) else numeric(0),
    start = rep(start, length(freq)), end = rep(end, length(freq)),
    sequence = toupper(recs$sequence),
    caller = rep(caller, length(freq)),
    stringsAsFactors = FALSE)
  out <- .as_ngs(out)
  attr(out, "support") <- support
  out
}

#' Windows of a ShoRAH or VILOCA run
#'
#' Lists the per-window haplotype files a window-based caller wrote, with the
#' reference region each covers and its read support, so a window can be
#' chosen before reading the calls with [read_calls()].
#'
#' @param dir Output directory of the run, or the window files themselves.
#' @param caller `"viloca"` (default) or `"shorah"`; they share a format.
#' @param min_posterior Posterior threshold, as in [read_calls()].
#' @return A data frame with `file`, `start`, `end`, `haplotypes` and
#'   `reads`, ordered by reference position.
#' @export
caller_windows <- function(dir, caller = c("viloca", "shorah"),
                           min_posterior = 0.9) {
  caller <- match.arg(caller)
  files <- if (length(dir) == 1L && dir.exists(dir)) .support_files(dir) else dir
  if (!length(files)) {
    stop("no '*.reads-support.fas' window files found", call. = FALSE)
  }
  parts <- lapply(files, .read_calls_one, caller = caller,
                  min_posterior = min_posterior, sample = "w")
  out <- data.frame(
    file = files,
    start = vapply(parts, function(p) p$start[1], 1L),
    end = vapply(parts, function(p) p$end[1], 1L),
    haplotypes = vapply(parts, nrow, 1L),
    reads = vapply(parts, function(p) attr(p, "support"), 0),
    stringsAsFactors = FALSE)
  out[order(out$start, out$end), , drop = FALSE]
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
