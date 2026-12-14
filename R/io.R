#' Read an aligned sequence file (FASTA or NEXUS)
#'
#' Reads aligned DNA sequences into a character matrix with one row per
#' sequence and one column per site. Two formats are accepted:
#'
#' * **FASTA** (`.fasta`, `.fas`, `.fa`, `.fna`): sequences must already be
#'   aligned (equal length).
#' * **NEXUS** (`.nex`, `.nexus`, `.nxs`): the `DATA` or `CHARACTERS` block is
#'   read. Sequential and interleaved matrices, quoted taxon names, comments,
#'   and the `MISSING`, `GAP` and `MATCHCHAR` format symbols are supported.
#'
#' With `format = "auto"` the format is taken from the file extension, or
#' from the contents (`#NEXUS` on the first line) if the extension is not
#' recognised.
#'
#' @param file Path to the alignment file.
#' @param format `"auto"`, `"fasta"` or `"nexus"`.
#' @param align If `TRUE` and the sequences are not aligned (different
#'   lengths), align them with MAFFT, which must be installed. If `FALSE`
#'   (default), unaligned sequences are an error.
#' @return A character matrix of upper-case bases; row names are the sequence
#'   labels.
#' @export
#' @examples
#' f <- system.file("extdata", "toy.fasta", package = "tcsR")
#' aln <- read_alignment(f)
#' dim(aln)
#' nx <- system.file("extdata", "toy.nex", package = "tcsR")
#' identical(read_alignment(nx), aln)
read_alignment <- function(file, format = c("auto", "fasta", "nexus"),
                           align = FALSE) {
  format <- match.arg(format)
  if (!file.exists(file)) stop("file not found: ", file)
  if (format == "auto") format <- .detect_format(file)
  switch(format, fasta = .read_fasta(file, align = align),
         nexus = .read_nexus(file))
}

.detect_format <- function(file) {
  ext <- tolower(sub(".*\\.", "", basename(file)))
  if (ext %in% c("nex", "nexus", "nxs")) return("nexus")
  if (ext %in% c("fasta", "fas", "fa", "fna")) return("fasta")
  first <- trimws(readLines(file, n = 1L, warn = FALSE))
  if (length(first) && toupper(first) == "#NEXUS") return("nexus")
  if (length(first) && startsWith(first, ">")) return("fasta")
  stop("cannot tell the format of ", file,
       ": use an aligned FASTA (.fasta) or NEXUS (.nex) file")
}

.read_fasta <- function(file, align = FALSE) {
  lines <- readLines(file, warn = FALSE)
  if (length(lines) && grepl("^\\s*#NEXUS", lines[1], ignore.case = TRUE)) {
    return(.read_nexus(file))
  }
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  hdr <- startsWith(lines, ">")
  if (!any(hdr)) stop("no FASTA headers ('>') found in ", file)
  ids <- sub("^>\\s*", "", lines[hdr])
  ids <- sub("\\s.*$", "", ids)
  grp <- cumsum(hdr)
  seqs <- vapply(split(lines[!hdr], grp[!hdr]), paste, character(1),
                 collapse = "")
  seqs <- stats::setNames(seqs, ids)
  if (length(unique(nchar(seqs))) > 1L) {
    if (!align) {
      stop("sequences in ", basename(file), " are not aligned (lengths ",
           paste(range(nchar(seqs)), collapse = "-"), "). Align them first, ",
           "or use align = TRUE to align with MAFFT.", call. = FALSE)
    }
    message("Aligning ", length(seqs), " sequences with MAFFT")
    seqs <- .mafft(seqs)
  }
  as_alignment(seqs)
}

.read_nexus <- function(file) {
  txt <- paste(readLines(file, warn = FALSE), collapse = "\n")
  if (!grepl("^\\s*#NEXUS", txt, ignore.case = TRUE)) {
    stop(file, " does not start with #NEXUS")
  }
  # Strip comments [ ... ] (including nested ones).
  repeat {
    new <- gsub("\\[[^][]*\\]", "", txt)
    if (identical(new, txt)) break
    txt <- new
  }
  m <- regexpr("(?is)begin\\s+(data|characters)\\s*;.*?\\bend(block)?\\s*;",
               txt, perl = TRUE)
  if (m < 0) stop("no DATA or CHARACTERS block found in ", file)
  block <- regmatches(txt, m)

  opt <- function(key, default) {
    r <- regmatches(block, regexec(paste0("(?i)\\b", key,
                                          "\\s*=\\s*(\\S)"), block,
                                   perl = TRUE))[[1]]
    if (length(r) == 2) r[2] else default
  }
  num <- function(key) {
    r <- regmatches(block, regexec(paste0("(?i)\\b", key,
                                          "\\s*=\\s*([0-9]+)"), block,
                                   perl = TRUE))[[1]]
    if (length(r) == 2) as.integer(r[2]) else NA_integer_
  }
  missing_sym <- opt("missing", "?")
  gap_sym <- opt("gap", "-")
  match_sym <- opt("matchchar", NA)
  nchar_decl <- num("nchar")
  dtype <- tolower(opt("datatype", "d"))
  if (!dtype %in% c("d", "n", "r")) {
    stop("only DNA/nucleotide NEXUS data are supported (DATATYPE=DNA)")
  }
  interleaved <- grepl("(?i)\\binterleave(\\s*=\\s*yes)?\\b", block,
                       perl = TRUE) &&
    !grepl("(?i)\\binterleave\\s*=\\s*no\\b", block, perl = TRUE)

  mm <- regexpr("(?is)\\bmatrix\\b(.*?);", block, perl = TRUE)
  if (mm < 0) stop("no MATRIX found in ", file)
  mat <- sub("(?is)^matrix", "", regmatches(block, mm), perl = TRUE)
  mat <- sub(";\\s*$", "", mat)
  lines <- trimws(strsplit(mat, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]

  # Split a line into (name, rest), honouring 'quoted names'.
  split_line <- function(l) {
    if (startsWith(l, "'")) {
      ch <- strsplit(l, "", fixed = TRUE)[[1]]
      i <- 2L
      while (i <= length(ch)) {
        if (ch[i] == "'") {
          if (i < length(ch) && ch[i + 1L] == "'") { i <- i + 2L; next }
          break
        }
        i <- i + 1L
      }
      nm <- gsub("''", "'", substr(l, 2L, i - 1L), fixed = TRUE)
      rest <- substring(l, i + 1L)
    } else {
      nm <- sub("\\s.*$", "", l)
      rest <- if (grepl("\\s", l)) sub("^\\S+\\s+", "", l) else ""
    }
    list(name = nm, seq = gsub("\\s", "", rest))
  }

  seqs <- character(0)
  if (interleaved || is.na(nchar_decl)) {
    for (l in lines) {
      p <- split_line(l)
      seqs[p$name] <- paste0(if (is.na(seqs[p$name])) "" else seqs[p$name],
                             p$seq)
    }
  } else {
    # Sequential: a taxon's sequence may wrap across lines.
    cur <- NULL
    for (l in lines) {
      if (is.null(cur) || nchar(seqs[cur]) >= nchar_decl) {
        p <- split_line(l)
        cur <- p$name
        seqs[cur] <- p$seq
      } else {
        seqs[cur] <- paste0(seqs[cur], gsub("\\s", "", l))
      }
    }
  }
  if (!length(seqs)) stop("empty MATRIX in ", file)
  if (!is.na(nchar_decl) && any(nchar(seqs) != nchar_decl)) {
    bad <- names(seqs)[nchar(seqs) != nchar_decl]
    stop("sequence length differs from NCHAR=", nchar_decl, " for: ",
         paste(utils::head(bad, 5), collapse = ", "))
  }
  aln <- do.call(rbind, strsplit(toupper(seqs), "", fixed = TRUE))
  rownames(aln) <- names(seqs)
  if (!is.na(match_sym)) {
    for (i in seq_len(nrow(aln))[-1]) {
      hit <- aln[i, ] == toupper(match_sym)
      aln[i, hit] <- aln[1, hit]
    }
  }
  aln[aln == toupper(missing_sym)] <- "?"
  aln[aln == toupper(gap_sym)] <- "-"
  as_alignment(aln)
}

#' Coerce sequences to an alignment matrix
#'
#' Accepts a named character vector of equal-length sequences, a character
#' matrix, or an `ape::DNAbin` object.
#'
#' @param x Sequences.
#' @return A character matrix (sequences in rows, sites in columns).
#' @export
as_alignment <- function(x) {
  if (inherits(x, "DNAbin")) {
    x <- toupper(as.character(as.matrix(x)))
  } else if (is.character(x) && is.null(dim(x))) {
    nm <- names(x)
    if (is.null(nm)) nm <- paste0("seq", seq_along(x))
    len <- nchar(x)
    if (length(unique(len)) != 1L) {
      stop("sequences are not aligned: lengths differ (",
           paste(range(len), collapse = "-"), ")")
    }
    x <- do.call(rbind, strsplit(toupper(x), "", fixed = TRUE))
    rownames(x) <- nm
  } else if (is.character(x) && is.matrix(x)) {
    x <- toupper(x)
    if (is.null(rownames(x))) rownames(x) <- paste0("seq", seq_len(nrow(x)))
  } else {
    stop("unsupported input: give an aligned FASTA or NEXUS file path, a named ",
         "character vector, a character matrix, or an ape DNAbin object")
  }
  if (anyDuplicated(rownames(x))) stop("sequence labels must be unique")
  x
}

# Bit-mask encoding: A=1 C=2 G=4 T=8, IUPAC codes as unions, gap=16 when gaps
# are a fifth state, 0 = missing.
.iupac <- c(A = 1L, C = 2L, G = 4L, T = 8L, U = 8L,
            R = 5L, Y = 10L, S = 6L, W = 9L, K = 12L, M = 3L,
            B = 14L, D = 13L, H = 11L, V = 7L, N = 0L, "?" = 0L)

.encode <- function(aln, gaps = "missing", ambiguity = "missing") {
  # match() rather than name indexing: no names vector the size of the
  # alignment (which costs gigabytes for whole genomes). Rows are encoded in
  # blocks so that temporary copies stay small.
  keys <- c(names(.iupac), tolower(names(.iupac)), "-", ".")
  vals <- c(unname(.iupac), unname(.iupac), rep(if (gaps == "fifth") 16L else 0L, 2L))
  if (ambiguity == "missing") vals[!vals %in% c(1L, 2L, 4L, 8L, 16L)] <- 0L
  vals <- as.integer(vals)
  out <- matrix(0L, nrow(aln), ncol(aln), dimnames = dimnames(aln))
  step <- max(1L, floor(5e6 / max(1L, ncol(aln))))
  for (from in seq(1L, max(1L, nrow(aln)), by = step)) {
    rows <- from:min(nrow(aln), from + step - 1L)
    if (!nrow(aln)) break
    blk <- aln[rows, , drop = FALSE]
    code <- vals[match(blk, keys)]
    if (anyNA(code)) {
      bad <- unique(blk[is.na(code)])
      stop("unrecognised character(s) in alignment: ", paste(bad, collapse = " "))
    }
    out[rows, ] <- code
  }
  out
}

.decode <- function(code) {
  lut <- c("N", "A", "C", "M", "G", "R", "S", "V", "T", "W", "Y", "H",
           "K", "D", "B", "N")
  out <- ifelse(code == 16L, "-", lut[(code %% 16L) + 1L])
  matrix(out, nrow = nrow(code))
}
