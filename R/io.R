#' Read a FASTA alignment
#'
#' Reads aligned DNA sequences from a FASTA file into a character matrix with
#' one row per sequence and one column per site.
#'
#' @param file Path to a FASTA file.
#' @return A character matrix of upper-case bases; row names are the sequence
#'   labels.
#' @export
#' @examples
#' f <- system.file("extdata", "toy.fasta", package = "tcsR")
#' aln <- read_alignment(f)
#' dim(aln)
read_alignment <- function(file) {
  lines <- readLines(file, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  hdr <- startsWith(lines, ">")
  if (!any(hdr)) stop("no FASTA headers ('>') found in ", file)
  ids <- sub("^>\\s*", "", lines[hdr])
  ids <- sub("\\s.*$", "", ids)
  grp <- cumsum(hdr)
  seqs <- vapply(split(lines[!hdr], grp[!hdr]), paste, character(1), collapse = "")
  as_alignment(stats::setNames(seqs, ids))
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
    stop("unsupported input: give a FASTA path to read_alignment(), a named ",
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
  code <- unname(.iupac[aln])
  code[aln == "-" | aln == "."] <- if (gaps == "fifth") 16L else 0L
  if (anyNA(code)) {
    bad <- unique(aln[is.na(code)])
    stop("unrecognised character(s) in alignment: ", paste(bad, collapse = " "))
  }
  if (ambiguity == "missing") {
    single <- code %in% c(1L, 2L, 4L, 8L, 16L)
    code[!single] <- 0L
  }
  matrix(as.integer(code), nrow = nrow(aln), dimnames = dimnames(aln))
}

.decode <- function(code) {
  lut <- c("N", "A", "C", "M", "G", "R", "S", "V", "T", "W", "Y", "H",
           "K", "D", "B", "N")
  out <- ifelse(code == 16L, "-", lut[(code %% 16L) + 1L])
  matrix(out, nrow = nrow(code))
}
