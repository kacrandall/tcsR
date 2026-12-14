#' Genotype-phenotype association with deepBreaks
#'
#' Runs deepBreaks (Baghbanzadeh et al.), a machine-learning method that
#' fits a panel of models to predict a phenotype from the aligned
#' sequences, keeps the best models by cross-validation, and ranks the
#' alignment positions by their importance in those models. Collinear
#' positions are grouped, so a group of sites that always change together
#' (for example on one branch of the network) is reported once. This
#' complements the cladogram-based tests ([nested_anova()], [tree_scan()]):
#' it points to sites rather than branches and needs no network.
#'
#' Each sequence is one observation with the phenotype of its sample. A
#' numeric phenotype is analysed by regression and a categorical one by
#' classification (`type = "auto"`). Columns with more than `gap` missing
#' or gap characters are dropped before the run, and the results are
#' mapped back to the original alignment columns.
#'
#' deepBreaks is a Python program. Install it with
#' `pip install deepBreaks "pandas<2.3" "scikit-learn<1.6"` (current
#' releases of pandas and scikit-learn break deepBreaks 1.1.2), and make the
#' `deepBreaks` command visible on the `PATH` or set
#' `options(tcsR.deepbreaks = "/path/to/deepBreaks")`.
#'
#' @param net A `tcs_network` (or `tcs_input`) with metadata.
#' @param phenotype Metadata column with the phenotype.
#' @param type `"auto"`, `"reg"` (regression) or `"cl"` (classification).
#' @param seqtype `"nu"` (nucleotides) or `"aa"` (amino acids).
#' @param cv Number of cross-validation folds (or, below 1, the test
#'   fraction of a train/test split).
#' @param gap Drop alignment columns with more than this fraction missing.
#' @param tune Tune the top models (slower).
#' @param top_models Number of top models whose importances are averaged.
#' @param args Further command-line arguments for deepBreaks, as a character
#'   vector (for example `c("--ult_rare", "0.05")`).
#' @param out_dir Directory for the input files and the deepBreaks report.
#' @return A list of class `deepbreaks_result` with `sites` (one row per
#'   alignment column kept: `site`, mean importance and the importance in
#'   each top model), `features` (one row per site-by-allele feature, with
#'   its univariate `p_value`, importances and collinear `group`), `models`
#'   (cross-validation performance of every model tried) and `report_dir`
#'   (the full deepBreaks report, with its plots).
#' @references Baghbanzadeh M, et al. (2025) deepBreaks: a machine learning
#'   tool for identifying and prioritizing genotype-phenotype associations.
#'   Scientific Reports.
#'   doi:10.1038/s41598-025-25580-6
#' @export
deepbreaks_test <- function(net, phenotype, type = c("auto", "reg", "cl"),
                            seqtype = c("nu", "aa"), cv = 10, gap = 0.7,
                            tune = FALSE, top_models = 5, args = character(),
                            out_dir = file.path(tempdir(), "deepbreaks")) {
  type <- match.arg(type)
  seqtype <- match.arg(seqtype)
  exe <- getOption("tcsR.deepbreaks", "")
  if (!nzchar(exe)) exe <- Sys.which("deepBreaks")
  if (!nzchar(exe)) {
    stop("deepBreaks was not found. Install it with ",
         "`pip install deepBreaks \"pandas<2.3\" \"scikit-learn<1.6\"` ",
         "and put it on the PATH, or set options(tcsR.deepbreaks = ...).",
         call. = FALSE)
  }
  d <- .stats_data(net)
  aln <- toupper(d$aln)
  ids <- make.unique(rownames(aln))
  y <- .sequence_meta(d$samples, d$metadata, phenotype)
  ok <- !is.na(y)
  if (sum(ok) < 4) stop("too few sequences with a value for '", phenotype, "'")
  aln <- aln[ok, , drop = FALSE]; ids <- ids[ok]; y <- y[ok]
  if (type == "auto") type <- if (is.numeric(y) && length(unique(y)) > 5) "reg" else "cl"
  missing <- if (seqtype == "nu") !aln %in% c("A", "C", "G", "T") else
    aln %in% c("-", "?", "X", "B", "Z", "J")
  dim(missing) <- dim(aln)
  keep <- which(colMeans(missing) <= gap)
  if (!length(keep)) stop("no alignment column passes the `gap` filter")

  out_dir <- normalizePath(out_dir, mustWork = FALSE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (grepl(".", basename(out_dir), fixed = TRUE)) {
    stop("`out_dir` must not contain '.' in its name (deepBreaks names its ",
         "report from the file name)")
  }
  writeLines(paste0(">", ids, "\n",
                    apply(aln[, keep, drop = FALSE], 1, paste, collapse = "")),
             file.path(out_dir, "sequences.fasta"))
  utils::write.csv(data.frame(row.names = ids, phenotype = y),
                   file.path(out_dir, "metadata.csv"))
  old <- list.files(out_dir, pattern = "^sequences_phenotype_")
  cmd <- c("--seqfile", "sequences.fasta", "--seqtype", seqtype,
           "--meta_data", "metadata.csv", "--metavar", "phenotype",
           "--anatype", type, "--gap", "0", "--cv", cv,
           "--top_models", top_models, if (tune) "--tune", args)
  .run(exe, cmd, stdout = file.path(out_dir, "deepbreaks.log"), wd = out_dir)
  rep <- setdiff(list.files(out_dir, pattern = "^sequences_phenotype_"), old)
  if (!length(rep)) stop("deepBreaks did not write a report in ", out_dir)
  res <- read_deepbreaks(file.path(out_dir, utils::tail(sort(rep), 1)),
                         sites = keep)
  res$phenotype <- phenotype
  res$type <- type
  res
}

#' Read a deepBreaks report
#'
#' @param dir A deepBreaks report directory.
#' @param sites Optional alignment column of each position deepBreaks saw
#'   (deepBreaks numbers the positions it keeps from 1).
#' @return A `deepbreaks_result` (see [deepbreaks_test()]).
#' @export
read_deepbreaks <- function(dir, sites = NULL) {
  f <- function(x) file.path(dir, x)
  if (!file.exists(f("importance_report.csv"))) {
    stop("no importance_report.csv in ", dir)
  }
  map <- function(p) if (is.null(sites)) p else sites[p]
  imp <- utils::read.csv(f("importance_report.csv"), check.names = FALSE)
  names(imp)[1] <- "position"
  imp$site <- map(imp$position)
  imp <- imp[order(-imp$mean), c("site", "mean",
                                 setdiff(names(imp), c("position", "site", "mean")))]
  names(imp)[2] <- "importance"
  feat <- NULL
  if (file.exists(f("pvalue_importance_report.csv"))) {
    feat <- utils::read.csv(f("pvalue_importance_report.csv"), check.names = FALSE)
    pos <- as.integer(sub("^p([0-9]+)_.*", "\\1", feat$feature))
    feat$site <- map(pos)
    feat$allele <- sub("^p[0-9]+_", "", feat$feature)
    grp <- .read_groups(f("grouped_features.txt"))
    feat$group <- unname(grp[feat$feature])
    feat$group[is.na(feat$group)] <- feat$feature[is.na(feat$group)]
    feat <- feat[order(-feat$mean), c("feature", "site", "allele", "p_value",
                                      "score", "mean", "group",
                                      setdiff(names(feat), c("feature", "site", "allele", "p_value",
                                                             "score", "mean", "group")))]
    names(feat)[names(feat) == "mean"] <- "importance"
    # name groups G1, G2, ... by rank (deepBreaks names them by a feature)
    feat$group <- paste0("G", match(feat$group, unique(feat$group)))
    # relabel features with alignment columns
    feat$feature <- paste(feat$site, feat$allele, sep = "_")
    rownames(feat) <- NULL
  }
  models <- if (file.exists(f("model_report.csv")))
    utils::read.csv(f("model_report.csv"), check.names = FALSE, row.names = 1)
  rownames(imp) <- NULL
  structure(list(sites = imp, features = feat, models = models,
                 report_dir = dir),
            class = "deepbreaks_result")
}

# grouped_features.txt: "p11_G: ['p12_T', 'p26_T', ...]" -> feature -> lead
.read_groups <- function(file) {
  if (!file.exists(file)) return(character())
  out <- character()
  for (ln in readLines(file, warn = FALSE)) {
    if (!grepl(":", ln, fixed = TRUE)) next
    lead <- trimws(sub(":.*", "", ln))
    mem <- regmatches(ln, gregexpr("'[^']+'", ln))[[1]]
    mem <- gsub("'", "", mem)
    out[c(lead, mem)] <- lead
  }
  out
}

#' @export
print.deepbreaks_result <- function(x, n = 10, ...) {
  cat("deepBreaks genotype-phenotype association",
      if (!is.null(x$phenotype)) sprintf("(%s, %s)", x$phenotype,
                                         if (identical(x$type, "reg")) "regression" else "classification"),
      "\n")
  if (!is.null(x$models)) {
    cat("\nBest models (cross-validation):\n")
    print(utils::head(signif(x$models, 3), 5))
  }
  if (!is.null(x$features)) {
    cat(sprintf("\nTop %d groups of collinear features (top feature, as site_allele):\n", n))
    ft <- x$features[!duplicated(x$features$group), ]
    ft$n_in_group <- as.vector(table(x$features$group)[ft$group])
    ft <- utils::head(ft[, c("group", "feature", "p_value",
                             "importance", "n_in_group")], n)
    ft$p_value <- signif(ft$p_value, 3)
    ft$importance <- round(ft$importance, 3)
    print(ft, row.names = FALSE)
  }
  cat("\nFull report:", x$report_dir, "\n")
  invisible(x)
}
