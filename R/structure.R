#' Population structure statistics
#'
#' Statistics comparing groups of sequences defined by a metadata column
#' (for example sampling location), each with a permutation test in which
#' sequences are shuffled among groups:
#'
#' * `amova_test()`: analysis of molecular variance (Excoffier, Smouse and
#'   Quattro 1992) with numbers of pairwise differences as distances, giving
#'   variance components and Phi_ST.
#' * `pairwise_fst()`: for every pair of groups, Hudson, Slatkin and
#'   Maddison's (1992) F_ST = 1 - pi_within / pi_between, and Phi_ST from a
#'   two-group AMOVA.
#' * `snn_test()`: Hudson's (2000) nearest-neighbour statistic Snn, the mean
#'   fraction of each sequence's nearest neighbours that come from its own
#'   group. It works well with small samples and many haplotypes.
#'
#' Sequences are weighted by their counts. NGS frequency weights are not
#' counts, so these functions need aligned sequences (Option 1) or calls with
#' read-count weights.
#'
#' @param x A `tcs_network`, `tcs_input` or aligned sequences.
#' @param by Metadata column (or `"sample"`) defining the groups.
#' @param B Number of permutations.
#' @param seed Random seed.
#' @return `amova_test()`: a list with the AMOVA `table`, `phi_st` and
#'   `p_value`. `pairwise_fst()`: a data frame with one row per pair.
#'   `snn_test()`: a list with `snn` and `p_value`.
#' @references
#' Excoffier L, Smouse PE, Quattro JM (1992) Genetics 131:479-491.
#' Hudson RR, Slatkin M, Maddison WP (1992) Genetics 132:583-589.
#' Hudson RR (2000) Genetics 155:2011-2014.
#' @name population_structure
#' @export
amova_test <- function(x, by, B = 999, seed = 1) {
  d <- .structure_data(x, by)
  set.seed(seed)
  obs <- .amova(d$D, d$g)
  perm <- vapply(seq_len(B), function(b) .amova(d$D, sample(d$g))$phi, 0)
  tab <- data.frame(
    source = c("Among groups", "Within groups", "Total"),
    df = c(obs$df_a, obs$df_w, obs$df_a + obs$df_w),
    SSD = c(obs$ssd_a, obs$ssd_w, obs$ssd_a + obs$ssd_w),
    MSD = c(obs$ssd_a / obs$df_a, obs$ssd_w / obs$df_w, NA),
    sigma2 = c(obs$sa, obs$sw, obs$sa + obs$sw),
    percent = 100 * c(obs$sa, obs$sw, obs$sa + obs$sw) / (obs$sa + obs$sw))
  list(table = tab, phi_st = obs$phi,
       p_value = (sum(perm >= obs$phi - 1e-12) + 1) / (B + 1))
}

#' @rdname population_structure
#' @export
pairwise_fst <- function(x, by, B = 999, seed = 1) {
  d <- .structure_data(x, by)
  set.seed(seed)
  lv <- sort(unique(d$g))
  out <- list()
  for (i in seq_along(lv)[-length(lv)]) for (j in (i + 1):length(lv)) {
    k <- d$g %in% lv[c(i, j)]
    Dk <- d$D[k, k]; gk <- d$g[k]
    f <- .hudson_fst(Dk, gk)
    ph <- .amova(Dk, gk)$phi
    pf <- pp <- numeric(B)
    for (b in seq_len(B)) {
      s <- sample(gk)
      pf[b] <- .hudson_fst(Dk, s)
      pp[b] <- .amova(Dk, s)$phi
    }
    out[[length(out) + 1L]] <- data.frame(
      group1 = lv[i], group2 = lv[j], n1 = sum(gk == lv[i]),
      n2 = sum(gk == lv[j]), fst = f,
      fst_p = (sum(pf >= f - 1e-12) + 1) / (B + 1),
      phi_st = ph, phi_st_p = (sum(pp >= ph - 1e-12) + 1) / (B + 1))
  }
  do.call(rbind, out)
}

#' @rdname population_structure
#' @export
snn_test <- function(x, by, B = 999, seed = 1) {
  d <- .structure_data(x, by)
  set.seed(seed)
  D <- d$D
  diag(D) <- Inf
  nn <- lapply(seq_len(nrow(D)), function(i) which(D[i, ] == min(D[i, ])))
  snn <- function(g) mean(vapply(seq_along(nn), function(i)
    mean(g[nn[[i]]] == g[i]), 0))
  obs <- snn(d$g)
  perm <- vapply(seq_len(B), function(b) snn(sample(d$g)), 0)
  list(snn = obs, p_value = (sum(perm >= obs - 1e-12) + 1) / (B + 1))
}

# Sequence-level distance matrix (complete deletion) and group labels,
# with sequences replicated by integer weights.
.structure_data <- function(x, by) {
  d <- .stats_data(x)
  w <- d$weights
  if (any(abs(w - round(w)) > 1e-8)) {
    stop("population structure statistics need sequence counts; NGS ",
         "frequency weights are not counts (use weight = 'reads' or Option 1)",
         call. = FALSE)
  }
  g <- .sequence_meta(d$samples, d$metadata, by)
  ok <- !is.na(g) & w > 0
  idx <- rep(which(ok), round(w[ok]))
  code <- .encode(d$aln[idx, , drop = FALSE], gaps = "fifth",
                  ambiguity = "missing")
  code[code == 16L] <- 0L
  code <- code[, colSums(code == 0L) == 0L, drop = FALSE]
  g <- as.character(g[idx])
  if (length(unique(g)) < 2) stop("need at least two groups in '", by, "'")
  list(D = .pairwise_diff(code), g = g)
}

.amova <- function(D, g) {
  N <- length(g)
  lv <- unique(g)
  P <- length(lv)
  ssd_t <- sum(D) / (2 * N)
  ssd_w <- sum(vapply(lv, function(l) {
    i <- g == l
    sum(D[i, i]) / (2 * sum(i))
  }, 0))
  ssd_a <- ssd_t - ssd_w
  df_a <- P - 1; df_w <- N - P
  np <- as.numeric(table(g))
  n0 <- (N - sum(np^2) / N) / df_a
  sw <- ssd_w / df_w
  sa <- (ssd_a / df_a - sw) / n0
  list(ssd_a = ssd_a, ssd_w = ssd_w, df_a = df_a, df_w = df_w,
       sa = sa, sw = sw, phi = sa / (sa + sw))
}

.hudson_fst <- function(D, g) {
  lv <- unique(g)
  a <- g == lv[1]; b <- !a
  within <- function(i) {
    m <- sum(i)
    if (m < 2) return(NA_real_)
    sum(D[i, i]) / (m * (m - 1))
  }
  hw <- mean(c(within(a), within(b)), na.rm = TRUE)
  hb <- mean(D[a, b])
  if (hb == 0) return(0)
  1 - hw / hb
}

#' Mismatch distribution
#'
#' The distribution of the number of differences between all pairs of
#' sequences, with Harpending's (1994) raggedness index. A smooth, unimodal
#' distribution suggests population expansion; a ragged, multimodal one
#' suggests a population at equilibrium. The expected distribution under
#' constant population size, P(i) = theta^i / (1 + theta)^(i + 1) with
#' theta = pi (Watterson 1975), is given for comparison.
#'
#' @param x A `tcs_network`, `tcs_input` or aligned sequences.
#' @param by Optional metadata column for one distribution per group.
#' @return A data frame with `group`, `differences`, `observed` (frequency
#'   of pairs), `expected_constant`, and the group's `raggedness` and `pi`.
#' @references Harpending HC (1994) Human Biology 66:591-600.
#'   Rogers AR, Harpending H (1992) Mol Biol Evol 9:552-569.
#' @export
mismatch_distribution <- function(x, by = NULL) {
  d <- .stats_data(x)
  grp <- if (is.null(by)) rep("all", nrow(d$aln)) else
    .sequence_meta(d$samples, d$metadata, by)
  out <- list()
  for (gv in unique(grp)) {
    i <- grp == gv
    code <- .encode(d$aln[i, , drop = FALSE], gaps = "fifth",
                    ambiguity = "missing")
    code[code == 16L] <- 0L
    code <- code[, colSums(code == 0L) == 0L, drop = FALSE]
    key <- apply(code, 1L, paste, collapse = ".")
    hap <- match(key, unique(key))
    cnt <- as.numeric(tapply(d$weights[i], hap, sum))
    H <- code[!duplicated(hap), , drop = FALSE]
    D <- if (nrow(H) > 1) .pairwise_diff(H) else matrix(0L, 1, 1)
    mm <- .mismatch_counts(cnt, D)
    f <- mm / sum(mm)
    k <- seq_along(f) - 1
    pi <- sum(k * f)
    out[[length(out) + 1L]] <- data.frame(
      group = gv, differences = k, observed = f,
      expected_constant = pi^k / (1 + pi)^(k + 1),
      raggedness = .raggedness(mm), pi = pi)
  }
  out <- do.call(rbind, out)
  if (!is.null(by)) names(out)[1] <- by
  class(out) <- c("mismatch", "data.frame")
  out
}

#' @export
plot.mismatch <- function(x, ...) {
  grp <- names(x)[1]
  p <- ggplot2::ggplot(as.data.frame(x), ggplot2::aes(x = .data$differences)) +
    ggplot2::geom_col(ggplot2::aes(y = .data$observed), fill = "#56B4E9",
                      width = 0.85) +
    ggplot2::geom_line(ggplot2::aes(y = .data$expected_constant),
                       colour = "#D55E00", linewidth = 0.7) +
    ggplot2::labs(x = "Pairwise differences", y = "Frequency of pairs",
                  caption = "Bars: observed. Line: expected under constant size.") +
    ggplot2::theme_minimal()
  if (length(unique(x[[grp]])) > 1) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", grp)),
                                 scales = "free")
  }
  p
}
