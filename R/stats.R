#' Genetic diversity summary statistics
#'
#' Computes standard sequence-diversity statistics, overall or for each group
#' of a metadata column:
#'
#' * `n`: number of sequences; `h`: number of haplotypes.
#' * `Hd`: haplotype (gene) diversity, Nei (1987) eq. 8.4, with its standard
#'   deviation.
#' * `S`: number of segregating sites.
#' * `theta_W`: Watterson's (1975) estimator, S / a1, per sequence and per
#'   site.
#' * `pi`: nucleotide diversity, Tajima's (1983) mean number of pairwise
#'   differences, per sequence and per site (Nei 1987 eq. 10.5), with its
#'   sampling standard deviation `pi_sd` / `pi_site_sd` (Nei 1987 eq. 10.7,
#'   from Nei and Tajima 1981; the "SD of Pi" that DnaSP reports).
#' * `tajima_D`: Tajima's (1989) D with its two-sided p-value from Tajima's
#'   beta distribution approximation. Dmax follows Tajima's separate
#'   formulas for even and odd n (pegas uses the odd-n formula for both, so
#'   p-values can differ slightly for even n).
#'
#' Sites with missing data or gaps in any sequence of the group are
#' excluded (complete deletion), so all statistics use the same sites.
#'
#' With NGS input, sequences are weighted by their within-sample frequency.
#' Frequencies are not counts, so `n` is not defined: `Hd` and `pi` are then
#' computed from frequencies alone (without the n/(n-1) correction), and
#' `theta_W` and `tajima_D` are reported only if `n` is given (for example the
#' number of reads or clones).
#'
#' @param x A `tcs_network`, `tcs_input`, or aligned sequences.
#' @param by Optional metadata column (or `"sample"`) to compute statistics
#'   for each group.
#' @param n For frequency-weighted data, the sample size to use for
#'   `theta_W` and `tajima_D`.
#' @param outgroup Label of an outgroup sequence, used to polarise mutations
#'   for Fay and Wu's H (the outgroup is removed from all other statistics).
#' @return A data frame with one row overall (and one per group with `by`).
#' @references
#' Nei M (1987) Molecular Evolutionary Genetics. Columbia University Press.
#' Nei M, Tajima F (1981) Genetics 97:145-163.
#' Tajima F (1983) Genetics 105:437-460. Tajima F (1989) Genetics 123:585-595.
#' Watterson GA (1975) Theoretical Population Biology 7:256-276.
#' @export
#' @examples
#' f <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
#' diversity_stats(f)
diversity_stats <- function(x, by = NULL, n = NULL, outgroup = NULL) {
  d <- .stats_data(x)
  og <- NULL
  if (!is.null(outgroup)) {
    if (!outgroup %in% rownames(d$aln)) stop("outgroup '", outgroup, "' not found")
    og <- d$aln[outgroup, ]
    keep <- rownames(d$aln) != outgroup
    d$aln <- d$aln[keep, , drop = FALSE]
    d$weights <- d$weights[keep]
    d$samples <- d$samples[keep, , drop = FALSE]
  }
  rows <- list(.div_one(d$aln, d$weights, n, "all", og))
  if (!is.null(by)) {
    grp <- .sequence_meta(d$samples, d$metadata, by)
    grp[is.na(grp)] <- "(missing)"
    for (gv in sort(unique(grp))) {
      i <- grp == gv
      rows[[length(rows) + 1L]] <- .div_one(d$aln[i, , drop = FALSE],
                                            d$weights[i], n, gv, og)
    }
    # private haplotypes: found in this group only
    hk <- .hap_keys(d$aln)
    for (r in seq_along(rows)[-1]) {
      gv <- rows[[r]]$group
      mine <- unique(hk[grp == gv]); other <- unique(hk[grp != gv])
      rows[[r]]$private_h <- sum(!mine %in% other)
    }
    rows[[1]]$private_h <- NA_integer_
  }
  out <- do.call(rbind, rows)
  if (!is.null(by)) names(out)[1] <- by
  rownames(out) <- NULL
  out
}

.stats_data <- function(x) {
  if (inherits(x, "tcs_network")) {
    return(list(aln = x$alignment, weights = x$samples$weight,
                samples = x$samples, metadata = x$metadata))
  }
  if (!inherits(x, "tcs_input")) x <- input_alignment(x)
  list(aln = x$alignment, weights = x$weights,
       samples = data.frame(sequence = rownames(x$alignment), sample = x$sample,
                            weight = x$weights, stringsAsFactors = FALSE),
       metadata = x$metadata)
}

.hap_keys <- function(aln) {
  code <- .encode(aln, gaps = "fifth", ambiguity = "missing")
  code[code == 16L] <- 0L
  code <- code[, colSums(code == 0L) == 0L, drop = FALSE]
  apply(code, 1L, paste, collapse = ".")
}

.div_one <- function(aln, w, n = NULL, label, outgroup = NULL) {
  code <- .encode(aln, gaps = "fifth", ambiguity = "missing")
  code[code == 16L] <- 0L                      # gaps: excluded like missing
  keep <- colSums(code == 0L) == 0L
  ogc <- NULL
  if (!is.null(outgroup)) {
    ogc <- .encode(matrix(outgroup, 1), gaps = "fifth", ambiguity = "missing")[1, ]
    ogc[ogc == 16L] <- 0L
    keep <- keep & ogc != 0L
    ogc <- ogc[keep]
  }
  L <- sum(keep)
  code <- code[, keep, drop = FALSE]
  key <- apply(code, 1L, paste, collapse = ".")
  hap <- match(key, unique(key))
  cnt <- as.numeric(tapply(w, hap, sum))
  H <- code[!duplicated(hap), , drop = FALSE]
  counts <- all(abs(w - round(w)) < 1e-8)
  N <- if (counts) sum(w) else if (!is.null(n)) n else NA_real_
  p <- cnt / sum(cnt)
  D <- if (nrow(H) > 1) .pairwise_diff(H) else matrix(0, 1, 1)
  S <- if (L) sum(apply(code, 2L, function(col) length(unique(col)) > 1L)) else 0L

  sp2 <- sum(p^2); sp3 <- sum(p^3)
  if (counts) {
    Hd <- N / (N - 1) * (1 - sp2)
    vHd <- 2 / (N * (N - 1)) * (2 * (N - 2) * (sp3 - sp2^2) + sp2 - sp2^2)
    pi <- sum(outer(cnt, cnt) * D) / (N * (N - 1))
    # Sampling variance of pi, Nei (1987) eq. 10.7 (Nei & Tajima 1981).
    s1 <- sum(outer(p, p) * D); s2 <- sum(outer(p, p) * D^2)
    s3 <- sum(p * (D %*% p)^2)
    vpi <- if (N >= 2) 2 / (N * (N - 1)) *
      (2 * (N - 2) * (s3 - s1^2) + s2 - s1^2) else NA_real_
  } else {
    Hd <- 1 - sp2
    vHd <- NA_real_
    pi <- sum(outer(p, p) * D)
    vpi <- NA_real_
  }
  thetaW <- tajD <- tajP <- NA_real_
  if (is.finite(N) && N >= 2) {
    a1 <- sum(1 / seq_len(N - 1))
    thetaW <- S / a1
    if (N >= 4 && S > 0) {
      a2 <- sum(1 / seq_len(N - 1)^2)
      b1 <- (N + 1) / (3 * (N - 1))
      b2 <- 2 * (N^2 + N + 3) / (9 * N * (N - 1))
      c1 <- b1 - 1 / a1
      c2 <- b2 - (N + 2) / (a1 * N) + a2 / a1^2
      e1 <- c1 / a1
      e2 <- c2 / (a1^2 + a2)
      tajD <- (pi - thetaW) / sqrt(e1 * S + e2 * S * (S - 1))
      tajP <- .tajima_p(tajD, N)
    }
  }
  # Fu's Fs, R2, mismatch raggedness, Fay & Wu's H need sequence counts.
  fuFs <- R2 <- rag <- faywuH <- NA_real_
  if (counts && N >= 2 && nrow(H) >= 1) {
    if (pi > 0) fuFs <- .fu_fs(round(N), nrow(H), pi)
    if (S > 0) R2 <- .r2(code, w, pi, S)
    rag <- .raggedness(.mismatch_counts(cnt, D))
    if (!is.null(ogc) && S > 0) faywuH <- .fay_wu_h(code, w, ogc, pi)
  }
  shannon <- -sum(p * log(p))
  data.frame(group = label, n = N, h = nrow(H), Hd = Hd,
             Hd_sd = sqrt(vHd), shannon = shannon,
             shannon_even = if (nrow(H) > 1) shannon / log(nrow(H)) else NA_real_,
             sites = L, S = S,
             theta_W = thetaW, theta_W_site = thetaW / L,
             pi = pi, pi_sd = sqrt(pmax(vpi, 0)), pi_site = pi / L,
             pi_site_sd = sqrt(pmax(vpi, 0)) / L,
             tajima_D = tajD, tajima_p = tajP, fu_Fs = fuFs, R2 = R2,
             raggedness = rag, fay_wu_H = faywuH,
             stringsAsFactors = FALSE)
}

# Fu (1997) Fs: S' = P(K >= k | theta = pi) under the Ewens sampling formula.
.fu_fs <- function(n, k, theta) {
  # log unsigned Stirling numbers of the first kind |s(n, j)|, j = 1..n
  ls <- c(0, rep(-Inf, n - 1))              # n = 1: |s(1,1)| = 1
  if (n > 1) for (m in 2:n) {
    a <- c(-Inf, ls[-n])                      # |s(m-1, j-1)|
    b <- log(m - 1) + ls                      # (m-1) |s(m-1, j)|
    mx <- pmax(a, b)
    ls <- ifelse(is.infinite(mx), -Inf,
                 mx + log(exp(a - mx) + exp(b - mx)))
  }
  lSn <- sum(log(theta + 0:(n - 1)))
  lp <- ls + (1:n) * log(theta) - lSn
  sp <- sum(exp(lp[k:n]))
  sp <- min(max(sp, 1e-300), 1 - 1e-16)
  log(sp / (1 - sp))
}
.lse <- function(a, b) {
  if (a == -Inf) return(b)
  if (b == -Inf) return(a)
  m <- max(a, b); m + log(exp(a - m) + exp(b - m))
}

# Ramos-Onsins & Rozas (2002) R2 from singleton counts per sequence.
.r2 <- function(code, w, k, S) {
  n <- sum(w)
  U <- numeric(nrow(code))
  for (s in seq_len(ncol(code))) {
    col <- code[, s]
    tab <- tapply(w, col, sum)
    single <- names(tab)[tab == 1]
    if (length(single)) U[col %in% as.integer(single)] <- U[col %in% as.integer(single)] + 1
  }
  sqrt(sum(w * (U - k / 2)^2) / n) / S
}

# Counts of pairwise differences between all pairs of sequences.
.mismatch_counts <- function(cnt, D) {
  maxd <- max(D)
  out <- numeric(maxd + 1)
  h <- length(cnt)
  for (i in seq_len(h)) for (j in i:h) {
    pairs <- if (i == j) cnt[i] * (cnt[i] - 1) / 2 else cnt[i] * cnt[j]
    out[D[i, j] + 1] <- out[D[i, j] + 1] + pairs
  }
  out
}

# Harpending (1994) raggedness index.
.raggedness <- function(mm) {
  f <- mm / sum(mm)
  sum(diff(c(f, 0))^2)   # sum_{i=1}^{d+1} (x_i - x_{i-1})^2, x_{d+1} = 0
}

# Fay & Wu (2000) H = pi - theta_H, with derived alleles relative to outgroup.
.fay_wu_h <- function(code, w, og, pi) {
  n <- sum(w)
  xi <- numeric(n)
  for (s in seq_len(ncol(code))) {
    der <- sum(w[code[, s] != og[s]])
    if (der > 0 && der < n) xi[der] <- xi[der] + 1
  }
  i <- seq_len(n)
  thetaH <- sum(2 * i^2 * xi) / (n * (n - 1))
  pi - thetaH
}

# Two-sided p-value for Tajima's D using the beta distribution of Tajima
# (1989) on the interval [Dmin, Dmax].
.tajima_p <- function(D, n) {
  a1 <- sum(1 / seq_len(n - 1)); a2 <- sum(1 / seq_len(n - 1)^2)
  b1 <- (n + 1) / (3 * (n - 1)); b2 <- 2 * (n^2 + n + 3) / (9 * n * (n - 1))
  c1 <- b1 - 1 / a1; c2 <- b2 - (n + 2) / (a1 * n) + a2 / a1^2
  e1 <- c1 / a1; e2 <- c2 / (a1^2 + a2)
  Dmin <- (2 / n - 1 / a1) / sqrt(e2)
  Dmax <- (n / (2 * (n - 1)) - 1 / a1) / sqrt(e2)
  if (n %% 2 == 1) Dmax <- ((n + 1) / (2 * n) - 1 / a1) / sqrt(e2)
  alpha <- -(1 + Dmin * Dmax) * Dmax / (Dmax - Dmin)
  beta <- (1 + Dmin * Dmax) * Dmin / (Dmax - Dmin)
  # (D - Dmin) / (Dmax - Dmin) ~ Beta(beta, alpha), Tajima (1989) eq. 41
  pb <- stats::pbeta((D - Dmin) / (Dmax - Dmin), beta, alpha)
  2 * min(pb, 1 - pb)
}

#' Hardy-Weinberg equilibrium tests
#'
#' Tests Hardy-Weinberg proportions in diploid data where each individual is
#' represented by its two (phased) sequences. Two tests are reported:
#'
#' * for each biallelic segregating site, the exact test of Wigginton, Cutler
#'   and Abecasis (2005);
#' * treating haplotypes as alleles of one multi-allelic locus, a Monte Carlo
#'   exact test (Guo and Thompson 1992): alleles are permuted among
#'   individuals and the probability of the genotype table is compared with
#'   the observed one.
#'
#' Haploid data (mitochondrial or viral sequences) have no genotypes, so
#' Hardy-Weinberg tests do not apply to them.
#'
#' @param x A `tcs_network`, `tcs_input` or aligned sequences.
#' @param individual Metadata column (or `"sample"`) giving the individual
#'   each sequence comes from. Each individual must have exactly two
#'   sequences.
#' @param by Optional metadata column to test each group (population)
#'   separately.
#' @param B Number of Monte Carlo permutations for the haplotype test.
#' @param seed Random seed.
#' @return A list with `sites` (per-site tests) and `haplotypes` (the
#'   multi-allelic test), each a data frame.
#' @references
#' Wigginton JE, Cutler DJ, Abecasis GR (2005) Am J Hum Genet 76:887-893.
#' Guo SW, Thompson EA (1992) Biometrics 48:361-372.
#' @export
hwe_test <- function(x, individual = "sample", by = NULL, B = 10000,
                     seed = 1) {
  d <- .stats_data(x)
  ind <- .sequence_meta(d$samples, d$metadata, individual)
  tab <- table(ind)
  if (any(tab != 2)) {
    stop("each individual needs exactly two sequences; these do not: ",
         paste(utils::head(names(tab)[tab != 2], 5), collapse = ", "),
         ". Use `individual =` to name the metadata column that identifies ",
         "individuals.", call. = FALSE)
  }
  grp <- if (is.null(by)) rep("all", length(ind)) else
    .sequence_meta(d$samples, d$metadata, by)
  set.seed(seed)
  sites <- list(); haps <- list()
  for (gv in unique(grp)) {
    i <- which(grp == gv)
    aln <- d$aln[i, , drop = FALSE]
    id <- ind[i]
    o <- order(id)
    aln <- aln[o, , drop = FALSE]; id <- id[o]
    code <- .encode(aln, gaps = "fifth", ambiguity = "missing")
    first <- seq(1, nrow(code), by = 2)
    for (s in seq_len(ncol(code))) {
      col <- code[, s]
      ok <- col[first] != 0L & col[first + 1L] != 0L
      if (!any(ok)) next
      a1 <- col[first][ok]; a2 <- col[first + 1L][ok]
      al <- unique(c(a1, a2))
      if (length(al) != 2L) next
      nAB <- sum(a1 != a2)
      nAA <- sum(a1 == al[1] & a2 == al[1])
      nBB <- sum(a1 == al[2] & a2 == al[2])
      sites[[length(sites) + 1L]] <- data.frame(
        group = gv, site = s, n_individuals = sum(ok),
        hom1 = nAA, het = nAB, hom2 = nBB,
        het_expected = .het_expected(nAA, nAB, nBB),
        p_value = .hwe_exact(nAB, nAA, nBB))
    }
    key <- apply(code, 1L, paste, collapse = ".")
    hap <- match(key, unique(key))
    haps[[length(haps) + 1L]] <- data.frame(
      group = gv, n_individuals = length(first),
      n_haplotypes = length(unique(hap)),
      het_observed = mean(hap[first] != hap[first + 1L]),
      het_expected = {
        p <- table(hap) / length(hap); n2 <- length(hap)
        n2 / (n2 - 1) * (1 - sum(p^2))
      },
      p_value = .hwe_mc(hap[first], hap[first + 1L], B))
  }
  sites <- if (length(sites)) do.call(rbind, sites) else data.frame()
  haps <- do.call(rbind, haps)
  if (!is.null(by)) {
    if (nrow(sites)) names(sites)[1] <- by
    names(haps)[1] <- by
  }
  list(sites = sites, haplotypes = haps)
}

.het_expected <- function(nAA, nAB, nBB) {
  n <- nAA + nAB + nBB
  p <- (2 * nAA + nAB) / (2 * n)
  2 * p * (1 - p) * n
}

# Exact SNP HWE test (Wigginton et al. 2005).
.hwe_exact <- function(obs_hets, obs_hom1, obs_hom2) {
  obs_homc <- max(obs_hom1, obs_hom2)
  obs_homr <- min(obs_hom1, obs_hom2)
  rare <- 2 * obs_homr + obs_hets
  n <- obs_hets + obs_homc + obs_homr
  if (rare == 0) return(1)
  probs <- numeric(rare + 1)
  mid <- floor(rare * (2 * n - rare) / (2 * n))
  if ((mid %% 2) != (rare %% 2)) mid <- mid + 1
  probs[mid + 1] <- 1
  curr_hets <- mid
  curr_homr <- (rare - mid) / 2
  curr_homc <- n - curr_hets - curr_homr
  while (curr_hets >= 2) {
    probs[curr_hets - 1] <- probs[curr_hets + 1] * curr_hets * (curr_hets - 1) /
      (4 * (curr_homr + 1) * (curr_homc + 1))
    curr_hets <- curr_hets - 2; curr_homr <- curr_homr + 1
    curr_homc <- curr_homc + 1
  }
  curr_hets <- mid
  curr_homr <- (rare - mid) / 2
  curr_homc <- n - curr_hets - curr_homr
  while (curr_hets <= rare - 2) {
    probs[curr_hets + 3] <- probs[curr_hets + 1] * 4 * curr_homr * curr_homc /
      ((curr_hets + 2) * (curr_hets + 1))
    curr_hets <- curr_hets + 2; curr_homr <- curr_homr - 1
    curr_homc <- curr_homc - 1
  }
  probs <- probs / sum(probs)
  min(1, sum(probs[probs <= probs[obs_hets + 1] * (1 + 1e-7)]))
}

# Log probability of a genotype table given allele counts (Levene 1949).
.genotype_logp <- function(a1, a2) {
  n <- length(a1)
  lo <- pmin(a1, a2); hi <- pmax(a1, a2)
  g <- table(paste(lo, hi))
  het <- sum(a1 != a2)
  al <- table(c(a1, a2))
  lfactorial(n) + sum(lfactorial(al)) + het * log(2) -
    lfactorial(2 * n) - sum(lfactorial(g))
}

.hwe_mc <- function(a1, a2, B) {
  obs <- .genotype_logp(a1, a2)
  if (length(unique(c(a1, a2))) < 2) return(1)
  all <- c(a1, a2)
  n <- length(a1)
  sim <- vapply(seq_len(B), function(b) {
    s <- sample(all)
    .genotype_logp(s[seq_len(n)], s[n + seq_len(n)])
  }, 0)
  (sum(sim <= obs + 1e-9) + 1) / (B + 1)
}
