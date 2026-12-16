#' Nested clade design
#'
#' Builds the nested clade design of Templeton, Boerwinkle and Sing (1987)
#' and Templeton and Sing (1993) from a haplotype network. Haplotypes
#' (including unsampled intermediates) are 0-step clades. To form the
#' (k+1)-step clades, start from the k-step clades at the tips of the
#' network, move one step toward the interior, and unite the interior clade
#' with all the tip clades attached to it. Repeat with the clades that are
#' left (the new tips) until every k-step clade is nested. Clades left with
#' no unnested neighbour join the adjacent clade with the fewest members.
#' Nesting continues until a single clade contains the whole network.
#'
#' Ties and loops are resolved with simple, documented rules (fewest
#' members, then lowest index), so results can differ from hand nesting in
#' ambiguous cases; inspect `clades` before relying on a particular clade.
#'
#' @param net A `tcs_network`. Each separate network is nested on its own.
#' @return An object of class `nested_design`: a data frame `clades` with
#'   the `level`, `clade` name (e.g. `"2-3"`), `parent` clade at the next
#'   level, and its `members` (haplotypes), plus `levels`, the number of
#'   nesting levels.
#' @references Templeton AR, Boerwinkle E, Sing CF (1987) Genetics
#'   117:343-351. Templeton AR, Sing CF (1993) Genetics 134:659-669.
#' @export
nest_clades <- function(net) {
  g <- net$graph
  nm <- igraph::V(g)$name
  # level 0: each vertex is its own unit
  unit <- seq_along(nm)
  units <- lapply(seq_along(nm), function(i) i)
  rows <- list()
  level <- 0L
  repeat {
    nu <- length(units)
    # adjacency between units
    el <- igraph::as_edgelist(g, names = FALSE)
    ue <- unique(t(apply(cbind(unit[el[, 1]], unit[el[, 2]]), 1, sort)))
    ue <- ue[ue[, 1] != ue[, 2], , drop = FALSE]
    adj <- lapply(seq_len(nu), function(i) integer(0))
    for (r in seq_len(nrow(ue))) {
      adj[[ue[r, 1]]] <- c(adj[[ue[r, 1]]], ue[r, 2])
      adj[[ue[r, 2]]] <- c(adj[[ue[r, 2]]], ue[r, 1])
    }
    comp <- igraph::components(g)$membership
    ucomp <- vapply(units, function(u) comp[u[1]], 0)
    # stop when every separate network is a single unit
    if (all(tabulate(ucomp) <= 1)) break
    level <- level + 1L
    clade_of <- rep(NA_integer_, nu)
    nclade <- 0L
    size <- integer(0)
    repeat {
      un <- which(is.na(clade_of))
      if (!length(un)) break
      deg_un <- vapply(un, function(i) sum(is.na(clade_of[adj[[i]]])), 0)
      # a unit with no unnested neighbours joins an adjacent clade
      lone <- un[deg_un == 0]
      for (i in lone) {
        nb <- unique(clade_of[adj[[i]]])
        nb <- nb[!is.na(nb)]
        if (length(nb)) {
          k <- nb[which.min(size[nb])]
        } else {
          nclade <- nclade + 1L; size[nclade] <- 0L; k <- nclade
        }
        clade_of[i] <- k; size[k] <- size[k] + 1L
      }
      un <- which(is.na(clade_of))
      if (!length(un)) break
      deg_un <- vapply(un, function(i) sum(is.na(clade_of[adj[[i]]])), 0)
      tips <- un[deg_un == 1]
      if (!length(tips)) tips <- un[which.min(deg_un)]  # inside a loop
      progressed <- FALSE
      for (t in tips) {
        if (!is.na(clade_of[t])) next
        inner <- adj[[t]][is.na(clade_of[adj[[t]]])]
        if (!length(inner)) next
        u <- inner[1]
        nclade <- nclade + 1L
        mem <- c(u, adj[[u]][is.na(clade_of[adj[[u]]]) &
                               vapply(adj[[u]], function(i)
                                 sum(is.na(clade_of[adj[[i]]])) <= 1, TRUE)])
        mem <- unique(c(mem, t))
        clade_of[mem] <- nclade
        size[nclade] <- length(mem)
        progressed <- TRUE
      }
      if (!progressed) {
        i <- un[1]
        nclade <- nclade + 1L; clade_of[i] <- nclade; size[nclade] <- 1L
      }
    }
    # record clades at this level (only those holding sampled haplotypes
    # are named for testing, but all are kept)
    for (k in seq_len(nclade)) {
      verts <- unlist(units[clade_of == k])
      rows[[length(rows) + 1L]] <- data.frame(
        level = level, index = k,
        members = I(list(nm[verts][igraph::V(g)$type[verts] == "sampled"])),
        vertices = I(list(nm[verts])),
        subunits = I(list(which(clade_of == k))))
    }
    # build next level units
    new_units <- lapply(seq_len(nclade), function(k) unlist(units[clade_of == k]))
    unit <- integer(length(nm))
    for (k in seq_along(new_units)) unit[new_units[[k]]] <- k
    units <- new_units
    if (level > 200) stop("nesting did not converge")
  }
  cl <- if (length(rows)) do.call(rbind, rows) else
    data.frame(level = integer(0), index = integer(0),
               members = I(list()), vertices = I(list()), subunits = I(list()))
  cl$clade <- paste(cl$level, cl$index, sep = "-")
  # parent of each clade: the clade at the next level containing its subunit
  cl$parent <- NA_character_
  for (r in seq_len(nrow(cl))) {
    up <- which(cl$level == cl$level[r] + 1L &
                  vapply(cl$subunits, function(s) cl$index[r] %in% s, TRUE))
    if (length(up)) cl$parent[r] <- cl$clade[up[1]]
  }
  structure(list(clades = cl[, c("level", "clade", "parent", "members",
                                "vertices")],
                 levels = max(c(0L, cl$level)), graph = g),
            class = "nested_design")
}

#' @export
print.nested_design <- function(x, ...) {
  cat(sprintf("Nested clade design: %d levels, %d clades\n", x$levels,
              nrow(x$clades)))
  for (l in seq_len(x$levels)) {
    cl <- x$clades[x$clades$level == l, ]
    cl <- cl[lengths(cl$members) > 0, ]
    cat(sprintf("  %d-step clades (%d with data): %s\n", l, nrow(cl),
                paste(utils::head(sprintf("%s{%s}", cl$clade,
                                          vapply(cl$members, paste, "", collapse = ",")), 6),
                      collapse = " ")))
  }
  invisible(x)
}

#' Nested analysis of variance on the cladogram
#'
#' The cladistic analysis of phenotypic associations of Templeton,
#' Boerwinkle and Sing (1987) and Templeton and Sing (1993). The nested
#' clade design from [nest_clades()] is the design of a nested analysis:
#' haplotypes (0-step clades) are nested in 1-step clades, 1-step clades in
#' 2-step clades, and so on up to the total cladogram. Each level tests
#' whether clades differ in the phenotype more than expected given the
#' clades they are nested in, and each nesting clade is also tested on its
#' own ("within 2-1", "within 2-2", ...), which locates the mutational steps
#' associated with the phenotype. The geographic distance analysis of
#' Templeton, Routman and Phillips (1995) is not part of this test.
#'
#' **Quantitative phenotypes, haploid data** (or homozygous strains; each
#' sequence is an observation): a nested analysis of variance, laid out as
#' Table 1 of Templeton and Sing (1993). Every level and every within-clade
#' row is tested with F = its mean square over the error mean square (among
#' observations within haplotypes), with the F distribution (the NANOVA
#' of Templeton et al. 1987), and also by the conditional permutation
#' procedure described for diploid data.
#'
#' **Quantitative phenotypes, diploid data** (each sample carries two
#' sequences): the nested permutational analysis of average excesses of
#' Templeton et al. (1988). The average excess of a clade is the mean
#' phenotype of the bearers of its haplotypes, counted once per copy, minus
#' the mean of the clade it is nested in. The statistic for clade M is
#' \eqn{S_c(M) = \sum_i p_i a_i^2}{S_c(M) = sum p_i a_i^2} over its subclades
#' i (equation 4), and the level statistic is the frequency-weighted sum of
#' these (equation 6). Whole genotypes (the haplotype counts of an
#' individual) are permuted over the phenotypes with the conditional,
#' hierarchical procedure of that paper: the top level is permuted over all
#' individuals; going down, a clade whose test is significant at `alpha` is
#' split into its subclades, and individuals are permuted only within the
#' categories made so far (an individual's category is the pair of
#' categories of its two haplotypes). Within a significant clade, the
#' effect is localised by contrasting the average excesses of adjacent
#' subclades, \eqn{a_i(M) - a_j(M)}, tested by permutation (two-sided;
#' Table 2 of Templeton et al. 1988). Subclades joined by non-significant
#' contrasts stay in one category; the largest such group keeps the
#' clade's category and the others are split off (so in their Adh example
#' clade IV is split off and the rest of clade A stays together). If no
#' contrast is significant, every subclade becomes its own category.
#'
#' **Categorical phenotypes**: a nested contingency analysis. Within each
#' nesting clade, the contingency chi-square of subclade by phenotype is
#' tested exactly, by permutations that keep both margins (Roff and Bentzen
#' 1989), as in Templeton and Sing (1993). The level rows sum the
#' chi-squares of their nesting clades.
#'
#' Categorical tests shuffle phenotypes within each nesting clade;
#' quantitative tests use the conditional procedure above.
#'
#' Sequences whose haplotype is ambiguous are merged into one haplotype by
#' [tcs()] only when compatible with exactly one; others form their own
#' haplotype.
#'
#' @param net A `tcs_network` with metadata.
#' @param phenotype Metadata column with the phenotype (numeric or
#'   categorical).
#' @param design Optional [nest_clades()] result (computed if missing).
#' @param ploidy `"haploid"` (each sequence is an observation) or
#'   `"diploid"` (each sample has two sequences).
#' @param B Number of permutations (Templeton and Sing used 1,000).
#' @param alpha Significance level that decides, in the diploid analysis,
#'   which clades become separate permutation categories at lower levels.
#' @param seed Random seed.
#' @return An object of class `nested_anova` whose `table` has one row per
#'   nesting level followed by one row per nesting clade within it
#'   (`source`, `level`, `clade`, `df`, sums of squares and mean squares for
#'   quantitative phenotypes, the F or chi-square `statistic`, the F-test
#'   `p_F` for haploid quantitative data, and the permutation `p_perm`),
#'   plus the error row. `p_bonferroni` (and `p_F_bonferroni`) adjust the
#'   level rows for the number of nesting levels tested, and the
#'   within-clade rows for the number of clades tested at that level, so the
#'   chance of any false positive stays at the nominal level; `p_perm` and
#'   `p_F` are the unadjusted values of the original method.
#'
#'   **Use `p_bonferroni`.** `p_perm` and `p_F` test every nesting level at
#'   the nominal level without adjustment, as the original method does: on
#'   simulated data with no real association that rejects at some level in
#'   about 16% of runs, against about 5% for `p_bonferroni` (see
#'   the validation report, `inst/validation/validation_report.Rmd`). The unadjusted columns are kept so that the
#'   published procedure can be reproduced exactly, not because they are the
#'   recommended test. `contrasts`, the adjacent-subclade contrasts of
#'   average excesses within significant clades (quantitative phenotypes);
#'   and the `design`.
#' @references Templeton AR, Boerwinkle E, Sing CF (1987) Genetics
#'   117:343-351. Templeton AR, Sing CF, Kessling AM, Humphries SE (1988)
#'   Genetics 120:1145-1154. Templeton AR, Sing CF (1993) Genetics
#'   134:659-669. Roff DA, Bentzen P (1989) Mol Biol Evol 6:539-545.
#' @export
nested_anova <- function(net, phenotype, design = NULL,
                         ploidy = c("haploid", "diploid"), B = 999,
                         alpha = 0.05, seed = 1) {
  ploidy <- match.arg(ploidy)
  if (is.null(design)) design <- nest_clades(net)
  if (is.null(design$graph)) design <- nest_clades(net)  # older design object
  contrasts <- NULL
  set.seed(seed)
  s <- net$samples
  if (any(abs(s$weight - round(s$weight)) > 1e-8)) {
    stop("the nested analysis needs sequence counts, not NGS frequencies")
  }
  s <- s[rep(seq_len(nrow(s)), round(s$weight)), , drop = FALSE]
  lab <- .clade_labels(design, s$haplotype)   # copies x levels
  if (ploidy == "diploid") {
    ind <- match(s$sample, unique(s$sample))
    cnt <- tabulate(ind)
    bad <- unique(s$sample)[cnt != 2]
    if (length(bad)) {
      stop("diploid analysis needs two sequences per sample; not so for: ",
           paste(utils::head(bad, 5), collapse = ", "))
    }
    y_ind <- .sequence_meta(data.frame(sample = unique(s$sample)),
                            net$metadata, phenotype)
  } else {
    ind <- seq_len(nrow(s))
    y_ind <- .sequence_meta(s, net$metadata, phenotype)
  }
  ok_ind <- !is.na(y_ind)
  keep <- ok_ind[ind]
  lab <- lab[keep, , drop = FALSE]
  ind <- match(ind[keep], which(ok_ind))
  y_ind <- y_ind[ok_ind]
  if (length(unique(y_ind)) < 2) stop("'", phenotype, "' does not vary")
  numeric_y <- is.numeric(y_ind)
  if (!numeric_y) y_ind <- as.integer(factor(y_ind))
  # strict nesting: a class at level k carries the classes above it
  L <- ncol(lab)
  short <- lab
  for (k in rev(seq_len(L - 1))) lab[, k] <- paste(lab[, k], lab[, k + 1], sep = "|")
  g <- lapply(seq_len(L), function(k) match(lab[, k], unique(lab[, k])))
  g[[L + 1]] <- rep(1L, nrow(lab))
  ng <- vapply(g, function(v) length(unique(v)), 0L)
  n <- nrow(lab)
  df_e <- n - ng[1]
  haploid_F <- numeric_y && ploidy == "haploid" && df_e > 0
  mse <- function(y) (sum(y^2) - .ss_sum(y, g[[1]])) / df_e

  if (numeric_y && ploidy == "diploid") {
    ae <- .nested_average_excess(y_ind, ind, g, short, L, B, alpha, design)
    return(structure(list(table = .bonferroni_levels(ae$table),
                          contrasts = ae$contrasts,
                          design = design, phenotype = phenotype,
                          ploidy = ploidy,
                          test = "nested permutational analysis of average excesses",
                          n = length(y_ind), B = B),
                     class = "nested_anova"))
  }

  rows <- list()
  for (k in rev(seq_len(L))) {                # top level first, as Table 1
    df <- ng[k] - ng[k + 1]
    if (df < 1) next
    lev <- k - 1L
    # permutation strata: individuals in the same class one level up
    up <- if (k == L) rep(1L, n) else g[[k + 1]]
    strata <- if (ploidy == "diploid") {
      vapply(split(up, ind), function(v) paste(sort(v), collapse = "/"), "")
    } else up
    parents <- unique(up)
    # within-clade units: parents with two or more subclades with data
    sub_n <- vapply(parents, function(p) length(unique(g[[k]][up == p])), 0L)
    parents <- parents[sub_n >= 2]
    if (k < L && length(parents)) {
      nm <- vapply(parents, function(p) short[which(up == p)[1], k + 1], "")
      parents <- parents[order(.natural_key(nm))]
    }
    stats_of <- function(y_i) {
      y <- y_i[ind]
      if (numeric_y) {
        m <- mse(y)
        per <- vapply(parents, function(p) {
          i <- up == p
          ss <- .ss_between(y[i], g[[k]][i])
          (ss / (length(unique(g[[k]][i])) - 1)) / m
        }, 0)
        lvl <- ((.ss_sum(y, g[[k]]) - .ss_sum(y, up)) / df) / m
      } else {
        per <- vapply(parents, function(p) {
          i <- up == p
          .assoc_stat(y[i], g[[k]][i], FALSE)
        }, 0)
        lvl <- sum(per)
      }
      per[!is.finite(per)] <- 0
      if (!is.finite(lvl)) lvl <- 0
      c(lvl, per)
    }
    obs <- stats_of(y_ind)
    perm <- vapply(seq_len(B), function(b) stats_of(.shuffle_within(y_ind, strata)),
                   numeric(length(obs)))
    perm <- matrix(perm, nrow = length(obs))
    p_perm <- (rowSums(perm >= obs - 1e-10) + 1) / (B + 1)
    y <- y_ind[ind]
    ss <- if (numeric_y) c(.ss_sum(y, g[[k]]) - .ss_sum(y, up),
                           vapply(parents, function(p) {
                             i <- up == p; .ss_between(y[i], g[[k]][i])
                           }, 0)) else NA_real_
    dfs <- c(df, vapply(parents, function(p) length(unique(g[[k]][up == p])) - 1, 0))
    pname <- if (k == L) "total" else
      vapply(parents, function(p) short[which(up == p)[1], k + 1], "")
    src <- if (lev == 0) {
      if (ploidy == "diploid") "0-step clades (haplotype copies)" else "0-step clades"
    } else sprintf("%d-step clades", lev)
    if (length(parents) == 1 && dfs[2] == df) {
      # a single nesting clade holding everything repeats the level row
      parents <- parents[0]; obs <- obs[1]; p_perm <- p_perm[1]
      ss <- ss[1]; dfs <- dfs[1]
    }
    rows[[length(rows) + 1L]] <- data.frame(
      source = c(src, if (length(parents)) paste("  within", pname)),
      level = lev, clade = c(NA, if (length(parents)) pname),
      df = dfs, SS = ss, MS = ss / dfs, statistic = obs,
      p_F = if (haploid_F) stats::pf(obs, dfs, df_e, lower.tail = FALSE) else NA_real_,
      p_perm = p_perm, stringsAsFactors = FALSE)
  }
  tab <- if (length(rows)) do.call(rbind, rows) else data.frame()
  if (numeric_y && nrow(tab)) {
    y <- y_ind[ind]
    sse <- sum(y^2) - .ss_sum(y, g[[1]])
    tab <- rbind(tab, data.frame(source = "Error", level = NA, clade = NA,
                                 df = df_e, SS = sse, MS = sse / df_e,
                                 statistic = NA, p_F = NA, p_perm = NA))
  }
  if (numeric_y && nrow(tab)) {
    # permutation p-values by the conditional, hierarchical procedure of
    # Templeton et al. (1988), as for diploid data
    ae <- .nested_average_excess(y_ind, ind, g, short, L, B, alpha, design)
    contrasts <- ae$contrasts
    ae <- ae$table
    j <- match(tab$source, ae$source)
    tab$p_perm <- ae$p_perm[j]
    tab$permuted_within <- ifelse(is.na(j), "", ae$permuted_within[j])
  }
  if (!numeric_y) tab$SS <- tab$MS <- NULL
  if (nrow(tab) && all(is.na(tab$p_F))) tab$p_F <- NULL
  rownames(tab) <- NULL
  structure(list(table = .bonferroni_levels(tab), contrasts = contrasts,
                 design = design,
                 phenotype = phenotype, ploidy = ploidy,
                 test = if (numeric_y) "nested analysis of variance" else
                   "nested exact contingency analysis",
                 n = length(y_ind), B = B),
            class = "nested_anova")
}

#' @export
print.nested_anova <- function(x, digits = 4, ...) {
  cat(sprintf("%s of %s on the cladogram\n(%s, n = %d, %d permutations)\n\n",
              paste0(toupper(substr(x$test, 1, 1)), substring(x$test, 2)), x$phenotype, x$ploidy, x$n, x$B))
  t <- x$table
  t$level <- t$clade <- NULL
  num <- vapply(t, is.numeric, TRUE)
  t[num] <- lapply(t[num], function(v)
    ifelse(is.na(v), "", as.character(signif(v, digits))))
  names(t)[names(t) == "statistic"] <- if ("SS" %in% names(t)) "F" else
    if (grepl("average excess", x$test)) "S" else "chi_square"
  print(t, row.names = FALSE, na.print = "", right = FALSE)
  if (!is.null(x$contrasts) && nrow(x$contrasts)) {
    cat("\nContrasts of average excesses between adjacent subclades of",
        "significant clades:\n")
    ct <- x$contrasts
    ct$difference <- signif(ct$difference, digits)
    print(ct[, c("clade", "contrast", "difference", "p_perm")], row.names = FALSE)
  }
  invisible(x)
}

# Clade label of each haplotype at every level: column 1 is the haplotype,
# column k + 1 the k-step clade. A haplotype in a network nested fewer times
# keeps its top clade at the higher levels.
.clade_labels <- function(design, hap) {
  cl <- design$clades
  L <- design$levels
  out <- matrix(hap, nrow = length(hap), ncol = L + 1L)
  for (k in seq_len(L)) {
    out[, k + 1L] <- out[, k]
    ck <- cl[cl$level == k, ]
    for (r in seq_len(nrow(ck))) out[hap %in% ck$members[[r]], k + 1L] <- ck$clade[r]
  }
  out
}

.ss_sum <- function(y, g) {
  s <- rowsum(y, g); n <- tabulate(g)[as.integer(rownames(s))]
  sum(s^2 / n)
}

.ss_between <- function(y, g) .ss_sum(y, g) - sum(y)^2 / length(y)

# Templeton et al. (1988): nested average excesses with the conditional,
# hierarchical permutation procedure. Copies carry their individual's
# phenotype; individuals (both copies) are permuted within categories.
# Returns list(table, contrasts).
.nested_average_excess <- function(y_ind, ind, g, short, L, B, alpha, design) {
  n <- length(ind)
  cat_copy <- rep("all", n)                  # permutation categories
  rows <- list()
  con_rows <- list()
  for (k in rev(seq_len(L))) {
    up <- if (k == L) rep(1L, n) else g[[k + 1]]
    df <- length(unique(g[[k]])) - length(unique(up))
    if (df < 1) next
    lev <- k - 1L
    parents <- unique(up)
    sub_n <- vapply(parents, function(p) length(unique(g[[k]][up == p])), 0L)
    single <- sum(sub_n >= 2) == 1 && max(sub_n) - 1 == df
    parents <- parents[sub_n >= 2]
    pname <- if (k == L) rep("total", length(parents)) else
      vapply(parents, function(p) short[which(up == p)[1], k + 1], "")
    o <- order(.natural_key(pname))
    parents <- parents[o]; pname <- pname[o]
    # adjacent pairs of subclades within each nesting clade
    pairs <- lapply(seq_along(parents), function(r) {
      i <- up == parents[r]
      subs <- unique(g[[k]][i])
      snames <- vapply(subs, function(s) short[which(g[[k]] == s)[1], k], "")
      adj <- .adjacent_subclades(design, lev, snames,
                                 if (k == L) NULL else pname[r])
      if (!nrow(adj)) return(NULL)
      data.frame(parent = r, a = subs[adj[, 1]], b = subs[adj[, 2]],
                 a_name = snames[adj[, 1]], b_name = snames[adj[, 2]])
    })
    pairs <- do.call(rbind, pairs)
    strata <- vapply(split(cat_copy, ind), function(v) paste(sort(v), collapse = "/"), "")
    stats_of <- function(y_i) {
      y <- y_i[ind]
      per <- vapply(parents, function(p) {
        i <- up == p
        .ss_between(y[i], g[[k]][i]) / sum(i)        # eq. 4
      }, 0)
      lvl <- (.ss_sum(y, g[[k]]) - .ss_sum(y, up)) / n  # eq. 6
      con <- if (!is.null(pairs)) {
        m <- tapply(y, g[[k]], mean)
        m[as.character(pairs$a)] - m[as.character(pairs$b)]  # a_i(M) - a_j(M)
      }
      c(lvl, per, con)
    }
    obs <- stats_of(y_ind)
    perm <- matrix(vapply(seq_len(B), function(b)
      stats_of(.shuffle_within(y_ind, strata)), numeric(length(obs))),
      nrow = length(obs))
    np <- 1 + length(parents)
    p_perm <- (rowSums(perm[seq_len(np), , drop = FALSE] >= obs[seq_len(np)] - 1e-12) + 1) / (B + 1)
    p_con <- if (!is.null(pairs)) {
      jj <- np + seq_len(nrow(pairs))
      (rowSums(abs(perm[jj, , drop = FALSE]) >= abs(obs[jj]) - 1e-12) + 1) / (B + 1)
    }
    ncat <- length(unique(strata))
    src <- if (lev == 0) "0-step clades" else sprintf("%d-step clades", lev)
    keep <- if (single) 1 else seq_len(np)
    rows[[length(rows) + 1L]] <- data.frame(
      source = c(src, if (!single && length(parents)) paste("  within", pname)),
      level = lev, clade = c(NA, if (!single && length(parents)) pname),
      df = c(df, sub_n[sub_n >= 2][o] - 1)[keep],
      statistic = obs[keep], p_perm = p_perm[keep],
      permuted_within = c(if (ncat == 1) "all individuals" else
        sprintf("%d categories", ncat), rep("", length(keep) - 1)),
      stringsAsFactors = FALSE)
    # significant clades: localise with the contrasts, and split off the
    # subclades that differ as new permutation categories (Table 2)
    for (r in which(p_perm[-1] <= alpha)) {
      i <- up == parents[r]
      subs <- unique(g[[k]][i])
      pr <- if (is.null(pairs)) NULL else which(pairs$parent == r)
      if (length(pr)) {
        con_rows[[length(con_rows) + 1L]] <- data.frame(
          level = lev, clade = pname[r],
          contrast = paste(pairs$a_name[pr], "vs", pairs$b_name[pr]),
          difference = obs[np + pr], p_perm = p_con[pr],
          stringsAsFactors = FALSE)
        # subclades joined by non-significant contrasts stay exchangeable
        same <- pairs[pr, , drop = FALSE][p_con[pr] > alpha, , drop = FALSE]
        comp <- igraph::components(igraph::graph_from_data_frame(
          data.frame(from = as.character(same$a), to = as.character(same$b)),
          directed = FALSE, vertices = data.frame(name = as.character(subs))))$membership
        if (all(p_con[pr] > alpha)) comp[] <- seq_along(comp)  # not localised
      } else {
        comp <- stats::setNames(seq_along(subs), subs)
      }
      if (length(unique(comp)) < 2) next
      # the largest group keeps the clade's category; the others split off
      sz <- tapply(i[i], comp[as.character(g[[k]][i])], length)
      big <- as.integer(names(sz)[which.max(sz)])
      cg <- comp[as.character(g[[k]][i])]
      idx <- which(i)
      lab <- paste0(":", parents[r], "-", cg)
      cat_copy[idx] <- ifelse(cg == big, cat_copy[idx], paste0(cat_copy[idx], lab))
    }
  }
  tab <- if (length(rows)) do.call(rbind, rows) else data.frame()
  rownames(tab) <- NULL
  con <- if (length(con_rows)) do.call(rbind, con_rows) else
    data.frame(level = integer(0), clade = character(0), contrast = character(0),
               difference = numeric(0), p_perm = numeric(0))
  list(table = tab, contrasts = con)
}

# Pairs of subclades of nesting clade `parent` (NULL: the whole network)
# that are adjacent in the cladogram: joined by a path whose inner vertices
# belong to no other subclade with data. `snames` are level-`lev` clade
# names (haplotype names when lev is 0).
.adjacent_subclades <- function(design, lev, snames, parent) {
  g <- design$graph
  cl <- design$clades
  vs <- if (lev == 0) as.list(snames) else
    lapply(snames, function(s) cl$vertices[[match(s, cl$clade)]])
  pool <- if (is.null(parent)) igraph::V(g)$name else
    cl$vertices[[match(parent, cl$clade)]]
  out <- matrix(integer(0), ncol = 2)
  m <- length(vs)
  for (a in seq_len(m - 1)) for (b in (a + 1):m) {
    other <- unlist(vs[-c(a, b)])
    keep <- setdiff(pool, other)
    keep <- union(keep, c(vs[[a]], vs[[b]]))
    h <- igraph::induced_subgraph(g, keep)
    d <- igraph::distances(h, intersect(vs[[a]], igraph::V(h)$name),
                           intersect(vs[[b]], igraph::V(h)$name))
    if (any(is.finite(d))) out <- rbind(out, c(a, b))
  }
  out
}

# Bonferroni adjustment: level rows across the nesting levels tested;
# within-clade rows across the clades tested at the same level.
.bonferroni_levels <- function(tab) {
  if (!nrow(tab)) return(tab)
  lvl <- is.na(tab$clade) & tab$source != "Error"
  adj <- function(p) {
    out <- rep(NA_real_, nrow(tab))
    out[lvl] <- pmin(1, p[lvl] * sum(lvl))
    w <- !is.na(tab$clade)
    for (l in unique(tab$level[w])) {
      i <- w & tab$level == l
      out[i] <- pmin(1, p[i] * sum(i))
    }
    out
  }
  tab$p_bonferroni <- adj(tab$p_perm)
  if ("p_F" %in% names(tab)) tab$p_F_bonferroni <- adj(tab$p_F)
  tab
}

# sort key for clade names such as "1-2", "1-10"
.natural_key <- function(x) {
  p <- strsplit(x, "-", fixed = TRUE)
  a <- suppressWarnings(as.numeric(vapply(p, `[`, "", 1)))
  b <- suppressWarnings(as.numeric(vapply(p, function(z) z[length(z)], "")))
  order(order(a, b, x))
}

.shuffle_within <- function(y, g) {
  for (p in unique(g)) {
    i <- which(g == p)
    if (length(i) > 1) y[i] <- y[i][sample.int(length(i))]
  }
  y
}
