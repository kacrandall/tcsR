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
               members = I(list()), subunits = I(list()))
  cl$clade <- paste(cl$level, cl$index, sep = "-")
  # parent of each clade: the clade at the next level containing its subunit
  cl$parent <- NA_character_
  for (r in seq_len(nrow(cl))) {
    up <- which(cl$level == cl$level[r] + 1L &
                  vapply(cl$subunits, function(s) cl$index[r] %in% s, TRUE))
    if (length(up)) cl$parent[r] <- cl$clade[up[1]]
  }
  structure(list(clades = cl[, c("level", "clade", "parent", "members")],
                 levels = max(c(0L, cl$level))),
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
#' clade design from [nest_clades()] is used as the design of a nested
#' analysis of variance: haplotypes are nested in 1-step clades, 1-step
#' clades in 2-step clades, and so on up to the total cladogram. Each level
#' tests whether clades differ in the phenotype more than expected given the
#' clades they are nested in, so a significant level points to the
#' mutations that separate its clades. The geographic distance analysis of
#' Templeton, Routman and Phillips (1995) is not part of this test.
#'
#' **Haploid data** (or homozygous strains): each sequence is one
#' observation, with the phenotype of its sample. The sum of squares at
#' level k is among k-step clades within (k+1)-step clades, and its mean
#' square is tested against the mean square among observations within
#' haplotypes, with the F distribution (Templeton et al. 1987) and by
#' permutation.
#'
#' **Diploid data**: each sample (individual) carries two sequences. Its
#' class at level k is its genotype of k-step clades (for example `1-2/1-4`),
#' and genotype classes at one level nest in those at the next. The same
#' sums of squares are tested by permutation only, because the genotype
#' classes are not independent (Templeton and Sing 1993).
#'
#' **Categorical phenotypes** (for example disease status): at each level
#' the statistic is the contingency chi-square of clade by category, summed
#' over the clades one level up (Templeton and Sing 1993), tested by
#' permutation.
#'
#' Permutations shuffle phenotypes among observations within the clades of
#' the next level up, so each level is tested given the structure above it.
#' The result also lists the test among subclades within each single clade,
#' which locates the effect in the cladogram.
#'
#' @param net A `tcs_network` with metadata.
#' @param phenotype Metadata column with the phenotype (numeric or
#'   categorical).
#' @param design Optional [nest_clades()] result (computed if missing).
#' @param ploidy `"haploid"` (each sequence is an observation) or
#'   `"diploid"` (each sample has two sequences).
#' @param B Number of permutations.
#' @param seed Random seed.
#' @return An object of class `nested_anova`: `table`, one row per nesting
#'   level (effect, df, sums of squares, F or chi-square, F-test and
#'   permutation p-values); `clades`, the tests within each clade; and the
#'   `design`.
#' @references Templeton AR, Boerwinkle E, Sing CF (1987) Genetics
#'   117:343-351. Templeton AR, Sing CF (1993) Genetics 134:659-669.
#' @export
nested_anova <- function(net, phenotype, design = NULL,
                         ploidy = c("haploid", "diploid"), B = 999, seed = 1) {
  ploidy <- match.arg(ploidy)
  if (is.null(design)) design <- nest_clades(net)
  set.seed(seed)
  s <- net$samples
  if (any(abs(s$weight - round(s$weight)) > 1e-8)) {
    stop("the nested analysis needs sequence counts, not NGS frequencies")
  }
  s <- s[rep(seq_len(nrow(s)), round(s$weight)), , drop = FALSE]
  lab <- .clade_labels(design, s$haplotype)   # sequences x levels
  if (ploidy == "diploid") {
    by_ind <- split(seq_len(nrow(s)), s$sample)
    bad <- names(by_ind)[lengths(by_ind) != 2]
    if (length(bad)) {
      stop("diploid analysis needs two sequences per sample; not so for: ",
           paste(utils::head(bad, 5), collapse = ", "))
    }
    lab <- do.call(rbind, lapply(by_ind, function(i)
      apply(lab[i, , drop = FALSE], 2, function(v) paste(sort(v), collapse = "/"))))
    y <- .sequence_meta(data.frame(sample = names(by_ind)), net$metadata,
                        phenotype)
  } else {
    y <- .sequence_meta(s, net$metadata, phenotype)
  }
  ok <- !is.na(y)
  y <- y[ok]; lab <- lab[ok, , drop = FALSE]
  if (length(unique(y)) < 2) stop("'", phenotype, "' does not vary")
  numeric_y <- is.numeric(y)
  if (!numeric_y) y <- as.integer(factor(y))
  # make nesting strict: a class at level k carries the classes above it
  L <- ncol(lab)
  for (k in rev(seq_len(L - 1))) lab[, k] <- paste(lab[, k], lab[, k + 1], sep = "|")
  g <- lapply(seq_len(L), function(k) match(lab[, k], unique(lab[, k])))
  g[[L + 1]] <- rep(1L, length(y))            # total cladogram
  n <- length(y)
  ng <- vapply(g, function(v) length(unique(v)), 0L)
  df_e <- n - ng[1]
  rows <- list()
  clades <- list()
  for (k in seq_len(L)) {
    df <- ng[k] - ng[k + 1]
    if (df < 1) next
    lev <- k - 1L
    effect <- if (k == L || ng[k + 1] == 1)
      sprintf("%s within total cladogram",
              if (lev == 0) "haplotypes" else sprintf("%d-step clades", lev)) else
      if (lev == 0) "haplotypes within 1-step clades" else
        sprintf("%d-step clades within %d-step clades", lev, lev + 1L)
    if (ploidy == "diploid") {
      effect <- gsub("-step clades", "-step clade genotypes",
                     sub("haplotypes", "genotypes", effect))
    }
    stat <- function(yy) .nested_stat(yy, g[[k]], g[[k + 1]], g[[1]], df, df_e,
                                      numeric_y)
    obs <- stat(y)
    perm <- vapply(seq_len(B), function(b) stat(.shuffle_within(y, g[[k + 1]])), 0)
    ss <- if (numeric_y) .ss_between(y, g[[k]]) - .ss_between(y, g[[k + 1]]) else NA
    rows[[length(rows) + 1L]] <- data.frame(
      level = lev, effect = effect, df = df, SS = ss,
      MS = ss / df, statistic = obs,
      p_F = if (numeric_y && ploidy == "haploid" && df_e > 0)
        stats::pf(obs, df, df_e, lower.tail = FALSE) else NA_real_,
      p_perm = (sum(perm >= obs - 1e-10) + 1) / (B + 1),
      stringsAsFactors = FALSE)
    # within each nesting class, test among its subclasses
    for (p in unique(g[[k + 1]])) {
      i <- g[[k + 1]] == p
      sub <- unique(g[[k]][i])
      if (length(sub) < 2 || length(unique(y[i])) < 2) next
      o <- .assoc_stat(y[i], g[[k]][i], numeric_y)
      pp <- vapply(seq_len(B), function(b) .assoc_stat(sample(y[i]), g[[k]][i],
                                                       numeric_y), 0)
      top <- sub("\\|.*", "", lab[which(i)[1], min(k + 1, L)])
      clades[[length(clades) + 1L]] <- data.frame(
        level = lev + 1L,
        clade = if (k == L) "total" else top,
        subclades = paste(unique(sub("\\|.*", "", lab[i, k])), collapse = ","),
        n_subclades = length(sub), n = sum(i), statistic = o,
        p_value = (sum(pp >= o - 1e-10) + 1) / (B + 1),
        stringsAsFactors = FALSE)
    }
  }
  tab <- if (length(rows)) do.call(rbind, rows) else data.frame()
  if (numeric_y && nrow(tab)) {
    sse <- sum(y^2) - .ss_sum(y, g[[1]])
    tab <- rbind(tab, data.frame(
      level = NA, effect = if (ploidy == "diploid") "within genotypes" else
        "within haplotypes", df = df_e, SS = sse, MS = sse / df_e,
      statistic = NA, p_F = NA, p_perm = NA))
  }
  if (!numeric_y) tab$SS <- tab$MS <- NULL
  if (nrow(tab) && all(is.na(tab$p_F))) tab$p_F <- NULL
  structure(list(table = tab,
                 clades = if (length(clades)) do.call(rbind, clades) else data.frame(),
                 design = design, phenotype = phenotype, ploidy = ploidy,
                 test = if (numeric_y) "nested ANOVA F" else
                   "nested contingency chi-square",
                 n = n, B = B),
            class = "nested_anova")
}

#' @export
print.nested_anova <- function(x, digits = 3, ...) {
  cat(sprintf("Nested analysis of %s on the cladogram (%s, %s, n = %d, %d permutations)\n\n",
              x$phenotype, x$test, x$ploidy, x$n, x$B))
  t <- x$table
  num <- vapply(t, is.numeric, TRUE)
  t[num] <- lapply(t[num], signif, digits)
  print(t, row.names = FALSE, na.print = "")
  if (nrow(x$clades)) {
    cat("\nWithin-clade tests (p < 0.05):\n")
    cl <- x$clades[x$clades$p_value < 0.05, , drop = FALSE]
    if (nrow(cl)) {
      cl$statistic <- signif(cl$statistic, digits)
      print(cl, row.names = FALSE)
    } else cat("  none\n")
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

# Level statistic: nested F (numeric) or summed chi-square (categorical).
.nested_stat <- function(y, gk, gup, g0, df, df_e, numeric_y) {
  if (numeric_y) {
    ss <- .ss_sum(y, gk) - .ss_sum(y, gup)
    sse <- sum(y^2) - .ss_sum(y, g0)
    if (df_e < 1 || sse <= 1e-12) return(if (ss > 1e-12) Inf else 0)
    (ss / df) / (sse / df_e)
  } else {
    tot <- 0
    for (p in unique(gup)) {
      i <- gup == p
      if (length(unique(gk[i])) > 1) tot <- tot + .assoc_stat(y[i], gk[i], FALSE)
    }
    tot
  }
}

.shuffle_within <- function(y, g) {
  for (p in unique(g)) {
    i <- which(g == p)
    if (length(i) > 1) y[i] <- y[i][sample.int(length(i))]
  }
  y
}
