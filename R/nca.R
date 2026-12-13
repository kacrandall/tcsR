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

#' Nested clade analysis
#'
#' Tests, within each nesting clade, whether its subclades differ in a
#' phenotype or trait, by permutation (Templeton and Sing 1993). A numeric
#' column is tested with the one-way ANOVA F statistic among subclades; a
#' categorical one (for example geographic location or disease status) with
#' the contingency chi-square of subclade by category. Observations are
#' permuted among the subclades of each clade.
#'
#' Clades with fewer than two subclades holding data, or with no variation
#' in the variable, are not tested.
#'
#' @param net A `tcs_network` with metadata.
#' @param variable Metadata column to test.
#' @param design Optional [nest_clades()] result (computed if missing).
#' @param B Number of permutations.
#' @param seed Random seed.
#' @return A data frame with one row per tested clade: `clade`, `level`,
#'   number of subclades and observations, the statistic and permutation
#'   p-value. The design is attached as attribute `design`.
#' @references Templeton AR, Sing CF (1993) Genetics 134:659-669.
#'   Templeton AR, Routman E, Phillips CA (1995) Genetics 140:767-782.
#' @export
nca_test <- function(net, variable, design = NULL, B = 999, seed = 1) {
  if (is.null(design)) design <- nest_clades(net)
  set.seed(seed)
  s <- net$samples
  if (any(abs(s$weight - round(s$weight)) > 1e-8)) {
    stop("nested clade analysis needs sequence counts, not NGS frequencies")
  }
  s <- s[rep(seq_len(nrow(s)), round(s$weight)), , drop = FALSE]
  y <- .sequence_meta(s, net$metadata, variable)
  ok <- !is.na(y)
  s <- s[ok, ]; y <- y[ok]
  numeric_y <- is.numeric(y)
  cl <- design$clades
  out <- list()
  for (r in which(cl$level >= 1)) {
    kids <- which(cl$parent == cl$clade[r] & cl$level == cl$level[r] - 1L)
    if (cl$level[r] == 1L) {
      # subclades of 1-step clades are haplotypes
      sub <- lapply(cl$members[[r]], identity)
      sub_names <- cl$members[[r]]
    } else {
      sub <- cl$members[kids]
      sub_names <- cl$clade[kids]
    }
    has <- vapply(sub, function(m) any(s$haplotype %in% m), TRUE)
    sub <- sub[has]; sub_names <- sub_names[has]
    if (length(sub) < 2) next
    gi <- rep(NA_integer_, nrow(s))
    for (k in seq_along(sub)) gi[s$haplotype %in% sub[[k]]] <- k
    i <- !is.na(gi)
    yy <- y[i]; gg <- gi[i]
    if (length(unique(yy)) < 2) next
    yv <- if (numeric_y) yy else as.integer(factor(yy))
    obs <- .assoc_stat(yv, gg, numeric_y)
    perm <- vapply(seq_len(B), function(b) .assoc_stat(sample(yv), gg, numeric_y), 0)
    out[[length(out) + 1L]] <- data.frame(
      clade = cl$clade[r], level = cl$level[r],
      subclades = paste(sub_names, collapse = ","), n_subclades = length(sub),
      n = length(yy), statistic = obs,
      p_value = (sum(perm >= obs - 1e-10) + 1) / (B + 1),
      stringsAsFactors = FALSE)
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame()
  attr(res, "design") <- design
  attr(res, "test") <- if (numeric_y) "ANOVA F (permutation)" else
    "contingency chi-square (permutation)"
  res
}
