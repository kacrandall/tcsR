# tcsR validation suite
#
# Simulation studies of network recovery, agreement with other packages,
# type I error and power of the association and recombination tests, plus
# the validation data sets. Run from R:
#
#   source(system.file("validation", "run_validation.R", package = "tcsR"))
#   res <- run_validation(out_dir = "tcsR_validation", reps = 100)
#
# then render the report:
#
#   rmarkdown::render(system.file("validation", "validation_report.Rmd",
#                                 package = "tcsR"),
#                     params = list(results = "tcsR_validation"),
#                     output_dir = "tcsR_validation")
#
# `reps = 100` takes about 20-30 minutes on one core.

suppressMessages(library(tcsR))

# 1. Network recovery against the true genealogy -------------------------
val_recovery <- function(reps = 50, thetas = c(0.001, 0.003, 0.01, 0.03),
                         n = 50, L = 1000, models = c("infinite", "jc")) {
  out <- list()
  for (model in models) for (th in thetas) for (r in seq_len(reps)) {
    sim <- simulate_coalescent(n, L, th, model = model, seed = 1000 * r + round(th * 1e4))
    a <- compare_to_truth(tcs(sim$sequences), sim)
    b <- compare_to_truth(tcs(sim$sequences, connect_all = TRUE), sim)
    names(b) <- paste0("all_", names(b))
    out[[length(out) + 1L]] <- cbind(model = model, theta = th, rep = r, a, b)
  }
  do.call(rbind, out)
}

# 2. Agreement with haplotypes::parsimnet ---------------------------------
val_other_packages <- function(reps = 20, theta = 0.005, n = 30, L = 500) {
  if (!requireNamespace("haplotypes", quietly = TRUE)) return(NULL)
  out <- list()
  for (r in seq_len(reps)) {
    sim <- simulate_coalescent(n, L, theta, seed = 500 + r)
    t1 <- system.time(net <- tcs(sim$sequences))[["elapsed"]]
    m <- do.call(rbind, strsplit(sim$sequences, ""))
    dna <- haplotypes::as.dna(tolower(m))
    t2 <- system.time(pn <- haplotypes::parsimnet(dna, prob = 0.95))[["elapsed"]]
    # parsimnet: total steps over its networks
    pn_len <- sum(vapply(pn@d, function(d) {
      d <- as.matrix(d); sum(d[upper.tri(d)] == 1)
    }, 0))
    out[[r]] <- data.frame(rep = r, true_length = sim$true_length,
                           tcsR_length = igraph::ecount(net$graph),
                           tcsR_networks = length(unique(net$haplotypes$network)),
                           parsimnet_length = pn_len,
                           parsimnet_networks = length(pn@d),
                           tcsR_limit = net$limit, parsimnet_limit = pn@conlimit[1],
                           tcsR_seconds = t1, parsimnet_seconds = t2)
  }
  do.call(rbind, out)
}

# 3. Parsimony limit against haplotypes::steplimit -------------------------
val_limit <- function(L = c(100, 200, 300, 500, 1000, 2000)) {
  if (!requireNamespace("haplotypes", quietly = TRUE)) return(NULL)
  do.call(rbind, lapply(L, function(l) {
    data.frame(sites = l, tcsR = parsimony_limit(l)$limit,
               haplotypes = length(haplotypes::steplimit(l, prob = 0.95)))
  }))
}

# 4. Summary statistics against pegas ---------------------------------------
val_stats <- function(reps = 30, n = 40, L = 800) {
  if (!requireNamespace("pegas", quietly = TRUE) ||
      !requireNamespace("ape", quietly = TRUE)) return(NULL)
  out <- list()
  for (r in seq_len(reps)) {
    th <- c(0.002, 0.005, 0.01)[(r %% 3) + 1]
    sim <- simulate_coalescent(n, L, th, model = "jc", seed = 700 + r)
    st <- diversity_stats(sim$sequences)
    d <- ape::as.DNAbin(do.call(rbind, strsplit(tolower(sim$sequences), "")))
    h <- pegas::haplotype(d)
    out[[r]] <- data.frame(
      rep = r, theta = th,
      pi_tcsR = st$pi, pi_pegas = pegas::nuc.div(d) * L,
      thetaW_tcsR = st$theta_W, thetaW_pegas = pegas::theta.s(d),
      D_tcsR = st$tajima_D, D_pegas = pegas::tajima.test(d)$D,
      Hd_tcsR = st$Hd, Hd_pegas = pegas::hap.div(d))
  }
  do.call(rbind, out)
}

# 5. Association tests: type I error and power ------------------------------
pick_split <- function(sim, net, lo = 0.2, hi = 0.5) {
  n <- length(sim$sequences)
  fr <- vapply(sim$splits, length, 0) / n
  ok <- which(fr >= lo & fr <= hi)
  if (!length(ok)) return(NULL)
  sim$splits[[ok[sample.int(length(ok), 1)]]]
}

# One replicate of the association arm. Every random draw is seeded from the
# replicate index alone, so a replicate gives the same answer however the work
# is divided across cores, and the same genealogy and the same phenotype noise
# are reused at each effect size (a paired design).
.association_rep <- function(r, d, n, L, theta, B) {
  sim <- simulate_coalescent(n, L, theta, seed = 3000 + r)
  net <- tcs(sim$sequences, connect_all = TRUE)
  set.seed(r)
  sp <- pick_split(sim, net)
  if (is.null(sp)) return(NULL)
  y <- stats::rnorm(n) + d * (names(sim$sequences) %in% sp)
  net$metadata <- data.frame(sample = names(sim$sequences), y = y)
  na <- nested_anova(net, "y", B = B, seed = r)
  lvl <- na$table[is.na(na$table$clade) & na$table$source != "Error", ]
  ts <- tree_scan(net, "y", B = B, seed = r)
  top <- ts$branches[which.max(ts$branches$statistic), ]
  true_haps <- sort(unique(net$assignment[sp]))
  sides <- list(sort(strsplit(top$side_A, ",")[[1]]),
                sort(strsplit(top$side_B, ",")[[1]]))
  data.frame(
    effect = d, rep = r,
    nested_any_perm = any(lvl$p_perm <= 0.05),
    nested_any_F = any(lvl$p_F <= 0.05, na.rm = TRUE),
    nested_min_perm_bonf = any(lvl$p_bonferroni <= 0.05),
    treescan_any = min(ts$branches$p_adjusted) <= 0.05,
    treescan_localised = any(vapply(sides, identical, TRUE, true_haps)))
}

val_association <- function(reps = 100, effects = c(0, 0.5, 1, 2), n = 60,
                            L = 1000, theta = 0.005, B = 199, cores = 1L) {
  out <- lapply(effects, function(d)
    .reps(function(r) .association_rep(r, d, n, L, theta, B), reps, cores))
  do.call(rbind, out)
}

# Table 5 with a 95% Wilson interval on every rate. Each entry is one binary
# outcome per replicate, so Wilson is the right interval throughout.
table5_summary <- function(association) {
  as_ <- if (is.character(association)) utils::read.csv(association) else association
  cols <- c(nested_any_perm = "Nested ANOVA, any level (permutation)",
            nested_any_F = "Nested ANOVA, any level (F)",
            nested_min_perm_bonf = "Nested ANOVA, Bonferroni",
            treescan_any = "Tree scan (step-down minP)",
            treescan_localised = "Tree scan localises the true branch")
  fmt <- function(k, n) {
    ci <- .wilson(k, n)
    sprintf("%.3f [%.3f, %.3f]", k / n, ci[1], ci[2])
  }
  rows <- lapply(sort(unique(as_$effect)), function(d) {
    x <- as_[as_$effect == d, ]
    out <- data.frame(effect = d, replicates = nrow(x), stringsAsFactors = FALSE)
    for (cn in names(cols)) out[[cn]] <- fmt(sum(x[[cn]]), nrow(x))
    out
  })
  out <- do.call(rbind, rows)
  names(out) <- c("Effect (SD)", "Reps", unname(cols))
  out
}

# 6. Recombination test -------------------------------------------------------
sim_clusters <- function(seed, L = 800, div = 40, recomb = TRUE, size = 5) {
  set.seed(seed)
  bases <- c("A", "C", "G", "T")
  mut <- function(s, k) {
    i <- sample(L, k); s[i] <- vapply(s[i], function(b) sample(setdiff(bases, b), 1), "")
    s
  }
  anc <- sample(bases, L, TRUE)
  P <- lapply(1:4, function(i) mut(anc, div))
  bp <- sample(round(L * 0.25):round(L * 0.75), 1)
  if (recomb) P[[4]] <- c(P[[1]][1:bp], P[[2]][(bp + 1):L])
  P[[4]] <- mut(P[[4]], 3)              # some mutations after the event
  seqs <- unlist(lapply(1:4, function(i) {
    x <- replicate(size, paste(mut(P[[i]], 1), collapse = ""))
    names(x) <- paste0("c", i, "_", seq_len(size)); x
  }))
  list(sequences = seqs, breakpoint = bp)
}

val_recombination <- function(reps = 100, divs = c(20, 40, 80)) {
  out <- list()
  for (div in divs) for (rec in c(FALSE, TRUE)) for (r in seq_len(reps)) {
    s <- sim_clusters(9000 + r, div = div, recomb = rec)
    net <- tcs(s$sequences)
    rt <- recombination_test(net)
    rec_net <- net$haplotypes$network[match(net$assignment[["c4_1"]], net$haplotypes$id)]
    sig <- if (nrow(rt)) rt[rt$significant, ] else rt
    hit <- nrow(sig) > 0 && any(sig$recombinant == rec_net)
    bp_err <- if (hit) {
      top <- sig[sig$recombinant == rec_net, ][1, ]
      if (!is.na(top$break_after) && !is.na(top$break_before))
        max(0, top$break_after - s$breakpoint, s$breakpoint + 1 - top$break_before) else NA
    } else NA
    out[[length(out) + 1L]] <- data.frame(
      divergence = div, recombinant = rec, rep = r,
      networks = length(unique(net$haplotypes$network)),
      any_significant = nrow(sig) > 0, correct_network = hit,
      breakpoint_error = bp_err,
      breakpoint_width = if (hit) unname(diff(unlist(sig[sig$recombinant == rec_net, ][1, c("break_after", "break_before")]))) else NA)
  }
  do.call(rbind, out)
}

# 7. Homoplasy and recombination (simulate_arg) --------------------------------
# Check the simulator itself: mean number of mutations against theta * a_n
# and recombination events against msprime (see the report).
val_arg_simulator <- function(reps = 300, n = 10, L = 200, theta = 0.01, rho = 5) {
  a_n <- sum(1 / seq_len(n - 1))
  m0 <- vapply(seq_len(reps), function(r) simulate_arg(n, L, theta, seed = r)$true_length, 0)
  r1 <- lapply(seq_len(reps), function(r) simulate_arg(n, L, theta, rho = rho, seed = r))
  data.frame(
    quantity = c("mutations, rho = 0", "mutations, rho = 5", "recombination events, rho = 5"),
    simulated = c(mean(m0), mean(vapply(r1, `[[`, 0, "true_length")),
                  mean(vapply(r1, `[[`, 0, "recombinations"))),
    se = c(stats::sd(m0), stats::sd(vapply(r1, `[[`, 0, "true_length")),
           stats::sd(vapply(r1, `[[`, 0, "recombinations"))) / sqrt(reps),
    expected = c(theta * L * a_n, theta * L * a_n, NA),
    msprime = c(NA, NA, 15.11), msprime_se = c(NA, NA, 0.21),
    reps = reps)
}

# Sites that tcsR calls homoplastic against the sites that truly mutated
# more than once.
.homoplasy_calls <- function(net, sim) {
  hs <- homoplasy_sites(net)
  called <- hs$site
  firm <- hs$site[!hs$loop_only]
  truth <- sim$homoplasy_sites
  c(true_homoplasy_sites = length(truth), called = length(called),
    called_correct = sum(called %in% truth),
    called_outside_loops = length(firm), correct_outside_loops = sum(firm %in% truth))
}

# Null phenotype: share of runs with a significant nested ANOVA (Bonferroni)
# and tree scan (family-wise).
.null_association <- function(net, sim, r, B) {
  set.seed(r)
  net$metadata <- data.frame(sample = names(sim$sequences),
                             y = stats::rnorm(length(sim$sequences)))
  na <- nested_anova(net, "y", B = B, seed = r)
  lvl <- na$table[is.na(na$table$clade) & na$table$source != "Error", ]
  ts <- tree_scan(net, "y", B = B, seed = r)
  c(nested_bonferroni = any(lvl$p_bonferroni <= 0.05),
    treescan = min(ts$branches$p_adjusted) <= 0.05)
}

# Run replicates, in parallel when more than one core is asked for. Seeds are
# a function of the replicate index alone, so results do not depend on `cores`.
.reps <- function(f, reps, cores = 1L) {
  idx <- seq_len(reps)
  out <- if (cores > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(idx, f, mc.cores = cores)
  } else lapply(idx, f)
  bad <- vapply(out, inherits, TRUE, "try-error")
  if (any(bad)) stop("replicate(s) failed: ", conditionMessage(attr(out[[which(bad)[1]]], "condition")))
  do.call(rbind, out)
}

# One replicate of the homoplasy arm: no recombination, gamma rate variation.
.homoplasy_rep <- function(r, a, n, L, theta, theta_rt, B) {
  sim <- simulate_arg(n, L, theta, gamma_shape = a, seed = 5000 + r)
  net <- tcs(sim$sequences, connect_all = TRUE)
  ct <- compare_to_truth(net, sim)
  hc <- .homoplasy_calls(net, sim)
  na <- .null_association(net, sim, r, B)
  # recombination test on separate networks (higher theta), no recombination
  sim2 <- simulate_arg(n, L, theta_rt, gamma_shape = a, seed = 6000 + r)
  net2 <- tcs(sim2$sequences)
  rt <- recombination_test(net2)
  data.frame(
    gamma_shape = a, rep = r, ct, t(hc), t(na),
    rt_networks = length(unique(net2$haplotypes$network)),
    rt_triplets = nrow(rt),
    rt_false_positive = nrow(rt) > 0 && any(rt$significant))
}

# Homoplasy: no recombination, gamma rate variation among sites.
val_homoplasy <- function(reps = 100, shapes = c(Inf, 1, 0.3, 0.1), n = 30,
                          L = 800, theta = 0.01, theta_rt = 0.03, B = 199,
                          cores = 1L) {
  do.call(rbind, lapply(shapes, function(a)
    .reps(function(r) .homoplasy_rep(r, a, n, L, theta, theta_rt, B), reps, cores)))
}

# One replicate of the recombination arm: equal rates, rho as given.
.recomb_rep <- function(r, rho, n, L, theta, theta_rt, B) {
  sim <- simulate_arg(n, L, theta, rho = rho, seed = 7000 + r)
  net <- tcs(sim$sequences, connect_all = TRUE)
  ct <- compare_to_truth(net, sim)
  hc <- .homoplasy_calls(net, sim)
  na <- .null_association(net, sim, r, B)
  sim2 <- simulate_arg(n, L, theta_rt, rho = rho, seed = 8000 + r)
  net2 <- tcs(sim2$sequences)
  rt <- recombination_test(net2)
  sig <- if (nrow(rt)) rt[rt$significant, ] else rt
  bp <- sim2$breakpoints
  inside <- baseline <- NA
  if (nrow(sig) && !is.na(sig$break_after[1]) && !is.na(sig$break_before[1])) {
    lo <- sig$break_after[1]; hi <- sig$break_before[1]
    inside <- any(bp > lo & bp <= hi)
    # chance that a random interval of the same width holds a breakpoint
    w <- hi - lo
    starts <- seq_len(max(1, L - w))
    baseline <- mean(vapply(starts, function(s0) any(bp > s0 & bp <= s0 + w), TRUE))
  }
  data.frame(
    rho = rho, rep = r, ct, recombinations = sim$recombinations,
    breakpoints = length(sim$breakpoints), t(hc), t(na),
    rt_networks = length(unique(net2$haplotypes$network)),
    rt_triplets = nrow(rt), rt_significant = nrow(sig) > 0,
    rt_breakpoints = length(bp),
    rt_interval_width = if (nrow(sig)) sig$break_before[1] - sig$break_after[1] else NA,
    rt_interval_has_breakpoint = inside, rt_random_interval = baseline)
}

# Recombination: equal rates, rho from 0 upwards.
val_arg_recombination <- function(reps = 100, rhos = c(0, 2, 10, 50), n = 30,
                                  L = 800, theta = 0.01, theta_rt = 0.03, B = 199,
                                  cores = 1L) {
  do.call(rbind, lapply(rhos, function(rho)
    .reps(function(r) .recomb_rep(r, rho, n, L, theta, theta_rt, B), reps, cores)))
}

# Statistics with no comparison in val_stats(): Fay and Wu's H, Harpending's
# raggedness, Ramos-Onsins and Rozas' R2, Hudson's Fst, Phi_ST and Snn.
# Each is checked against an independent route: pegas where pegas implements
# the same quantity, and otherwise a second implementation written from the
# published definition by a different method (sequence loops rather than the
# package's distance matrix, or the site-frequency spectrum rather than
# pairwise counts).
val_stats_extra <- function(reps = 30, n = 20, L = 400, theta = 0.01) {
  # independent Fst (Hudson, Slatkin and Maddison 1992 eq. 3) from sequences
  ind_fst <- function(seqs, g) {
    sp <- strsplit(seqs, "")
    diff2 <- function(i, j) sum(sp[[i]] != sp[[j]])
    lv <- unique(g)
    wi <- unlist(lapply(lv, function(l) {
      k <- which(g == l)
      if (length(k) < 2) return(NULL)
      mean(unlist(lapply(seq_along(k)[-length(k)], function(a)
        vapply((a + 1):length(k), function(b) diff2(k[a], k[b]), 0))))
    }))
    k1 <- which(g == lv[1]); k2 <- which(g == lv[2])
    hb <- mean(unlist(lapply(k1, function(a) vapply(k2, function(b) diff2(a, b), 0))))
    if (hb == 0) 0 else 1 - mean(wi) / hb
  }
  # independent Snn (Hudson 2000): per sequence, share of its nearest
  # neighbours in the same group, averaged; ties shared as in the definition
  ind_snn <- function(seqs, g) {
    sp <- strsplit(seqs, "")
    N <- length(seqs)
    d <- matrix(0, N, N)
    for (i in seq_len(N)) for (j in seq_len(N)) if (i != j) d[i, j] <- sum(sp[[i]] != sp[[j]])
    mean(vapply(seq_len(N), function(i) {
      o <- setdiff(seq_len(N), i)
      nn <- o[d[i, o] == min(d[i, o])]
      mean(g[nn] == g[i])
    }, 0))
  }
  # independent Fay and Wu theta_H and pi from the unfolded spectrum
  sfs <- function(seqs, og) {
    sp <- do.call(rbind, strsplit(seqs, ""))
    o <- strsplit(og, "")[[1]]
    nn <- nrow(sp)
    xi <- integer(nn)
    for (s in seq_len(ncol(sp))) {
      col <- sp[, s]
      if (any(!col %in% c("A", "C", "G", "T")) || !o[s] %in% c("A", "C", "G", "T")) next
      der <- sum(col != o[s])
      if (der > 0 && der < nn) xi[der] <- xi[der] + 1L
    }
    i <- seq_len(nn)
    list(theta_H = sum(2 * i^2 * xi) / (nn * (nn - 1)),
         pi = sum(2 * i * (nn - i) * xi) / (nn * (nn - 1)))
  }
  out <- list()
  for (r in seq_len(reps)) {
    sim <- simulate_coalescent(n + 1, L, theta, seed = 400 + r)
    seqs <- sim$sequences
    og <- names(seqs)[n + 1L]
    ingroup <- seqs[seq_len(n)]
    g <- rep(c("A", "B"), length.out = n)
    ds <- diversity_stats(seqs, outgroup = og)
    dsi <- diversity_stats(ingroup)
    # pegas comparisons
    xb <- ape::as.DNAbin(do.call(rbind, strsplit(ingroup, "")))
    rownames(xb) <- names(ingroup)
    r2_pegas <- as.numeric(pegas::R2.test(xb, B = 0, plot = FALSE, quiet = TRUE))[1]
    mm <- as.numeric(table(factor(ape::dist.dna(xb, model = "N", pairwise.deletion = TRUE),
                                  levels = 0:max(ape::dist.dna(xb, model = "N")))))
    f <- mm / sum(mm)
    rag_pegas <- sum(diff(c(f, 0))^2)
    # structure
    md <- data.frame(sample = names(ingroup), pop = g)
    net <- tcs(ingroup, metadata = md)
    am <- amova_test(net, "pop", B = 0)
    pf <- pairwise_fst(net, "pop", B = 0)
    sn <- snn_test(net, "pop", B = 0)
    D <- as.matrix(ape::dist.dna(xb, model = "N", pairwise.deletion = TRUE))
    # pegas::amova squares the distances it is given, whereas Excoffier et al.
    # (1992) enter the number of differences directly as the squared distance
    # (the Arlequin convention tcsR follows), so pegas is given sqrt(D).
    dd <- stats::as.dist(sqrt(D))
    pop <- factor(g)
    am_pegas <- pegas::amova(dd ~ pop, nperm = 0)
    sig <- as.numeric(am_pegas$varcomp)
    phi_pegas <- sig[1] / sum(sig)
    sp <- sfs(ingroup, seqs[[og]])
    out[[length(out) + 1L]] <- data.frame(
      rep = r,
      fay_wu_H = ds$fay_wu_H,
      fay_wu_H_independent = dsi$pi - sp$theta_H,
      pi_pairwise = dsi$pi, pi_from_spectrum = sp$pi,
      raggedness = dsi$raggedness, raggedness_pegas = rag_pegas,
      R2 = dsi$R2, R2_pegas = r2_pegas,
      fst = pf$fst, fst_independent = ind_fst(ingroup, g),
      phi_st = am$phi_st, phi_st_pegas = as.numeric(phi_pegas),
      snn = sn$snn, snn_independent = ind_snn(ingroup, g))
  }
  d <- do.call(rbind, out)
  data.frame(
    statistic = c("Fay and Wu's H", "pi (spectrum identity)", "raggedness, r",
                  "R2", "Hudson's Fst", "Phi_ST", "Snn"),
    compared_with = c("site-frequency spectrum, independent code",
                      "site-frequency spectrum identity",
                      "pegas (MMD counts)", "pegas (R2.test)",
                      "independent code from Hudson et al. (1992) eq. 3",
                      "pegas (amova, squared-distance convention reconciled)",
                      "independent code from Hudson (2000)"),
    max_abs_difference = c(
      max(abs(d$fay_wu_H - d$fay_wu_H_independent)),
      max(abs(d$pi_pairwise - d$pi_from_spectrum)),
      max(abs(d$raggedness - d$raggedness_pegas)),
      max(abs(d$R2 - d$R2_pegas)),
      max(abs(d$fst - d$fst_independent)),
      max(abs(d$phi_st - d$phi_st_pegas)),
      max(abs(d$snn - d$snn_independent))),
    reps = reps)
}

# NGS reads to network, end to end. The external callers are not bundled, so
# the caller leg runs only where they are installed and is otherwise recorded
# as skipped; the propagation leg always runs, and measures how much of the
# network is lost when a caller recovers only some of the haplotypes, at the
# recall actually observed for CliqueSNV on the influenza benchmark.
# The full experiment with the real callers (CliqueSNV and VILOCA, scored
# against the true genealogy and the true-haplotype network) is
# inst/validation/reads_to_network/, run weekly by the validation workflow.
val_ngs_end_to_end <- function(reps = 10, n = 10, L = 1200, thetas = c(0.005, 0.02),
                               coverage = 500, read_length = 250,
                               recalls = c(0.2, 0.5, 0.8)) {
  have <- tryCatch(available_callers(), error = function(e) character(0))
  have <- if (is.data.frame(have)) as.character(have$caller[have$available]) else character(0)
  out <- list()
  for (theta in thetas) for (r in seq_len(reps)) {
    sim <- simulate_coalescent(n, L, theta, seed = 9000 + r)
    reads <- simulate_reads(sim, coverage = coverage, read_length = read_length,
                            out_dir = tempfile("reads"), seed = r)
    truth <- reads$haplotypes
    net_true <- tcs(truth, connect_all = TRUE)
    # caller leg
    for (cl in have) {
      sc <- tryCatch({
        bam <- map_reads(reads$fastq1, reference = reads$reference,
                         out_dir = tempfile("bam"))
        cal <- call_haplotypes(bam, reads$reference, caller = cl)
        score_calls(cal, reads)
      }, error = function(e) NULL)
      if (!is.null(sc)) out[[length(out) + 1L]] <- data.frame(
        theta = theta, rep = r, leg = "caller", caller = cl, recall_set = NA_real_, sc,
        split_recall_vs_true_network = NA_real_)
    }
    # propagation leg: keep a share of the haplotypes, by frequency rank
    for (keep in recalls) {
      k <- max(2L, round(keep * length(truth)))
      sub <- truth[order(reads$frequencies, decreasing = TRUE)][seq_len(k)]
      net_sub <- tcs(sub, connect_all = TRUE)
      sr <- .split_overlap(net_sub, net_true)
      out[[length(out) + 1L]] <- data.frame(
        theta = theta, rep = r, leg = "propagation", caller = NA_character_,
        recall_set = keep,
        true_haplotypes = length(truth), called_haplotypes = k,
        recovered = k, recall = k / length(truth),
        precision = 1, spurious = 0L,
        frequency_error = sum(sort(reads$frequencies, decreasing = TRUE)[-seq_len(k)]),
        split_recall_vs_true_network = sr)
    }
  }
  do.call(rbind, out)
}

# Share of the splits of the full-data network, restricted to the haplotypes
# that both networks contain, that the reduced network also shows.
.split_overlap <- function(net, full) {
  keys <- function(nt, universe) {
    g <- nt$graph
    hp <- nt$haplotypes
    sampled <- igraph::V(g)$name[igraph::V(g)$type == "sampled"]
    members <- split(names(nt$assignment), unname(nt$assignment))
    hp <- hp
    br <- as.integer(igraph::bridges(g))
    ks <- vapply(br, function(e) {
      h <- igraph::delete_edges(g, e)
      cm <- igraph::components(h)$membership
      v <- igraph::ends(g, e, names = FALSE)[1]
      side <- intersect(igraph::V(g)$name[cm == cm[v]], sampled)
      s <- sort(intersect(unlist(members[side], use.names = FALSE), universe))
      other <- sort(setdiff(universe, s))
      if (length(s) > length(other) ||
          (length(s) == length(other) &&
           paste(s, collapse = ",") > paste(other, collapse = ","))) s <- other
      if (length(s) < 2 || length(s) > length(universe) - 2) return(NA_character_)
      paste(s, collapse = ",")
    }, "")
    unique(stats::na.omit(ks))
  }
  universe <- intersect(names(net$assignment), names(full$assignment))
  if (length(universe) < 4) return(NA_real_)
  kf <- keys(full, universe)
  kn <- keys(net, universe)
  if (!length(kf)) return(NA_real_)
  mean(kf %in% kn)
}

# Table 2 of the manuscript, with uncertainty. The `gamma shape = Inf` row of
# the homoplasy arm and the `rho = 0` row of the recombination arm are the
# same condition (no recombination, equal rates among sites) drawn with
# different seeds, so they are pooled into one row and the difference between
# the two draws is reported separately by `table2_noise_floor()` as an
# empirical noise floor for every other entry in the table.
#
# Proportions of replicates (the type I error columns) get Wilson intervals.
# Ratios pooled over sites (homoplasy recall and precision) get a replicate
# bootstrap interval, because sites within a replicate are not independent.
# Means get a normal interval from the replicate standard error.
.wilson <- function(k, n, conf = 0.95) {
  if (n == 0) return(c(NA, NA))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  p <- k / n
  d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d)
}
.mean_ci <- function(x, conf = 0.95) {
  x <- x[!is.na(x)]
  if (!length(x)) return(c(NA, NA))
  se <- stats::sd(x) / sqrt(length(x))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  c(mean(x) - z * se, mean(x) + z * se)
}
.ratio_boot <- function(num, den, B = 2000, conf = 0.95, seed = 1) {
  ok <- !is.na(num) & !is.na(den)
  num <- num[ok]; den <- den[ok]
  if (!length(num) || sum(den) == 0) return(c(NA, NA))
  set.seed(seed)
  n <- length(num)
  bs <- vapply(seq_len(B), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    if (sum(den[i]) == 0) NA_real_ else sum(num[i]) / sum(den[i])
  }, 0)
  stats::quantile(bs, c((1 - conf) / 2, 1 - (1 - conf) / 2), na.rm = TRUE,
                  names = FALSE)
}
.fmt <- function(est, ci, digits = 2) {
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
          est, ci[1], ci[2])
}

.table2_row <- function(x, label) {
  n <- nrow(x)
  es <- mean(x$excess_steps); lo <- mean(x$loops)
  sr <- mean(x$split_recall, na.rm = TRUE)
  rec_n <- x$called_correct; rec_d <- x$true_homoplasy_sites
  pre_n <- x$correct_outside_loops; pre_d <- x$called_outside_loops
  na_k <- sum(x$nested_bonferroni); ts_k <- sum(x$treescan)
  rt <- if ("rt" %in% names(x)) x$rt else
    if ("rt_false_positive" %in% names(x)) x$rt_false_positive else x$rt_significant
  data.frame(
    condition = label, replicates = n,
    excess_steps = .fmt(es, .mean_ci(x$excess_steps)),
    loops = .fmt(lo, .mean_ci(x$loops)),
    split_recall = .fmt(sr, .mean_ci(x$split_recall), 3),
    homoplastic_recalled = .fmt(sum(rec_n) / max(1, sum(rec_d)),
                                .ratio_boot(rec_n, rec_d)),
    precision_outside_loops = .fmt(sum(pre_n) / max(1, sum(pre_d)),
                                   .ratio_boot(pre_n, pre_d)),
    nested_anova_bonferroni = .fmt(na_k / n, .wilson(na_k, n)),
    tree_scan = .fmt(ts_k / n, .wilson(ts_k, n)),
    recombination_test = .fmt(mean(rt), .wilson(sum(rt), n)),
    check.names = FALSE)
}

table2_summary <- function(homoplasy, arg_recombination) {
  ho <- if (is.character(homoplasy)) utils::read.csv(homoplasy) else homoplasy
  ar <- if (is.character(arg_recombination)) utils::read.csv(arg_recombination) else arg_recombination
  # the two arms name the recombination-test column differently
  common <- intersect(setdiff(names(ho), "gamma_shape"), names(ar))
  a <- ho[!is.finite(ho$gamma_shape) | ho$gamma_shape > 1e8, common]
  a$rt <- ho$rt_false_positive[!is.finite(ho$gamma_shape) | ho$gamma_shape > 1e8]
  b <- ar[ar$rho == 0, common]
  b$rt <- ar$rt_significant[ar$rho == 0]
  shared <- rbind(a, b)
  rows <- list(.table2_row(shared, "No recombination, equal rates (pooled)"))
  for (a in sort(unique(ho$gamma_shape[is.finite(ho$gamma_shape) & ho$gamma_shape < 1e8]),
                 decreasing = TRUE)) {
    rows[[length(rows) + 1L]] <- .table2_row(ho[ho$gamma_shape == a, ],
                                             paste("Gamma shape =", a))
  }
  for (rh in sort(unique(ar$rho[ar$rho > 0]))) {
    rows[[length(rows) + 1L]] <- .table2_row(ar[ar$rho == rh, ],
                                             paste("rho =", rh))
  }
  do.call(rbind, rows)
}

# The same condition drawn twice: the difference between the two draws bounds
# the Monte Carlo noise on every entry of Table 2.
table2_noise_floor <- function(homoplasy, arg_recombination) {
  ho <- if (is.character(homoplasy)) utils::read.csv(homoplasy) else homoplasy
  ar <- if (is.character(arg_recombination)) utils::read.csv(arg_recombination) else arg_recombination
  a <- ho[is.infinite(ho$gamma_shape) | ho$gamma_shape > 1e8, ]
  b <- ar[ar$rho == 0, ]
  q <- function(x, rt_col) c(
    excess_steps = mean(x$excess_steps), loops = mean(x$loops),
    split_recall = mean(x$split_recall, na.rm = TRUE),
    homoplastic_recalled = sum(x$called_correct) / max(1, sum(x$true_homoplasy_sites)),
    precision_outside_loops = sum(x$correct_outside_loops) / max(1, sum(x$called_outside_loops)),
    nested_anova_bonferroni = mean(x$nested_bonferroni),
    tree_scan = mean(x$treescan),
    recombination_test = mean(x[[rt_col]]))
  qa <- q(a, "rt_false_positive"); qb <- q(b, "rt_significant")
  data.frame(quantity = names(qa), gamma_shape_Inf = unname(qa),
             rho_0 = unname(qb), difference = unname(abs(qa - qb)),
             replicates_each = c(nrow(a)))
}

# Standing check that the numbers in the manuscript are still what the code
# produces. `inst/validation/expected.csv` holds one row per published value
# (table, row, quantity, value, tolerance); `check_published_tables()`
# recomputes each from the CSVs a run wrote and fails if any has moved.
check_published_tables <- function(out_dir = "tcsR_validation",
                                   expected = system.file("validation", "expected.csv",
                                                          package = "tcsR"),
                                   quiet = FALSE) {
  if (!nzchar(expected) || !file.exists(expected)) stop("expected.csv not found")
  exp <- utils::read.csv(expected, stringsAsFactors = FALSE)
  rd <- function(f) {
    p <- file.path(out_dir, f)
    if (file.exists(p)) utils::read.csv(p) else NULL
  }
  ho <- rd("homoplasy.csv"); ar <- rd("arg_recombination.csv")
  rec <- rd("recovery.csv"); st <- rd("stats.csv"); as_ <- rd("association.csv")
  xt <- rd("stats_extra.csv")
  got <- rep(NA_real_, nrow(exp))
  for (i in seq_len(nrow(exp))) {
    got[i] <- tryCatch(switch(
      exp$table[i],
      "1" = {
        d <- rec[rec$model == exp$row[i] & abs(rec$theta - as.numeric(exp$subrow[i])) < 1e-12, ]
        mean(d[[exp$quantity[i]]], na.rm = TRUE)
      },
      "2" = {
        d <- if (grepl("^rho", exp$row[i])) {
               x <- ar[ar$rho == as.numeric(sub("rho=", "", exp$row[i])), ]
               x$rt <- x$rt_significant
               x
             } else if (exp$row[i] == "pooled") {
               common <- intersect(setdiff(names(ho), "gamma_shape"), names(ar))
               inf <- !is.finite(ho$gamma_shape) | ho$gamma_shape > 1e8
               a <- ho[inf, common]; a$rt <- ho$rt_false_positive[inf]
               b <- ar[ar$rho == 0, common]; b$rt <- ar$rt_significant[ar$rho == 0]
               rbind(a, b)
             } else {
               x <- ho[ho$gamma_shape == as.numeric(sub("shape=", "", exp$row[i])), ]
               x$rt <- x$rt_false_positive
               x
             }
        switch(exp$quantity[i],
               homoplastic_recalled = sum(d$called_correct) / max(1, sum(d$true_homoplasy_sites)),
               precision_outside_loops = sum(d$correct_outside_loops) /
                 max(1, sum(d$called_outside_loops)),
               recombination_test = mean(d$rt, na.rm = TRUE),
               mean(d[[exp$quantity[i]]], na.rm = TRUE))
      },
      "4" = max(abs(st[[paste0(exp$quantity[i], "_tcsR")]] -
                      st[[paste0(exp$quantity[i], "_pegas")]])),
      "4b" = xt$max_abs_difference[xt$statistic == exp$row[i]],
      "5" = {
        d <- as_[abs(as_$effect - as.numeric(exp$row[i])) < 1e-12, ]
        mean(d[[exp$quantity[i]]], na.rm = TRUE)
      },
      stop("unknown table ", exp$table[i])), error = function(e) NA_real_)
  }
  res <- data.frame(exp, observed = got,
                    difference = abs(got - exp$value),
                    pass = !is.na(got) & abs(got - exp$value) <= exp$tolerance,
                    stringsAsFactors = FALSE)
  if (!quiet) {
    bad <- res[!res$pass, ]
    if (nrow(bad)) {
      message("FAILED ", nrow(bad), " of ", nrow(res), " published values:")
      print(bad[, c("table", "row", "quantity", "value", "observed", "tolerance")])
    } else message("all ", nrow(res), " published values reproduced")
  }
  invisible(res)
}

# Run everything ----------------------------------------------------------------
run_validation <- function(out_dir = "tcsR_validation", reps = 100,
                           table2_reps = 500, assoc_reps = 500, cores = 1L) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  save <- function(x, f) if (!is.null(x)) utils::write.csv(x, file.path(out_dir, f), row.names = FALSE)
  t0 <- Sys.time()
  msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
  msg("network recovery"); save(val_recovery(reps = max(10, reps %/% 2)), "recovery.csv")
  msg("other packages"); save(val_other_packages(reps = max(5, reps %/% 5)), "other_packages.csv")
  msg("parsimony limit"); save(val_limit(), "limit.csv")
  msg("statistics"); save(val_stats(reps = max(10, reps %/% 3)), "stats.csv")
  msg("statistics (no pegas equivalent)")
  save(val_stats_extra(reps = max(10, reps %/% 3)), "stats_extra.csv")
  msg("association tests")
  save(val_association(reps = assoc_reps, cores = cores), "association.csv")
  msg("recombination"); save(val_recombination(reps = reps), "recombination.csv")
  msg("simulator check"); save(val_arg_simulator(), "arg_simulator.csv")
  msg("homoplasy"); save(val_homoplasy(reps = table2_reps, cores = cores), "homoplasy.csv")
  msg("recombination (coalescent)")
  save(val_arg_recombination(reps = table2_reps, cores = cores), "arg_recombination.csv")
  msg("NGS reads end to end"); save(val_ngs_end_to_end(reps = max(5, reps %/% 10)), "ngs_end_to_end.csv")
  msg("data sets"); save(validate_dataset(system.file("validation", "datasets", package = "tcsR")),
                         "datasets.csv")
  msg("table 2 summary")
  save(table2_summary(file.path(out_dir, "homoplasy.csv"),
                      file.path(out_dir, "arg_recombination.csv")), "table2.csv")
  save(table2_noise_floor(file.path(out_dir, "homoplasy.csv"),
                          file.path(out_dir, "arg_recombination.csv")),
       "table2_noise_floor.csv")
  msg("table 5 summary")
  save(table5_summary(file.path(out_dir, "association.csv")), "table5.csv")
  writeLines(c(paste("tcsR", utils::packageVersion("tcsR")), paste("reps", reps),
               paste("table2_reps", table2_reps),
               paste("minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)),
               format(Sys.time())),
             file.path(out_dir, "run_info.txt"))
  invisible(out_dir)
}
