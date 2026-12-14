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

val_association <- function(reps = 100, effects = c(0, 0.5, 1, 2), n = 60,
                            L = 1000, theta = 0.005, B = 199) {
  out <- list()
  for (d in effects) for (r in seq_len(reps)) {
    sim <- simulate_coalescent(n, L, theta, seed = 3000 + r)
    net <- tcs(sim$sequences, connect_all = TRUE)
    set.seed(r)
    sp <- pick_split(sim, net)
    if (is.null(sp)) next
    y <- stats::rnorm(n) + d * (names(sim$sequences) %in% sp)
    net$metadata <- data.frame(sample = names(sim$sequences), y = y)
    na <- nested_anova(net, "y", B = B, seed = r)
    lvl <- na$table[is.na(na$table$clade) & na$table$source != "Error", ]
    ts <- tree_scan(net, "y", B = B, seed = r)
    top <- ts$branches[which.max(ts$branches$statistic), ]
    true_haps <- sort(unique(net$assignment[sp]))
    sides <- list(sort(strsplit(top$side_A, ",")[[1]]),
                  sort(strsplit(top$side_B, ",")[[1]]))
    out[[length(out) + 1L]] <- data.frame(
      effect = d, rep = r,
      nested_any_perm = any(lvl$p_perm <= 0.05),
      nested_any_F = any(lvl$p_F <= 0.05, na.rm = TRUE),
      nested_min_perm_bonf = any(lvl$p_bonferroni <= 0.05),
      treescan_any = min(ts$branches$p_adjusted) <= 0.05,
      treescan_localised = any(vapply(sides, identical, TRUE, true_haps)))
  }
  do.call(rbind, out)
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

# Homoplasy: no recombination, gamma rate variation among sites.
val_homoplasy <- function(reps = 100, shapes = c(Inf, 1, 0.3, 0.1), n = 30,
                          L = 800, theta = 0.01, theta_rt = 0.03, B = 199) {
  out <- list()
  for (a in shapes) for (r in seq_len(reps)) {
    sim <- simulate_arg(n, L, theta, gamma_shape = a, seed = 5000 + r)
    net <- tcs(sim$sequences, connect_all = TRUE)
    ct <- compare_to_truth(net, sim)
    hc <- .homoplasy_calls(net, sim)
    na <- .null_association(net, sim, r, B)
    # recombination test on separate networks (higher theta), no recombination
    sim2 <- simulate_arg(n, L, theta_rt, gamma_shape = a, seed = 6000 + r)
    net2 <- tcs(sim2$sequences)
    rt <- recombination_test(net2)
    out[[length(out) + 1L]] <- data.frame(
      gamma_shape = a, rep = r, ct, t(hc), t(na),
      rt_networks = length(unique(net2$haplotypes$network)),
      rt_triplets = nrow(rt),
      rt_false_positive = nrow(rt) > 0 && any(rt$significant))
  }
  do.call(rbind, out)
}

# Recombination: equal rates, rho from 0 upwards.
val_arg_recombination <- function(reps = 100, rhos = c(0, 2, 10, 50), n = 30,
                                  L = 800, theta = 0.01, theta_rt = 0.03, B = 199) {
  out <- list()
  for (rho in rhos) for (r in seq_len(reps)) {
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
    out[[length(out) + 1L]] <- data.frame(
      rho = rho, rep = r, ct, recombinations = sim$recombinations,
      breakpoints = length(sim$breakpoints), t(hc), t(na),
      rt_networks = length(unique(net2$haplotypes$network)),
      rt_triplets = nrow(rt), rt_significant = nrow(sig) > 0,
      rt_breakpoints = length(bp),
      rt_interval_width = if (nrow(sig)) sig$break_before[1] - sig$break_after[1] else NA,
      rt_interval_has_breakpoint = inside, rt_random_interval = baseline)
  }
  do.call(rbind, out)
}

# Run everything ----------------------------------------------------------------
run_validation <- function(out_dir = "tcsR_validation", reps = 100) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  save <- function(x, f) if (!is.null(x)) utils::write.csv(x, file.path(out_dir, f), row.names = FALSE)
  t0 <- Sys.time()
  msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
  msg("network recovery"); save(val_recovery(reps = max(10, reps %/% 2)), "recovery.csv")
  msg("other packages"); save(val_other_packages(reps = max(5, reps %/% 5)), "other_packages.csv")
  msg("parsimony limit"); save(val_limit(), "limit.csv")
  msg("statistics"); save(val_stats(reps = max(10, reps %/% 3)), "stats.csv")
  msg("association tests"); save(val_association(reps = reps), "association.csv")
  msg("recombination"); save(val_recombination(reps = reps), "recombination.csv")
  msg("simulator check"); save(val_arg_simulator(), "arg_simulator.csv")
  msg("homoplasy"); save(val_homoplasy(reps = reps), "homoplasy.csv")
  msg("recombination (coalescent)"); save(val_arg_recombination(reps = reps), "arg_recombination.csv")
  msg("data sets"); save(validate_dataset(system.file("validation", "datasets", package = "tcsR")),
                         "datasets.csv")
  writeLines(c(paste("tcsR", utils::packageVersion("tcsR")), paste("reps", reps),
               paste("minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)),
               format(Sys.time())),
             file.path(out_dir, "run_info.txt"))
  invisible(out_dir)
}
