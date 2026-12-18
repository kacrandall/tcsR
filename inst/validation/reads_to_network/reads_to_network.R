# Reads to network, end to end.
#
# A truth genealogy is simulated, reads are simulated from its haplotypes,
# haplotypes are called from the reads with CliqueSNV and VILOCA, a network
# is built from the called haplotypes, and that network is compared with the
# true genealogy and with the network built from the true haplotypes. The
# difference between the two networks is the error the calling step adds.
#
# Needs minimap2, samtools, CliqueSNV and VILOCA on the PATH, for example
#   micromamba create -n tcsr-ngs -c conda-forge -c bioconda \
#     cliquesnv=2.0.3 viloca=1.2.0 minimap2 samtools
# Run from the package root:
#   Rscript inst/validation/reads_to_network/reads_to_network.R [reps] [out_dir]

library(tcsR)

# Bipartitions of the true haplotypes that each bridge of a network implies.
# `members` maps each network input name to the true haplotypes it stands
# for; a true haplotype is placed on the side of the bridge its node is on.
.net_splits <- function(net, members, universe) {
  if (is.null(net)) return(character(0))
  g <- net$graph
  node_of <- net$assignment[names(members)]
  br <- as.integer(igraph::bridges(g))
  ks <- vapply(br, function(e) {
    cm <- igraph::components(igraph::delete_edges(g, e))$membership
    names(cm) <- igraph::V(g)$name
    v <- igraph::ends(g, e, names = TRUE)[1]
    side <- names(node_of)[cm[node_of] == cm[v]]
    .canon(unique(unlist(members[side], use.names = FALSE)), universe)
  }, "")
  unique(ks[nzchar(ks)])
}

# canonical key of a split over `universe`: the smaller side, sorted;
# "" when the split is not informative (fewer than two on either side)
.canon <- function(s, universe) {
  s <- sort(intersect(s, universe))
  o <- sort(setdiff(universe, s))
  if (length(s) > length(o) || (length(s) == length(o) &&
      paste(s, collapse = ",") > paste(o, collapse = ","))) s <- o
  if (length(s) < 2) return("")
  paste(s, collapse = ",")
}

# True splits of the genealogy over the window, as sets of window haplotypes:
# one per tree edge carrying a mutation inside the window (infinite sites, so
# every such mutation is visible as a segregating site).
.true_splits <- function(sim, win, universe) {
  mu <- sim$mutations[sim$mutations$site >= win$start &
                        sim$mutations$site <= win$end, ]
  ntip <- length(sim$sequences)
  tr <- sim$tree
  desc <- function(node) {
    if (node <= ntip) return(tr$tip.label[node])
    unlist(lapply(tr$edge[tr$edge[, 1] == node, 2], desc))
  }
  seq_win <- substr(toupper(sim$sequences), win$start, win$end)
  hap_of <- stats::setNames(names(win$haplotypes)[match(seq_win, win$haplotypes)],
                            names(sim$sequences))
  ks <- vapply(unique(mu$edge), function(e) {
    .canon(unique(hap_of[desc(e)]), universe)
  }, "")
  unique(ks[nzchar(ks)])
}

.hamming <- function(a, b) {
  a <- strsplit(a, "")[[1]]; b <- strsplit(b, "")[[1]]
  n <- min(length(a), length(b))
  sum(a[seq_len(n)] != b[seq_len(n)])
}

# Score one caller's calls on one replicate.
score_reads_to_network <- function(cal, reads, sim, connect_all = TRUE) {
  sc <- score_calls(cal, reads)
  win <- tcsR:::.truth_window(reads, sc$start, nchar(cal$sequence[1]))
  truth <- win$haplotypes
  called <- substr(cal$sequence, 1, nchar(truth[1]))
  # every true haplotype is represented by its nearest call (exact matches
  # first); every call stands for the true haplotypes it represents
  D <- outer(seq_along(truth), seq_along(called),
             Vectorize(function(i, j) .hamming(truth[i], called[j])))
  dimnames(D) <- list(names(truth), cal$haplotype)
  nearest <- colnames(D)[apply(D, 1, which.min)]
  names(called) <- cal$haplotype
  # drop calls identical over the window (tcs() would merge them anyway)
  members_called <- split(names(truth), factor(nearest, levels = names(called)))
  universe <- names(truth)
  ts <- .true_splits(sim, win, universe)
  # a window with a single haplotype has no network to score
  net_of <- function(x) if (length(unique(x)) < 2) NULL else
    tcs(x, connect_all = connect_all)
  net_true <- net_of(truth)
  net_call <- net_of(called)
  members_true <- stats::setNames(as.list(names(truth)), names(truth))
  ks_true <- .net_splits(net_true, members_true, universe)
  ks_call <- .net_splits(net_call, members_called, universe)
  rec <- function(k) if (length(ts)) mean(ts %in% k) else NA_real_
  ecount <- function(n) if (is.null(n)) 0L else igraph::ecount(n$graph)
  nhap <- function(n, x) if (is.null(n)) length(unique(x)) else nrow(n$haplotypes)
  prec <- function(k) if (length(k)) mean(k %in% ts) else NA_real_
  # restricted to the true haplotypes that were called exactly: the topology
  # among what was recovered, independent of what was missed
  exact <- names(truth)[truth %in% called]
  sub_rec <- NA_real_
  if (length(exact) >= 4) {
    ts_x <- .true_splits(sim, win, exact)
    kx <- .net_splits(net_call, lapply(members_called, intersect, exact), exact)
    sub_rec <- if (length(ts_x)) mean(ts_x %in% kx) else NA_real_
  }
  spur <- !called %in% truth
  data.frame(
    sc,
    window_length = win$end - win$start + 1L,
    segregating_sites = sum(apply(do.call(rbind, strsplit(truth, "")), 2,
                                  function(x) length(unique(x)) > 1)),
    spurious_nearest_mean = if (any(spur)) mean(apply(D[, spur, drop = FALSE], 2, min)) else NA_real_,
    spurious_one_step = sum(apply(D[, spur, drop = FALSE], 2, min) == 1),
    true_merged = sum(lengths(members_called) > 1),
    true_splits = length(ts),
    net_true_split_recall = rec(ks_true),
    net_true_split_precision = prec(ks_true),
    net_called_split_recall = rec(ks_call),
    net_called_split_precision = prec(ks_call),
    net_called_split_recall_exact = sub_rec,
    net_true_haplotypes = nhap(net_true, truth),
    net_called_haplotypes = nhap(net_call, called),
    net_true_length = ecount(net_true),
    net_called_length = ecount(net_call),
    net_called_loops = if (is.null(net_call)) 0 else
      ecount(net_call) - igraph::vcount(net_call$graph) +
      igraph::components(net_call$graph)$no,
    row.names = NULL)
}

# One replicate: simulate, read, call with each caller, score.
reads_to_network_rep <- function(r, theta, n = 10, L = 1200, coverage = 2000,
                                 read_length = 250, insert = 600,
                                 error_rate = 0.002,
                                 callers = c("cliquesnv", "viloca"),
                                 threads = 4L, work = tempfile("r2n")) {
  sim <- simulate_coalescent(n, L, theta, seed = 9000 + r)
  # skewed within-host frequencies, as in a real sample: 1 / rank
  freq <- 1 / seq_len(n)
  d <- file.path(work, sprintf("theta%s_rep%02d", theta, r))
  reads <- simulate_reads(sim, frequencies = freq, coverage = coverage,
                          read_length = read_length, paired = TRUE,
                          insert = insert, error_rate = error_rate,
                          out_dir = d, sample = "sim", seed = r)
  bam <- map_reads(reads$fastq1, reads$fastq2, reference = reads$reference,
                   out_dir = file.path(d, "bam"), threads = threads)
  out <- lapply(callers, function(cl) {
    t0 <- Sys.time()
    cal <- tryCatch(suppressMessages(
      call_haplotypes(bam, reads$reference, caller = cl, sample = "sim",
                      out_dir = file.path(d, cl), threads = threads,
                      window = "all")),
      error = function(e) e)
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (inherits(cal, "error")) {
      return(data.frame(theta = theta, rep = r, caller = cl, status = "failed",
                        message = conditionMessage(cal), seconds = secs))
    }
    # window-based callers (VILOCA) are scored window by window; every
    # window is kept, so the result does not hinge on which window is picked
    wins <- split(cal, paste(cal$start, cal$end))
    do.call(rbind, lapply(wins, function(w) {
      class(w) <- class(cal)
      data.frame(theta = theta, rep = r, caller = cl, status = "ok",
                 message = "", seconds = secs, windows = length(wins),
                 score_reads_to_network(w, reads, sim), row.names = NULL)
    }))
  })
  unlink(d, recursive = TRUE)
  out
}

reads_to_network <- function(reps = 10, thetas = c(0.005, 0.02),
                             coverage = 2000,
                             callers = c("cliquesnv", "viloca"),
                             cache = NULL, ...) {
  have <- available_callers()
  need <- callers
  if (!all(need %in% have) || !nzchar(Sys.which("minimap2")) ||
      !nzchar(Sys.which("samtools"))) {
    stop("reads_to_network() needs minimap2, samtools, CliqueSNV and VILOCA ",
         "on the PATH; found callers: ", paste(have, collapse = ", "),
         call. = FALSE)
  }
  # with `cache`, each replicate is saved as it finishes and reused, so an
  # interrupted run picks up where it stopped
  if (!is.null(cache)) dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  rows <- list()
  for (cov in coverage) for (theta in thetas) for (r in seq_len(reps)) {
    message(format(Sys.time(), "%H:%M:%S "), "coverage = ", cov,
            ", theta = ", theta, ", rep ", r)
    f <- if (!is.null(cache)) file.path(cache, sprintf("cov%s_theta%s_rep%02d_%s.rds",
                                       cov, theta, r, paste(callers, collapse = "+")))
    x <- if (!is.null(f) && file.exists(f)) readRDS(f) else {
      y <- reads_to_network_rep(r, theta, coverage = cov, callers = callers, ...)
      y <- lapply(y, function(z) data.frame(coverage = cov, z))
      if (!is.null(f)) saveRDS(y, f)
      y
    }
    rows <- c(rows, x)
  }
  all <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(x) {
    x[setdiff(all, names(x))] <- NA
    x[all]
  }))
}

# Mean and 95% interval per theta and caller.
summarise_reads_to_network <- function(x) {
  # share of samples the caller ran to completion on
  runs <- x[!duplicated(x[c("coverage", "theta", "caller", "rep")]), ]
  completed <- do.call(rbind, lapply(
    split(runs, list(runs$coverage, runs$theta, runs$caller), drop = TRUE),
    function(g) data.frame(coverage = g$coverage[1], theta = g$theta[1],
                           caller = g$caller[1], quantity = "completed",
                           n = nrow(g), mean = mean(g$status == "ok"),
                           lower = NA_real_, upper = NA_real_)))
  x <- x[x$status == "ok", ]
  q <- c("recall", "precision", "spurious", "frequency_error",
         "spurious_nearest_mean", "true_merged",
         "net_true_split_recall", "net_called_split_recall",
         "net_true_split_precision", "net_called_split_precision",
         "net_called_split_recall_exact", "net_called_loops", "seconds")
  # windows are averaged within a replicate first, so every replicate counts
  # once whatever the number of windows its caller returned
  x <- do.call(rbind, lapply(split(x, list(x$coverage, x$theta, x$caller, x$rep),
                                   drop = TRUE), function(g) {
    out <- g[1, c("coverage", "theta", "caller", "rep")]
    for (k in q) out[[k]] <- mean(g[[k]], na.rm = TRUE)
    out
  }))
  grp <- split(x, list(x$coverage, x$theta, x$caller), drop = TRUE)
  out <- do.call(rbind, lapply(grp, function(g) {
    do.call(rbind, lapply(q, function(k) {
      v <- g[[k]][is.finite(g[[k]])]
      se <- if (length(v) > 1) stats::sd(v) / sqrt(length(v)) else NA_real_
      # normal interval on the replicate means, clipped to the range the
      # quantity can take (all are non-negative; shares are at most 1)
      top <- if (k %in% c("recall", "precision", "frequency_error") ||
                 startsWith(k, "net_") && k != "net_called_loops") 1 else Inf
      m <- if (length(v)) mean(v) else NA_real_
      data.frame(coverage = g$coverage[1], theta = g$theta[1],
                 caller = g$caller[1], quantity = k, n = length(v), mean = m,
                 lower = max(0, m - 1.96 * se), upper = min(top, m + 1.96 * se))
    }))
  }))
  out <- rbind(completed, out)
  out[order(out$caller, out$coverage, out$theta), ]
}

# Compare a fresh run's summary with the committed one. A mean passes if it
# lies within the committed 95% interval widened by `slack` (the callers are
# not bit-for-bit reproducible across platforms: VILOCA's sampler is
# stochastic), so this catches a broken pipeline or a real shift in caller
# accuracy, not run-to-run noise.
check_reads_to_network <- function(new, committed, slack = 0.1,
                                   quantities = c("recall", "precision",
                                                  "net_called_split_recall",
                                                  "net_called_split_precision")) {
  key <- c("coverage", "theta", "caller", "quantity")
  # only the callers and conditions the new run covers
  committed <- committed[paste(committed$caller, committed$coverage, committed$theta) %in%
                           paste(new$caller, new$coverage, new$theta), ]
  m <- merge(committed[committed$quantity %in% quantities, ],
             new[new$quantity %in% quantities, c(key, "mean")],
             by = key, suffixes = c("", "_new"), all.x = TRUE)
  lo <- ifelse(is.na(m$lower), m$mean, m$lower) - slack
  hi <- ifelse(is.na(m$upper), m$mean, m$upper) + slack
  m$pass <- !is.na(m$mean_new) & m$mean_new >= lo & m$mean_new <= hi
  m
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  reps <- if (length(a) >= 1) as.integer(a[1]) else 10L
  out_dir <- if (length(a) >= 2) a[2] else "inst/validation/reads_to_network/results"
  thetas <- if (length(a) >= 3) as.numeric(strsplit(a[3], ",")[[1]]) else c(0.005, 0.02)
  cache <- file.path(out_dir, "cache")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  t0 <- Sys.time()
  # main design: two diversity levels x two callers at 2,000x
  x <- reads_to_network(reps = reps, thetas = thetas, cache = cache)
  utils::write.csv(x, file.path(out_dir, "reads_to_network.csv"), row.names = FALSE)
  # CliqueSNV alone, across read depth (it takes seconds, VILOCA minutes)
  y <- reads_to_network(reps = reps, thetas = thetas, coverage = c(500, 5000),
                        callers = "cliquesnv", cache = cache)
  utils::write.csv(y, file.path(out_dir, "cliquesnv_depth.csv"), row.names = FALSE)
  s <- summarise_reads_to_network(rbind(x, y))
  utils::write.csv(s, file.path(out_dir, "summary.csv"), row.names = FALSE)
  v <- function(cmd, arg = "--version") tryCatch(
    paste(system2(cmd, arg, stdout = TRUE, stderr = TRUE)[1], collapse = " "),
    error = function(e) NA)
  writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    paste("tcsR:", as.character(utils::packageVersion("tcsR"))),
    paste("R:", R.version.string),
    paste("minimap2:", v("minimap2")),
    paste("samtools:", v("samtools")),
    paste("viloca:", v("viloca")),
    paste("cliquesnv:", grep("version", v("cliquesnv", character(0)), value = TRUE)),
    paste("cores:", parallel::detectCores()),
    paste("reps per theta:", reps),
    paste("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))),
    file.path(out_dir, "run_info.txt"))
}
