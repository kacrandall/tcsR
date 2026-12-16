# Concordance of tcsR with TCS 1.21 (Clement, Posada and Crandall 2000)
#
# Runs the original TCS 1.21 Java program (headless, through clad.TCS.runTCS)
# and tcsR on the same alignments, and compares the connection limit, the
# haplotype set, the networks and the total number of mutational steps.
#
#   Rscript compare_tcs121.R [out_dir]
#
# Needs a JDK (11 or later) on the PATH. TCS1.21.jar is fetched from the
# Internet Archive copy of the authors' download page
# (darwin.uvigo.es/download/tcs1.21.zip, captured 2006-10-28) and checked
# against its SHA-1 unless the environment variable TCS121_JAR points to a
# copy of TCS1.21.jar.

suppressMessages({library(tcsR); library(igraph)})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "tcs121_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})

# 1. TCS 1.21 ---------------------------------------------------------------
tcs_jar <- function(dir) {
  jar <- Sys.getenv("TCS121_JAR")
  if (nzchar(jar)) return(normalizePath(jar))
  zip <- file.path(dir, "tcs1.21.zip")
  if (!file.exists(zip)) {
    utils::download.file(paste0("https://web.archive.org/web/20061028094101id_/",
                                "http://darwin.uvigo.es:80/download/tcs1.21.zip"),
                         zip, mode = "wb", quiet = TRUE)
  }
  sha <- system2("sha1sum", zip, stdout = TRUE)
  stopifnot(startsWith(sha, "b4b42cd4e5fc9030ba3da5b081712d05a0566bdd"))
  utils::unzip(zip, "TCS1.21/TCS1.21.jar", exdir = dir, junkpaths = TRUE)
  file.path(dir, "TCS1.21.jar")
}

build_harness <- function(dir) {
  shim <- file.path(dir, "shim")
  if (!dir.exists(shim)) {
    st <- system2("javac", c("--patch-module", paste0("java.desktop=", file.path(here, "java")),
                             "-d", file.path(shim, "java.desktop"),
                             file.path(here, "java", "javax", "swing", "JOptionPane.java")))
    stopifnot(st == 0)
  }
  file.path(shim, "java.desktop")
}

run_tcs121 <- function(phy, jar, shim, gaps_fifth = FALSE, steps = 0L) {
  stem <- sub("\\.phy$", "", phy)
  graph <- paste0(stem, ".graph"); log <- paste0(stem, ".log")
  msg <- system2("java", c(paste0("--patch-module=java.desktop=", shim),
                           "-Djava.awt.headless=true", "-cp", jar,
                           file.path(here, "java", "RunTCS.java"), phy, graph,
                           tolower(gaps_fifth), steps, log),
                 stdout = TRUE, stderr = TRUE)
  writeLines(grep("Picked up", msg, invert = TRUE, value = TRUE),
             paste0(stem, ".stdout"))
  read_tcs121(graph, log)
}

read_tcs121 <- function(graph, log) {
  L <- readLines(log, warn = FALSE)
  lim <- as.integer(sub(".*= ", "", grep("maximum connection steps", L, value = TRUE)[1]))
  probs <- grep("^For [0-9]+ step", L, value = TRUE)
  probs <- data.frame(steps = as.integer(sub("^For ([0-9]+).*", "\\1", probs)),
                      probability = as.numeric(sub(".*= ", "", probs)))
  # Haplotype list: "- rep : other members"
  i0 <- grep("^Haplotype list", L); i1 <- grep("^CONNECTIONS", L)
  hl <- grep("^ - ", L[i0:i1], value = TRUE)
  haps <- lapply(strsplit(sub("^ - ", "", hl), ":"), function(p) {
    c(trimws(p[1]), if (length(p) > 1) strsplit(trimws(p[2]), "\\s+")[[1]])
  })
  haps <- lapply(haps, function(h) sort(h[nzchar(h)]))
  # GML graph
  G <- paste(readLines(graph, warn = FALSE), collapse = "\n")
  nb <- regmatches(G, gregexpr("node \\[\n   id [0-9]+\n   label \"[^\"]*\"", G))[[1]]
  nodes <- data.frame(id = as.integer(sub(".*id ([0-9]+).*", "\\1", nb)),
                      label = trimws(sub(".*label \"([^\"]*)\".*", "\\1", nb)))
  eb <- regmatches(G, gregexpr("source [0-9]+\n   target [0-9]+", G))[[1]]
  edges <- data.frame(from = as.integer(sub("source ([0-9]+).*", "\\1", eb)),
                      to = as.integer(sub(".*target ([0-9]+)", "\\1", eb)))
  nodes$name <- ifelse(nzchar(nodes$label), nodes$label, paste0("i", nodes$id))
  g <- graph_from_data_frame(
    data.frame(from = nodes$name[match(edges$from, nodes$id)],
               to = nodes$name[match(edges$to, nodes$id)]),
    directed = FALSE, vertices = data.frame(name = nodes$name,
                                            sampled = nzchar(nodes$label)))
  list(limit = lim, probs = probs, haplotypes = haps, graph = g)
}

write_phylip <- function(aln, file) {
  ids <- sprintf("S%04d", seq_len(nrow(aln)))
  seqs <- apply(aln, 1, paste, collapse = "")
  writeLines(c(paste(nrow(aln), ncol(aln)), paste0(formatC(ids, width = -10), seqs)), file)
  ids
}

# Exact port of TCS 1.21 Utils.calcPars (b = 3, Riemann sum with 2000 steps,
# m held at L - j for every term) to show where the limit comes from.
tcs121_calcpars <- function(j, m, it = 2000, b = 3) {
  dq <- 1 / it; q <- seq(1e-7, by = dq, length.out = it + 1L)
  q <- q[q < 1]; tr <- 1 / b; tp <- 2 * m + 1
  prod(vapply(seq(1e-8, by = 1, length.out = j), function(i) {
    t1 <- 1 - q * tr
    w <- q^i * (1 - q)^tp * t1 * (t1 + 1 - q)^i * (1 - 2 * q * t1) * dq
    1 - sum(w * q) / sum(w)
  }, 0))
}
tcs121_limit <- function(L, prob = 0.95, ...) {
  j <- 0L; repeat { j <- j + 1L; if (tcs121_calcpars(j, L - j, ...) <= prob) return(j - 1L) }
}

# 2. Comparison -------------------------------------------------------------
hap_key <- function(h) vapply(h, paste, "", collapse = ",")

sp_agreement <- function(g1, g2, ids) {
  ids <- intersect(ids, intersect(V(g1)$name, V(g2)$name))
  d1 <- distances(g1, ids, ids); d2 <- distances(g2, ids, ids)
  ut <- upper.tri(d1)
  c(pairs = sum(ut), agree = mean(d1[ut] == d2[ut]),
    finite_agree = mean((d1[ut] == d2[ut])[is.finite(d1[ut]) | is.finite(d2[ut])]))
}

compare_one <- function(name, file, jar, shim, gaps = "missing") {
  dd <- file.path(out_dir, name); dir.create(dd, showWarnings = FALSE)
  aln <- read_alignment(file)
  labels <- rownames(aln)
  ids <- write_phylip(aln, phy <- file.path(dd, paste0(name, "_", gaps, ".phy")))
  write.csv(data.frame(id = ids, label = labels), file.path(dd, "ids.csv"), row.names = FALSE)
  rownames(aln) <- ids
  T1 <- run_tcs121(phy, jar, shim, gaps_fifth = gaps == "fifth")
  R2 <- tcs(aln, gaps = gaps)                       # tcsR default (b = 2)
  R3 <- tcs(aln, gaps = gaps, limit = T1$limit)     # tcsR at TCS 1.21's limit
  L <- ncol(aln)
  tk <- sort(hap_key(T1$haplotypes))
  summ <- function(prog, net_g, lim, haps_key, sampled_names) {
    comp <- components(net_g)$membership[sampled_names]
    data.frame(dataset = name, gaps = gaps, program = prog, sites = L,
               limit = lim, haplotypes = length(haps_key),
               networks = length(unique(comp)),
               intermediates = vcount(net_g) - length(sampled_names),
               total_steps = ecount(net_g),
               loops = ecount(net_g) - vcount(net_g) + components(net_g)$no,
               same_haplotypes = identical(sort(haps_key), tk))
  }
  # TCS 1.21 network
  t_samp <- V(T1$graph)$name[V(T1$graph)$sampled]
  # Map tcsR haplotype ids to TCS representative names via member sets.
  rk <- vapply(R2$haplotypes$members, function(m) paste(sort(m), collapse = ","), "")
  tmap <- setNames(vapply(T1$haplotypes, `[`, "", 1), hap_key(T1$haplotypes))
  relabel <- function(net) {
    g <- delete_edges(net$graph, which(E(net$graph)$beyond_limit))
    nm <- V(g)$name; hit <- match(nm, R2$haplotypes$id)
    key <- rk[hit]
    nm[!is.na(hit)] <- ifelse(is.na(tmap[key[!is.na(hit)]]), nm[!is.na(hit)], tmap[key[!is.na(hit)]])
    V(g)$name <- nm; g
  }
  g2 <- relabel(R2); g3 <- relabel(R3)
  r_samp <- V(g2)$name[V(g2)$type == "sampled"]
  tab <- rbind(
    summ("TCS 1.21", T1$graph, T1$limit, hap_key(T1$haplotypes), t_samp),
    summ("tcsR default (b = 2)", g2, R2$limit, rk, r_samp),
    summ("tcsR (limit = TCS 1.21)", g3, R3$limit, rk, r_samp))
  sp2 <- sp_agreement(T1$graph, g2, t_samp); sp3 <- sp_agreement(T1$graph, g3, t_samp)
  tab$path_agreement <- c(NA, sp2["agree"], sp3["agree"])
  tab$path_agreement_connected <- c(NA, sp2["finite_agree"], sp3["finite_agree"])
  tab$isomorphic <- c(NA, isomorphic(T1$graph, g2), isomorphic(T1$graph, g3))
  lims <- data.frame(dataset = name, sites = L,
                     tcs121_program = T1$limit,
                     tcs121_port_b3 = tcs121_limit(L),
                     tcsR_b2 = parsimony_limit(L, b = 2)$limit,
                     tcsR_b3 = parsimony_limit(L, b = 3)$limit,
                     tcs121_port_b2 = tcs121_limit(L, b = 2),
                     tcs121_port_b3_fine = tcs121_limit(L, it = 2e5))
  write_graph(T1$graph, file.path(dd, paste0(name, "_", gaps, "_tcs121_edges.txt")), "ncol")
  list(table = tab, limits = lims, tcs = T1, tcsR = R2)
}

jar <- tcs_jar(out_dir); shim <- build_harness(out_dir)
ext <- function(f) system.file("extdata", f, package = "tcsR")
sets <- list(A_alacalufi_16S = ext("A_alacalufi_16S.nex"),
             HIV_LA_env = ext("HIV_LA_env.fasta"),
             Orconectes_cave_16S = ext("Orconectes_cave_16S.fasta"))
res <- list()
for (gp in c("missing", "fifth")) for (nm in names(sets)) {
  message(nm, " (gaps ", gp, ")")
  res[[paste(nm, gp)]] <- compare_one(nm, sets[[nm]], jar, shim, gaps = gp)
}
tab <- do.call(rbind, lapply(res, `[[`, "table")); rownames(tab) <- NULL
lims <- unique(do.call(rbind, lapply(res, `[[`, "limits"))); rownames(lims) <- NULL
write.csv(tab, file.path(out_dir, "concordance.csv"), row.names = FALSE)
write.csv(lims, file.path(out_dir, "connection_limits.csv"), row.names = FALSE)

# Limits across alignment lengths: TCS 1.21 (the program's own routine),
# the R port of it, and tcsR with b = 2 and b = 3.
Ls <- c(100, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 5000, 10000, 29903)
jl <- system2("java", c("-cp", jar, file.path(here, "java", "LimitTCS.java"), 0.95, Ls),
              stdout = TRUE, stderr = FALSE)
jl <- read.csv(text = grep("^[0-9]+,", jl, value = TRUE), header = FALSE)
sweep <- data.frame(sites = Ls,
                    tcs121 = jl$V2[match(Ls, jl$V1)],
                    tcs121_port = vapply(Ls, tcs121_limit, 0L),
                    tcsR_b2 = vapply(Ls, function(L) parsimony_limit(L, b = 2)$limit, 0L),
                    tcsR_b3 = vapply(Ls, function(L) parsimony_limit(L, b = 3)$limit, 0L))
write.csv(sweep, file.path(out_dir, "limit_by_length.csv"), row.names = FALSE)
writeLines(c(format(Sys.time(), tz = "UTC", usetz = TRUE),
             paste("tcsR", as.character(packageVersion("tcsR"))),
             R.version.string,
             grep("^Picked up", system2("java", "-version", stdout = TRUE, stderr = TRUE),
                  invert = TRUE, value = TRUE),
             "TCS1.21.jar from tcs1.21.zip, SHA-1 b4b42cd4e5fc9030ba3da5b081712d05a0566bdd"),
           file.path(out_dir, "run_info.txt"))
print(tab); print(lims); print(sweep)
