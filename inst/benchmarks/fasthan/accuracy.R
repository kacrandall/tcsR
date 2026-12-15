# Accuracy of TCS networks from tcsR and fastHaN against simulated true
# genealogies, in the spirit of Woolley, Posada & Crandall (2008, PLoS ONE).
# Sequences are simulated with tcsR::simulate_arg() (coalescent, optional
# recombination); every network is scored with tcsR::compare_to_truth().
# usage: FASTHAN=/path/fastHapNetwork Rscript accuracy.R out.csv [reps]
suppressPackageStartupMessages({library(tcsR); library(igraph); library(jsonlite)})
a <- commandArgs(TRUE); out <- a[1]
reps <- if (length(a) > 1) as.integer(a[2]) else 20
fh_bin <- Sys.getenv("FASTHAN", "fastHapNetwork")
tmp <- tempfile("acc"); dir.create(tmp)

# Run fastHaN and turn its JSON into the parts of a tcs_network that
# compare_to_truth() reads. Edges of k steps become chains of k links.
run_fasthan <- function(x, mode) {
  ids <- names(x); phy <- file.path(tmp, "in.phy"); pre <- file.path(tmp, mode)
  writeLines(c(sprintf("%d %d", length(x), nchar(x[1])), paste(ids, x)), phy)
  unlink(paste0(pre, c(".json", ".gml")))
  log <- system2(fh_bin, c(mode, "-i", phy, "-t", "1", "-o", pre), stdout = TRUE, stderr = TRUE)
  if (!file.exists(paste0(pre, ".json")) || any(grepl("\\[error\\]", log)))
    return(list(net = NULL, limit = NA_integer_))
  lim <- as.integer(sub(".*maxParsimonyDistance=", "", grep("maxParsimonyDistance", log, value = TRUE)))
  j <- fromJSON(paste0(pre, ".json"))
  nd <- j$nodes; is_int <- grepl("^IN[0-9]+$", nd$title1)
  name <- ifelse(is_int, paste0("i", nd$id), paste0("h", nd$id))
  key <- setNames(name, nd$id)
  el <- list(); k <- 0
  for (r in seq_len(nrow(j$edges))) {
    s <- key[[as.character(j$edges$source[r])]]; t <- key[[as.character(j$edges$target[r])]]
    w <- j$edges$change[r]
    path <- c(s, if (w > 1) paste0("x", r, "_", seq_len(w - 1)), t)
    for (q in seq_len(length(path) - 1)) { k <- k + 1; el[[k]] <- path[q:(q + 1)] }
  }
  el <- do.call(rbind, el)
  vn <- unique(c(name, as.vector(el)))
  g <- graph_from_data_frame(as.data.frame(el), directed = FALSE,
         vertices = data.frame(name = vn, type = ifelse(vn %in% name[!is_int], "sampled", "intermediate")))
  mem <- strsplit(nd$title2[!is_int], ";", fixed = TRUE)
  hid <- name[!is_int]
  assignment <- setNames(rep(hid, lengths(mem)), unlist(mem))
  rep_seq <- x[vapply(mem, `[`, "", 1)]
  D <- outer(seq_along(rep_seq), seq_along(rep_seq), Vectorize(function(i, j)
    sum(strsplit(rep_seq[i], "")[[1]] != strsplit(rep_seq[j], "")[[1]])))
  cm <- components(g)$membership
  list(net = list(graph = g, assignment = assignment, distances = D,
                  haplotypes = data.frame(id = hid, network = cm[hid])), limit = lim)
}

grid <- expand.grid(theta = c(0.003, 0.01, 0.03), rho = c(0, 10, 50))
res <- list()
for (i in seq_len(nrow(grid))) for (r in seq_len(reps)) {
  th <- grid$theta[i]; rho <- grid$rho[i]
  sim <- simulate_arg(30, 800, th, rho = rho, seed = 9000 + 100 * i + r)
  fo <- run_fasthan(sim$sequences, "original_tcs")
  fm <- run_fasthan(sim$sequences, "modified_tcs")
  # tcsR with fastHaN's (TCS 1.21) connection limit, so only the algorithms differ
  t95 <- tcs(sim$sequences, limit = if (is.na(fo$limit)) NULL else fo$limit)
  tall <- tcs(sim$sequences, limit = 800L)       # no limit, as modified_tcs
  sc <- function(net, prog, mode) {
    ct <- if (is.null(net)) NULL else compare_to_truth(net, sim)
    if (is.null(ct)) ct <- compare_to_truth(tall, sim)[0, ][NA_integer_, ]   # failed run: NA row
    cbind(theta = th, rho = rho, rep = r, program = prog, mode = mode,
          failed = is.null(net), ct, row.names = NULL)
  }
  res[[length(res) + 1]] <- rbind(
    sc(t95, "tcsR", "TCS, 95% limit"), sc(fo$net, "fastHaN", "TCS, 95% limit"),
    sc(tall, "tcsR", "no limit"), sc(fm$net, "fastHaN", "no limit"))
  cat(".")
}
res <- do.call(rbind, res)
write.csv(res, out, row.names = FALSE)
cat("\nfailed runs:\n"); print(aggregate(failed ~ program + mode, res, sum))
print(aggregate(cbind(excess_steps, loops, split_recall, distance_match) ~ program + mode + theta + rho,
                res, mean))
