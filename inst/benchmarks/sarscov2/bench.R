# Time tcsR on an aligned SARS-CoV-2 genome set.
# usage: Rscript bench.R aligned.fasta metadata.tsv out_prefix [connect_all]
suppressPackageStartupMessages(library(tcsR))
a <- commandArgs(TRUE)
fa <- a[1]; md <- a[2]; out <- a[3]
connect_all <- length(a) > 3 && as.logical(a[4])
step <- function(name, expr) {
  gc(reset = TRUE)
  t <- system.time(val <- try(expr, silent = TRUE))[["elapsed"]]
  mem <- sum(gc()[, 6])                      # max MB used since reset
  ok <- !inherits(val, "try-error")
  cat(sprintf("%-22s %8.1f s  peak R heap %7.0f MB  %s\n", name, t, mem,
              if (ok) "ok" else paste("ERROR:", conditionMessage(attr(val, "condition")))))
  timings[[name]] <<- data.frame(step = name, seconds = t, peak_mb = mem, ok = ok)
  val
}
timings <- list()
inp <- step("read alignment + meta", input_alignment(fa, metadata = md))
cat(sprintf("sequences %d, sites %d\n", nrow(inp$alignment), ncol(inp$alignment)))
net <- step("tcs()", tcs(inp, connect_all = connect_all))
if (!inherits(net, "try-error")) {
  g <- net$graph
  info <- data.frame(
    sequences = nrow(inp$alignment), sites = ncol(inp$alignment),
    haplotypes = nrow(net$haplotypes), limit = net$limit,
    networks = length(unique(net$haplotypes$network)),
    largest_network = max(table(net$haplotypes$network)),
    intermediates = sum(igraph::V(g)$type == "intermediate"),
    edges = igraph::ecount(g), connect_all = connect_all)
  print(info)
  write.csv(info, paste0(out, ".network.csv"), row.names = FALSE)
  step("saveRDS", saveRDS(net, paste0(out, ".rds")))
  step("group_table(region)", group_table(net, "region"))
  step("plot (png)", {
    png(paste0(out, ".png"), width = 2400, height = 2400, res = 200)
    print(plot(net, color_by = "region", labels = FALSE))
    dev.off()
  })
}
write.csv(do.call(rbind, timings), paste0(out, ".timings.csv"), row.names = FALSE)
