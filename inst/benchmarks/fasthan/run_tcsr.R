# Run tcsR::tcs() on a FASTA and save the result with timings.
# usage: Rscript run_tcsr.R in.fasta out_prefix [gaps] [limit]
# limit: fixed connection limit (default: tcsR's own 95% limit)
suppressPackageStartupMessages(library(tcsR))
a <- commandArgs(TRUE)
gaps <- if (length(a) > 2) a[3] else "fifth"
lim <- if (length(a) > 3 && a[4] != "auto") as.integer(a[4]) else NULL
t_read <- system.time(aln <- read_alignment(a[1]))[["elapsed"]]
t_tcs <- system.time(net <- tcs(aln, gaps = gaps, limit = lim))[["elapsed"]]
saveRDS(list(graph = net$graph, haplotypes = net$haplotypes,
             assignment = net$assignment, limit = net$limit),
        paste0(a[2], ".rds"))
write.csv(data.frame(read_s = t_read, tcs_s = t_tcs, limit = net$limit),
          paste0(a[2], ".tcsr_time.csv"), row.names = FALSE)
cat(sprintf("read %.2f s, tcs %.2f s, limit %d\n", t_read, t_tcs, net$limit))
