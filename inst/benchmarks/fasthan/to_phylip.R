# Write an alignment as sequential PHYLIP (fastHaN input) and as FASTA (tcsR
# input) with the same short ids, so both programs read identical data.
# usage: Rscript to_phylip.R in out_prefix
suppressPackageStartupMessages(library(tcsR))
a <- commandArgs(TRUE)
aln <- read_alignment(a[1])
ids <- sprintf("S%06d", seq_len(nrow(aln)))
seqs <- toupper(apply(aln, 1, paste, collapse = ""))
con <- file(paste0(a[2], ".phy"), "w")
writeLines(sprintf("%d %d", nrow(aln), ncol(aln)), con)
writeLines(paste(ids, seqs), con)
close(con)
writeLines(paste0(">", ids, "\n", seqs), paste0(a[2], ".fasta"))
write.table(data.frame(id = ids, name = rownames(aln)), paste0(a[2], ".names.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
