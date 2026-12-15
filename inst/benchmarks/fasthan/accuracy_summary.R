# Summarise accuracy.csv over replicates where all four runs succeeded.
# usage: Rscript accuracy_summary.R accuracy.csv out.csv
a <- commandArgs(TRUE); x <- read.csv(a[1])
key <- paste(x$theta, x$rho, x$rep)
ok <- tapply(!x$failed, key, all)
x <- x[ok[key], ]
s <- aggregate(cbind(excess_steps, loops, split_recall, distance_match) ~ mode + program + rho + theta,
               x, function(v) mean(v, na.rm = TRUE), na.action = na.pass)
s$reps <- aggregate(rep ~ mode + program + rho + theta, x, length)$rep
s <- s[order(s$mode, s$rho, s$theta, s$program), ]
s[, 5:8] <- round(s[, 5:8], 3)
write.csv(s, a[2], row.names = FALSE)
print(s, row.names = FALSE)
cat("\nfailed fastHaN runs:", sum(!ok), "of", length(ok), "replicates\n")
