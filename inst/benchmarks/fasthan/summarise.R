# Collect timings and network comparisons into results/ and draw the plot.
# usage: Rscript summarise.R out_dir results_dir
suppressPackageStartupMessages(library(ggplot2))
a <- commandArgs(TRUE); O <- a[1]; R <- a[2]; dir.create(R, showWarnings = FALSE)
rd <- function(f) read.csv(f, header = FALSE,
  col.names = c("dataset", "tool", "threads", "wall_s", "max_rss_kb", "status"))
tim <- do.call(rbind, lapply(c("A1", "A2", "B"), function(s) {
  f <- file.path(O, s, "timings.csv"); if (file.exists(f)) cbind(suite = s, rd(f)) }))
tim <- subset(tim, status != 143)   # 143: skipped by hand, larger size already over the cap
tim$n <- as.integer(sub("^[TN]", "", tim$dataset))
tim$finished <- tim$status == 0
tim$peak_mb <- round(tim$max_rss_kb / 1024)
write.csv(tim[, c("suite", "dataset", "n", "tool", "threads", "wall_s", "peak_mb", "finished")],
          file.path(R, "timings.csv"), row.names = FALSE)

# network comparisons for every size both programs finished
cmp <- list()
pairs <- list(A1 = "modified_tcs_t4", A2 = "original_tcs_t4", B = "original_tcs_t4")
for (s in names(pairs)) for (d in unique(tim$dataset[tim$suite == s])) {
  tr <- file.path(O, s, paste0(d, "_tcsR.rds")); fj <- file.path(O, s, paste0(d, "_", pairs[[s]], ".json"))
  if (!file.exists(fj)) fj <- sub("_t4", "_t1", fj)
  ok <- tim$finished[tim$suite == s & tim$dataset == d & tim$tool != "tcsR"]
  if (file.exists(tr) && file.exists(fj) && any(ok)) {
    f <- tempfile(fileext = ".csv")
    system2("Rscript", c(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "compare.R"),
                         tr, fj, f, paste0(s, ":", d)), stdout = FALSE)
    if (file.exists(f)) cmp[[length(cmp) + 1]] <- read.csv(f)
  }
}
if (length(cmp)) write.csv(do.call(rbind, cmp), file.path(R, "network_comparison.csv"), row.names = FALSE)

# plot: wall time on fastHaN's own data set (suite A1), log-log
p <- subset(tim, suite == "A1")
p$series <- ifelse(p$tool == "tcsR", "tcsR",
                   paste0("fastHaN, ", p$threads, ifelse(p$threads == 1, " thread", " threads")))
paper <- data.frame(n = c(400, 1000, 5000), wall_s = c(9, 232, 99757),
                    series = "fastHaN as published (1 thread, i3)", finished = TRUE)
p <- rbind(p[, c("n", "wall_s", "series", "finished")], paper)
lev <- c("tcsR", "fastHaN, 1 thread", "fastHaN, 4 threads", "fastHaN as published (1 thread, i3)")
p$series <- factor(p$series, lev)
cols <- setNames(c("#257de0", "#f47230", "#00b894", "#8a8a8a"), lev)
brk <- c(1, 10, 60, 600, 3600, 36000, 86400)
lab <- c("1 s", "10 s", "1 min", "10 min", "1 h", "10 h", "1 day")
g <- ggplot(p, aes(n, wall_s, colour = series)) +
  geom_hline(yintercept = 3600, colour = "#c8c8c8", linewidth = 0.4, linetype = 2) +
  annotate("text", x = 210, y = 3600 * 1.35, label = "1-hour cap", hjust = 0,
           size = 3, colour = "#6b6b6b") +
  geom_line(data = subset(p, finished), aes(linetype = series == lev[4]), linewidth = 0.9) +
  scale_linetype_manual(values = c(`FALSE` = 1, `TRUE` = 2), guide = "none") +
  geom_point(aes(shape = finished), size = 2.6, stroke = 1, fill = "white") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 24), guide = "none") +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_log10(breaks = c(200, 400, 1000, 2000, 5000)) +
  scale_y_log10(breaks = brk, labels = lab) +
  labs(x = "SARS-CoV-2 genomes (fastHaN's published benchmark sets)",
       y = "Wall time (log scale)",
       title = "TCS network construction time, same data, same 4-core machine",
       subtitle = "Open triangles: run stopped at the 1-hour cap. Grey dashed: times reported in Chi et al. (2023), 3 sizes only") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left",
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        plot.title.position = "plot") +
  guides(colour = guide_legend(nrow = 2))
ggsave(file.path(R, "time_vs_n.png"), g, width = 7.5, height = 5, dpi = 200, bg = "white")
print(tim)
