# Re-run of the two Python-backed association tests on the HIV-1 env data of
# Metzker et al. (2002, PNAS 99:14292), saving the output for the paper.
.libPaths(c(Sys.getenv("TCSR_LIB"), .libPaths()))
library(tcsR)
out <- Sys.getenv("OUT")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

f <- system.file("extdata", "HIV_LA_env.fasta", package = "tcsR")
aln <- read_alignment(f)
grp <- sub("^.*_", "", rownames(aln))
grp[grp == "LA"] <- "LA control"
md <- data.frame(sample = rownames(aln), group = grp, stringsAsFactors = FALSE)
x <- input_alignment(aln, metadata = md)
net <- tcs(x)
cat(sprintf("sequences %d, sites %d, haplotypes %d, limit %d, networks %d\n",
            nrow(aln), ncol(aln), nrow(net$haplotypes), net$limit,
            max(net$haplotypes$network)))
write.csv(as.data.frame(table(group = grp)), file.path(out, "groups.csv"),
          row.names = FALSE)

## 1. omeClust ---------------------------------------------------------
oc <- omeclust_test(net, by = "group", B = 999, seed = 1,
                    out_dir = file.path(out, "omeclust_run"))
print(oc)
write.csv(oc$tests, file.path(out, "omeclust_tests.csv"), row.names = FALSE)
cl <- oc$clusters
cl$members <- vapply(cl$members, paste, "", collapse = ";")
write.csv(cl, file.path(out, "omeclust_clusters.csv"), row.names = FALSE)
tabm <- table(community = oc$assignment, group = grp[match(names(oc$assignment), rownames(aln))])
print(tabm)
write.csv(as.data.frame.matrix(tabm), file.path(out, "omeclust_community_by_group.csv"))
# purity: share of sequences in the most common group of their community
purity <- sum(apply(tabm, 1, max)) / sum(tabm)
cat(sprintf("omeClust communities %d, NMI %.3f, p %.4f, purity %.3f\n",
            nrow(oc$clusters), oc$tests$nmi[1], oc$tests$p_value[1], purity))

## 2. deepBreaks -------------------------------------------------------
db <- deepbreaks_test(net, "group", type = "cl", cv = 10,
                      out_dir = file.path(out, "deepbreaks_run"))
print(db)
write.csv(db$models, file.path(out, "deepbreaks_models.csv"))
write.csv(head(db$sites, 25), file.path(out, "deepbreaks_top_sites.csv"), row.names = FALSE)
if (!is.null(db$features)) write.csv(head(db$features, 25),
   file.path(out, "deepbreaks_top_features.csv"), row.names = FALSE)
cat(sprintf("deepBreaks best accuracy %.4f (%s), top-5 mean accuracy %.4f\n",
            max(db$models$Accuracy), rownames(db$models)[which.max(db$models$Accuracy)],
            mean(sort(db$models$Accuracy, decreasing = TRUE)[1:5])))
writeLines(c(paste("tcsR", as.character(packageVersion("tcsR"))),
             paste("date", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste("R", R.version.string)), file.path(out, "run_info.txt"))
