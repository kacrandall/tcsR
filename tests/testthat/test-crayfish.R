# Buhay & Crandall (2005) Molecular Ecology 14:4259-4273: cave crayfish 16S.
crayfish <- function() {
  aln <- read_alignment(system.file("extdata", "Orconectes_cave_16S.fasta",
                                    package = "tcsR"))
  md <- read.csv(system.file("extdata", "Orconectes_cave_samples.csv",
                             package = "tcsR"), stringsAsFactors = FALSE)
  ind <- aln[md$haplotype, ]
  rownames(ind) <- md$sample
  list(aln = aln, md = md, x = input_alignment(ind, metadata = md))
}

test_that("crayfish data match the paper's Table 1 and GenBank", {
  d <- crayfish()
  expect_equal(dim(d$aln), c(71L, 485L))      # 485 bp, as in the paper
  expect_equal(nrow(d$md), 462L)
  expect_equal(as.vector(table(d$md$species)[c("O. a. packardi", "O. incomptus",
                                               "O. sp. nov.", "O. a. australis")]),
               c(93L, 8L, 40L, 321L))
  expect_equal(length(unique(d$md$cave)), 67L)
  expect_setequal(unique(d$md$haplotype), sprintf("H%02d", 1:69))
})

test_that("crayfish network matches the published TCS result", {
  d <- crayfish()
  net <- tcs(d$x)
  expect_equal(net$limit, 9L)
  # GenBank haplotypes 1 and 7 are identical
  expect_equal(nrow(net$haplotypes), 68L)
  expect_identical(net$assignment[["Teamers_H01_1"]],
                   net$assignment[["BigSink_H07_1"]])
  # packardi (1-16) is a separate network; the other lineages are joined
  sp <- tapply(d$md$species, net$assignment[d$md$sample], unique)
  tab <- table(sp[net$haplotypes$id], net$haplotypes$network)
  expect_equal(ncol(tab), 2L)
  expect_equal(sum(tab["O. a. packardi", ] > 0), 1L)
  pk <- which(tab["O. a. packardi", ] > 0)
  expect_true(all(tab[c("O. a. australis", "O. incomptus", "O. sp. nov."), pk] == 0))
  # closest packardi-other pair is beyond the limit (10 steps in the paper)
  D <- net$distances
  nw <- net$haplotypes$network
  expect_gte(min(D[nw == pk, nw != pk]), 10L)
  # the paper's ancestral haplotypes 7 and 27 have the top outgroup weight
  ow <- outgroup_weights(net)
  top <- tapply(names(ow), nw, function(i) i[which.max(ow[i])])
  hap <- tapply(d$md$haplotype, net$assignment[d$md$sample],
                function(h) paste(sort(unique(h)), collapse = "/"))
  expect_setequal(unname(hap[top]), c("H01/H07", "H27"))
})

test_that("crayfish diversity matches the paper's Table 2", {
  d <- crayfish()
  st <- diversity_stats(d$x, by = "species")
  rownames(st) <- st$species
  # theta-pi +- SD from DnaSP (Table 2)
  pub_pi <- c("O. a. australis" = 0.00894, "O. a. packardi" = 0.00455,
              "O. incomptus" = 0.00508, "O. sp. nov." = 0.00238)
  pub_sd <- c("O. a. australis" = 0.00020, "O. a. packardi" = 0.00043,
              "O. incomptus" = 0.00092, "O. sp. nov." = 0.00027)
  expect_equal(st[names(pub_pi), "pi_site"], unname(pub_pi), tolerance = 0.06)
  expect_equal(st[names(pub_sd), "pi_site_sd"], unname(pub_sd), tolerance = 0.06)
  # three of the four within 1.5%
  rel <- abs(st[names(pub_pi), "pi_site"] / pub_pi - 1)
  expect_equal(sum(rel < 0.015), 3L)
  # Watterson's theta (LAMARC in the paper) for the two small samples
  expect_equal(st[c("O. incomptus", "O. sp. nov."), "theta_W_site"],
               c(0.00477, 0.00242), tolerance = 0.02)
  # australis: current diversity well below historical (recent decline)
  expect_lt(st["O. a. australis", "pi_site"],
            0.7 * st["O. a. australis", "theta_W_site"])
})

test_that("SD of pi follows Nei (1987) eq. 10.7", {
  # With two haplotypes d steps apart, the variance of pi is d^2 times the
  # sampling variance of haplotype diversity.
  s <- c(a = "AAAAAAAAAA", b = "AAAAAAAAAA", c = "AAAAACCCAA", d = "AAAAACCCAA",
         e = "AAAAACCCAA")
  st <- diversity_stats(s)
  expect_equal(st$pi_sd, 3 * st$Hd_sd, tolerance = 1e-10)
  expect_equal(st$pi_site_sd, st$pi_sd / st$sites)
})
