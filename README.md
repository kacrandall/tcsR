# tcsR

Statistical parsimony haplotype networks (TCS) in R, with modern extensions.

`tcsR` estimates gene genealogies by statistical parsimony following
Templeton, Crandall & Sing (1992) and the TCS program (Clement, Posada &
Crandall 2000), and adds:

* **Input** from aligned FASTA or NEXUS files, or from NGS reads through
  read mapping and haplotype calling with CliqueSNV, PredictHaplo,
  ShoRAH or VILOCA (chosen from the diversity of the reads and the
  sequencing platform), with haplotype frequencies.
* **Networks** with the 95% parsimony limit or a relaxed mode that joins
  all data into one network, unsampled intermediates, pie charts or colour
  scales from any metadata column, a scale bar, interactive plots and
  export to GraphML/GML.
* **Summary statistics**: haplotype and nucleotide diversity, Watterson's
  theta, Tajima's D, Fu's Fs, R2, Fay & Wu's H, private haplotypes,
  Hardy-Weinberg tests, AMOVA, F_ST/Phi_ST, Snn and mismatch distributions.
* **Genotype-phenotype association**: the nested analysis of variance on
  the cladogram (Templeton et al. 1987, 1988; Templeton & Sing 1993), tree
  scanning, omeClust communities and deepBreaks.
* **Time-stamped data**: layered temporal networks (TempNet, Prost &
  Anderson 2011).
* **Recombination**: the cladogram-based test of Crandall & Templeton
  (1999).
* **A Shiny app**, `run_app()`, for all of the above.

Start with `vignette("tcsR")`, then `vignette("ngs")` and
`vignette("analysis")`. `vignette("crayfish")` is a worked example that
repeats a published TCS and diversity analysis (Buhay and Crandall 2005,
cave crayfish 16S) and compares the results with the paper.

## Install

```r
# install.packages("remotes")
remotes::install_github("kacrandall/tcsR", build_vignettes = TRUE)
```

To use the app, also install `shiny`, `bslib` and `DT`, then run
`tcsR::run_app()`.

## Quick start

```r
library(tcsR)
f <- system.file("extdata", "toy.fasta", package = "tcsR")
aln <- read_alignment(f)
pop <- sub(".*_", "", rownames(aln))

net <- tcs(f, pop = pop)          # 95% parsimony limit
tcs("my_alignment.nex")           # aligned FASTA (.fasta) or NEXUS (.nex)

# Real data: Aegla alacalufi 16S (Mol Ecol 2009, doi:10.1111/j.1365-294X.2008.04070.x)
nx  <- system.file("extdata", "A_alacalufi_16S.nex", package = "tcsR")
loc <- sub("^[^_]*_", "", rownames(read_alignment(nx)))   # locality from names
plot(tcs(nx, pop = loc))

# HIV-1 env clones (PNAS 2002, doi:10.1073/pnas.222522599): 30 networks at 95%
hiv <- system.file("extdata", "HIV_LA_env.fasta", package = "tcsR")
grp <- sub(".*_", "", rownames(read_alignment(hiv)))   # Patient / Victim / LA
plot(tcs(hiv, pop = grp, connect_all = TRUE), labels = FALSE, scale_bar = TRUE)

tcs("unaligned.fasta", align = TRUE)   # align with MAFFT first
net
summary(net)                      # frequencies, degree, outgroup weights
plot(net)                         # ggplot2, pie charts by population
plot(net, scale_bar = TRUE, step_labels = TRUE)   # scale of mutational steps
plot(net, interactive = TRUE)     # zoomable visNetwork widget

tcs(f, limit = 1, connect_all = TRUE)   # relaxed: one network, long joins dashed
export_network(net, "net.gml")          # Cytoscape / yEd
```

## Workflow

```r
library(tcsR)

# 1. Haplotypes, one way or the other -----------------------------------
# Option 1: aligned sequences (FASTA or NEXUS); identical sequences = haplotypes
x <- input_alignment("seqs.nex", metadata = "metadata.csv")
# Option 2: NGS reads per sample; haplotypes and frequencies are called
x <- input_ngs(data.frame(sample = c("s1", "s2"),
                          fastq1 = c("s1_R1.fq.gz", "s2_R1.fq.gz"),
                          fastq2 = c("s1_R2.fq.gz", "s2_R2.fq.gz")),
               reference = "ref.fasta", metadata = "metadata.csv",
               caller = "auto")

# 2. Network ---------------------------------------------------------------
net <- tcs(x)                                   # or tcs(x, connect_all = TRUE)
plot(net, color_by = "location")                # pies by any metadata column
plot(net, color_by = "viral_load")              # numeric column -> gradient
plot(net, color_by = "location", interactive = TRUE)

# 3. Summary statistics -----------------------------------------------------
diversity_stats(net, by = "location")  # n, h, Hd, Shannon, S, theta_W, pi,
                                       # Tajima's D, Fu's Fs, R2, raggedness,
                                       # private haplotypes (Fay & Wu's H with outgroup =)
hwe_test(net, individual = "individual")      # diploid, phased data
amova_test(net, by = "location")
pairwise_fst(net, by = "location")            # Hudson F_ST and Phi_ST
snn_test(net, by = "location")
plot(mismatch_distribution(net))

# Time-stamped data and recombination -----------------------------------
time_layers(net, "year")                  # haplotypes through time
plot_temporal(net, "year")                # TempNet-style layered network
diversity_stats(net, by = "year")         # statistics per time point
recombination_test(net)                   # Crandall & Templeton (1999)

# 4. Genotype-phenotype association -----------------------------------------
nest_clades(net)                          # the nesting design
nested_anova(net, "phenotype")            # Option 1: nested ANOVA on the cladogram
nested_anova(net, "phenotype", ploidy = "diploid")
omeclust_test(net, by = "phenotype")      # Option 2: omeClust communities
tree_scan(net, "phenotype", rounds = 2)   # Option 3: TreeScan
deepbreaks_test(net, "phenotype")         # Option 4: deepBreaks (machine learning)
```

Option 1 is the original cladistic analysis of phenotypic associations
(Templeton, Boerwinkle & Sing 1987; Templeton & Sing 1993). The nested
clade design is used as a nested analysis of variance (haplotypes in 1-step
clades, 1-step clades in 2-step clades, up to the total cladogram), laid out
like Table 1 of Templeton & Sing (1993): each level and each "within" clade
is tested against the error mean square, with F tests for haploid data and
permutation tests for all data. Permutations follow the conditional,
hierarchical procedure of Templeton et al. (1988): genotypes are permuted
over all individuals at the top level, and a clade that tests significant
is split into separate permutation categories for the levels below, after
contrasts between adjacent subclades show which subclades differ. Diploid
data use the nested average excesses of that paper (permutation only);
categorical phenotypes use the nested exact contingency
analysis (chi-square with margin-preserving permutations). It does not
include the geographic distance analysis (Dc/Dn) of Templeton, Routman & Phillips (1995).

The metadata file has one row per sample: the first column is the sample
id (the sequence label for aligned data, the sample name for NGS data), the
other columns are anything you want to colour by or test (location, date,
host, phenotype, `individual` for diploids). omeClust and deepBreaks are
Python tools: `pip install omeClust` and
`pip install deepBreaks "pandas<2.3" "scikit-learn<1.6"` (deepBreaks 1.1.2
fails with current pandas and scikit-learn).

## From NGS reads to a network

The haplotype callers and mappers are external programs. Install the ones
you need, for example with conda:
`conda install -c bioconda minimap2 samtools cliquesnv predicthaplo shorah viloca`.
For a CliqueSNV jar, use `options(tcsR.cliquesnv_jar = "/path/clique-snv.jar")`.

```r
bam  <- map_reads("s1_R1.fastq.gz", "s1_R2.fastq.gz", reference = "ref.fasta",
                  sample = "s1", threads = 8)
read_diversity(bam, "ref.fasta")          # pi from the reads
calls <- call_haplotypes(bam, "ref.fasta", caller = "auto")   # picks the caller
both  <- call_haplotypes(bam, "ref.fasta", caller = c("cliquesnv", "predicthaplo"))

# Several samples (hosts) in one network; pies show which samples share haplotypes
inp <- combine_calls(calls_s1, calls_s2, calls_s3)
net <- tcs(inp$sequences, weights = inp$weights, pop = inp$pop)

# Output produced outside R can be read directly
read_calls("snv_output/reads.fasta", "cliquesnv")
read_calls("ph_1_2263.fas", "predicthaplo")
read_calls("support/w-ref-1-2263.reads-support.fas", "shorah")

# Long reads: VILOCA, the only caller here benchmarked on PacBio and Nanopore
bam   <- map_reads("s1.fastq.gz", reference = "ref.fasta", preset = "map-ont")
calls <- call_haplotypes(bam, "ref.fasta", caller = "viloca", reads = "long")

# ShoRAH and VILOCA work window by window; the best-supported window is used
caller_windows("viloca_out")                          # regions and read support
read_calls("viloca_out", "viloca", window = "all")    # every window
```

How `caller = "auto"` chooses, based on Eliseev, Gibson et al. (2020):

| read diversity (pi) | caller | reason in the paper |
|---|---|---|
| < 0.005 (low) | CliqueSNV | most accurate at low mutation rates |
| 0.005-0.05 (HIV-1-like) | CliqueSNV, then PredictHaplo | PredictHaplo had the best precision, recall and UniFrac, but 2.1.4 crashes on most amplicon samples |
| > 0.05 (high) | CliqueSNV, with a warning | all callers lose accuracy |
| `goal = "count"` | VILOCA, then ShoRAH | closest to the true number of haplotypes |
| `reads = "long"` | VILOCA | the only caller benchmarked on PacBio and Nanopore reads |

If the chosen caller fails, `caller = "auto"` moves on to the next installed
one and records which it used in `attr(calls, "recommendation")`.
PredictHaplo is ranked first in Eliseev et al. (2020), but PredictHaplo 2.1.4
from Bioconda crashes on most samples of a few kb, so CliqueSNV is tried
first (see `inst/validation/reads_to_network/RESULTS.md`). VILOCA is the most
accurate caller tested there, but it reconstructs haplotypes only within a
window no longer than the reads, so with Illumina data a network from its
output covers one short window rather than the whole amplicon; it is the
recommendation for long reads and for counting haplotypes.

The pi cut-offs are provisional translations of the paper's mutation-rate
scenarios and can be changed with `recommend_caller(thresholds = ...)`.
VILOCA (Fuhrmann et al. 2024), which supersedes ShoRAH, was not in that
comparison, so its place rests on its own benchmark: more mutations
recovered at higher precision than ShoRAH on Illumina data, and 82% of true
mutations at perfect precision on long reads, against 69% recall and 68%
precision for the next-best method.

PEHaplo and SAVAGE are not wrapped because they produce contigs without
frequencies rather than full-length haplotypes. Jenever (O'Fallon et al.
2024) is not wrapped either: it is a transformer trained on human
Genome-in-a-Bottle samples that emits exactly two haplotypes per window, so
it cannot recover a viral swarm of many haplotypes at different
frequencies.

## Validation

`validate_dataset()` checks data sets against expected results (and,
optionally, TCS 1.21 output); see
`system.file("validation", "datasets", "README.md", package = "tcsR")` to
add your own. `inst/validation/run_validation.R` runs the simulation
studies (network recovery against known coalescent genealogies, agreement
with pegas and haplotypes, type I error and power of the association and
recombination tests, plus homoplasy and recombination simulated with
`simulate_arg()`) and `validation_report.Rmd` renders the report.

## How it works

* **Haplotypes.** Identical sequences are collapsed. A sequence with missing
  data joins a haplotype only if it is compatible with exactly one more
  complete haplotype (as in TCS). Gaps are missing data by default
  (`gaps = "fifth"` makes them a fifth state). IUPAC ambiguity codes are
  missing data by default (`ambiguity = "compatible"` matches them against the
  bases they stand for).
* **Connection limit.** The probability of parsimony for `j` steps uses
  Equations 6-8 of Templeton et al. (1992) with the Pitman estimator. It is
  integrated on the log scale around the mode, so it stays exact for very long
  alignments (checked against brute-force integration in the tests).
* **Network.** Haplotypes are joined level by level in order of increasing
  distance. Any pair that is not yet in the same network at that level is
  connected, so equally parsimonious alternatives show up as loops.
  Connections longer than one step pass through intermediate sequences. Those
  intermediates are reconstructed as real sequences, and any already present
  in the network are reused. This lets one missing ancestor be shared, so
  three tips that are each two steps from an unsampled ancestor form a star
  rather than a triangle.
* **Relaxed mode.** `connect_all = TRUE` keeps joining networks past the
  limit. Those edges are flagged `beyond_limit` and drawn dashed.

## Benchmarks (step 1)

Simulated coalescent alignments (`inst/benchmarks/benchmark.R`). Times are
elapsed seconds on a small cloud container.

| sequences | sites | haplotypes | limit | tcsR | pegas::haploNet | haplotypes::parsimnet |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1000 | 18 | 13 | 0.03 | 0.003 | 0.14 |
| 500 | 1000 | 31 | 13 | 0.11 | 0.004 | 2.2 |
| 1000 | 1500 | 31 | 17 | 0.30 | 0.007 | 9.4 |
| 2000 | 1500 | 41 | 17 | 0.68 | 0.012 | 36.3 |
| 500 | 1000 | 117 | 13 | 0.33 | 0.11 | 12.1 |
| 1000 | 1000 | 140 | 13 | 0.42 | 0.21 | 59.2 |

`pegas::haploNet` is faster because it only lists links and does not
reconstruct intermediate haplotypes. `tcsR` builds the full TCS-style network
with intermediates and is 5-140 times faster than `haplotypes::parsimnet`.

## Known differences and open validation items

* For long alignments, `tcsR`'s connection limit can differ by one or two
  steps from `haplotypes`/`pegas` (for example 13 vs 12 at 1000 sites). Their
  numerical integration over (0, 1) loses accuracy as the likelihood becomes
  sharply peaked. `tcsR`'s values match brute-force integration. This needs
  confirming against TCS 1.21 output.
* Outgroup weights use a provisional formula (the average of frequency share
  and connection share). They will be matched to TCS 1.21 on the validation
  data sets.

## References

* Templeton AR, Crandall KA, Sing CF (1992) A cladistic analysis of
  phenotypic associations with haplotypes inferred from restriction
  endonuclease mapping and DNA sequence data. III. Cladogram estimation.
  *Genetics* 132:619-633.
* Clement M, Posada D, Crandall KA (2000) TCS: a computer program to
  estimate gene genealogies. *Molecular Ecology* 9:1657-1659.
* Castelloe J, Templeton AR (1994) Root probabilities for intraspecific gene
  trees under neutral coalescent theory. *Mol Phylogenet Evol* 3:102-113.
* Templeton AR, Boerwinkle E, Sing CF (1987) A cladistic analysis of
  phenotypic associations with haplotypes inferred from restriction
  endonuclease mapping. I. Basic theory and an analysis of alcohol
  dehydrogenase activity in Drosophila. *Genetics* 117:343-351.
* Templeton AR, Sing CF, Kessling AM, Humphries SE (1988) A cladistic
  analysis of phenotype associations with haplotypes inferred from
  restriction endonuclease mapping. II. The analysis of natural
  populations. *Genetics* 120:1145-1154.
* Templeton AR, Sing CF (1993) A cladistic analysis of phenotypic
  associations with haplotypes inferred from restriction endonuclease
  mapping. IV. Nested analyses with cladogram uncertainty and
  recombination. *Genetics* 134:659-669.
* Prost S, Anderson CNK (2011) TempNet: a method to display statistical
  parsimony networks for heterochronous DNA sequence data. *Methods Ecol
  Evol* 2:663-667.
* Crandall KA, Templeton AR (1999) Statistical methods for detecting
  recombination. In: Crandall KA (ed) *The Evolution of HIV*, pp 153-176.
  Johns Hopkins University Press.
* Templeton AR et al. (2005) Tree scanning. *Genetics* 169:441-453.
* Rahnavard A et al. (2021) Omics community detection using
  multi-resolution clustering. *Bioinformatics* 37:3588-3594.
* Baghbanzadeh M et al. (2025) deepBreaks: a machine learning tool for
  identifying and prioritizing genotype-phenotype associations.
  *Scientific Reports*. doi:10.1038/s41598-025-25580-6
