# tcsR (development)

* The Table 5 grid now runs at 2,000 replicates per effect size instead of
  100, in parallel (`val_association()` gains `cores`, `run_validation()`
  gains `assoc_reps`), and `table5_summary()` reports every rate with a 95%
  Wilson interval. At 100 replicates the uncorrected and Bonferroni-adjusted
  nested-ANOVA type I errors had overlapping intervals, so the table could not
  show on its own that the correction works; it now can (0.176 [0.159, 0.194]
  against 0.046 [0.037, 0.057]). Tree scanning's family-wise error rate moves
  from 0.063 to 0.078 [0.066, 0.091], which agrees with the independent pooled
  estimate of 0.076 from the Table 2 arms. The published Table 5 values in
  `expected.csv` are updated and their tolerance tightened from 0.1 to 0.05.
* New validation against the original TCS 1.21 program
  (`inst/validation/tcs121/`): a headless runner for `TCS1.21.jar` and
  `compare_tcs121.R`, which compares connection limits, haplotypes and
  networks on the three published alignments. The limits and haplotype sets
  agree on all three. The 74 vs 77-step difference at 29,903 sites comes
  from TCS 1.21's 2,000-step numerical integration, not from its `b = 3`.
* `parsimony_limit()` no longer fails for `b > 2`: the likelihood is now
  integrated only where Equation 6 is positive.
* `tcs()` gains `b`, the number of alternative states per site in the
  connection-limit equation of Templeton et al. (1992). `b = 2` (the
  default) follows *pegas* and *haplotypes*; `b = 3` is what TCS 1.21
  hard-codes. The limit is almost insensitive to it: identical from 100 to
  29,903 sites, with the parsimony probability moving in the sixth decimal.
* New `simulate_reads()` and `score_calls()`: draw sequencing reads from a
  known haplotype set and score a caller's output against that truth, so the
  NGS path can be measured end to end rather than only at its parsers.
* `compare_to_truth()` reports link precision as well as recall:
  `split_precision`, `beyond_limit_links` and `beyond_limit_true`, so the
  false-link rate of `connect_all = TRUE` can be stated.
* `homoplasy_sites()` documents its measured recall and precision, and warns
  that it is not usable under recombination, where nearly every call is a
  false positive. Use `recombination_test()` first.
* `recombination_test()` documents the tail of equation 5.3 of Crandall and
  Templeton (1999): the chapter's worked example reports the strict tail
  (0.0008) while its equation specifies the inclusive tail (0.0179), and
  `tcsR` follows the equation.
* `nested_anova()` documents that `p_bonferroni` is the column to use: the
  unadjusted procedure of the original method rejects at some level in about
  16% of null runs, against about 5% adjusted.
* The validation suite runs replicates in parallel (`cores`), adds
  `val_stats_extra()` (Fay and Wu's H, raggedness, R2, Hudson's Fst, Phi_ST
  and Snn, none of which had a comparison before), `val_ngs_end_to_end()`,
  and `table2_summary()` / `table2_noise_floor()`, which report confidence
  intervals and pool the condition that was in the table twice.
* New `check_published_tables()` and a `validation` GitHub Actions workflow:
  the suite is re-run and every value published in the manuscript
  (`inst/validation/expected.csv`) is checked, so a table entry cannot drift
  without a red build.

* New worked example, `vignette("crayfish")`, with data: 16S haplotypes of
  stygobitic *Orconectes* crayfishes from Buhay and Crandall (2005,
  Molecular Ecology 14:4259-4273; GenBank AY853595-AY853665) and the
  individuals per cave from the paper's Table 1
  (`extdata/Orconectes_cave_16S.fasta`, `Orconectes_cave_samples.csv`).
  The vignette and `tests/testthat/test-crayfish.R` check the network
  (9-step limit, *packardi* as a separate network, ancestral haplotypes 7
  and 27) and the diversity statistics against the published results.
* `diversity_stats()` reports the sampling standard deviation of
  nucleotide diversity, `pi_sd` and `pi_site_sd` (Nei 1987 eq. 10.7), as
  in DnaSP and the published tables that use it.

* VILOCA (Fuhrmann et al. 2024) joins the haplotype callers:
  `call_haplotypes(caller = "viloca")`, `read_calls(caller = "viloca")` and
  `available_callers()`. It supersedes ShoRAH from the same group, uses the
  per-base quality scores and variational inference, and is the only caller
  here benchmarked on PacBio and Oxford Nanopore reads. `call_haplotypes()`
  takes `reads` ("short" or "long", which also sets VILOCA's default window
  size), `window_size`, `insert_bed` for primer tiling and `mode`.
* `recommend_caller()` takes `reads`, and recommends VILOCA for long reads
  and for `goal = "count"`.
* Window-based callers no longer silently use their first window.
  `read_calls()` takes several window files or a run's output directory,
  with `window = "best"` (the window with the most read support, used by
  `call_haplotypes()`) or `window = "all"`. The new `caller_windows()` lists
  a run's windows with their regions, haplotype counts and read support.
  Frequencies are normalised within each window, not across windows.

* `tcs()` now handles whole-genome alignments. It failed on alignments longer
  than about 5,000 sites ("variable names are limited to 10000 bytes"), and
  compared haplotypes over every site. Haplotype collapsing, distances and
  network building now use only the sites with more than one state; the
  networks are identical to before on every test and validation data set.
  415 SARS-CoV-2 genomes (29,903 sites) now take 4.5 seconds.
* `inst/benchmarks/sarscov2/`: scripts that choose genomes with full
  metadata from Nextstrain open data, spread over region and month, align
  them to the reference with minimap2, and time `tcs()` on them.
* `tcs()` scales to 10,000 whole genomes. Distances compare 32 sites per
  machine word on bit-packed sequences, the node table is stored as bytes,
  intermediate genomes are no longer cached in full, and encoding works in
  row blocks. 1,000 SARS-CoV-2 genomes: 210 s to 27 s (identical network);
  10,000: 20.5 min and 11.8 GB peak, where it ran out of memory before. See
  `inst/benchmarks/sarscov2/RESULTS.md`.
* `plot()` uses sparse stress (100 pivots) for networks of more than 3,000
  nodes; full stress needed memory that grows with the square of the size.

# tcsR 0.1.3

* `nested_anova()` adds Bonferroni-adjusted p values: `p_bonferroni`
  (permutation) and `p_F_bonferroni` (F test). Level rows are multiplied by
  the number of nesting levels; within-clade rows by the number of clades
  tested at that level.
* `simulate_arg()` simulates sequences under the coalescent with
  recombination (Hudson 1983), Jukes-Cantor mutation and gamma rate
  variation among sites, returning the true mutations, homoplastic sites and
  breakpoints. It matches theta x a_n for mutations and msprime for the
  number of recombination events.
* Validation suite: new experiments on homoplasy (gamma rate variation) and
  recombination (rho 0 to 50) score network loops and length, the
  `homoplasy_sites()` calls, the null behaviour of the association tests and
  the false positive rate, power and breakpoint placement of
  `recombination_test()`.

# tcsR 0.1.2

* Validation suite: `simulate_coalescent()` simulates genealogies with a
  known haplotype tree; `compare_to_truth()` scores a network against it;
  `compare_tcs_gml()` compares a network with TCS 1.21 output;
  `validate_dataset()` checks data sets against an `expected.yaml`.
  `inst/validation/run_validation.R` runs simulation studies of network
  recovery, agreement with pegas and haplotypes, and the type I error and
  power of the association and recombination tests, and
  `validation_report.Rmd` renders the report.

# tcsR 0.1.1

* Character changes on the network: `edge_mutations()` lists the alignment
  column and states that change on every link (with amino-acid changes and
  synonymous/nonsynonymous effects given a reading `frame`);
  `homoplasy_sites()` lists sites that change more than once.
* `plot()`: `mutations = TRUE` labels links with their changes,
  `highlight_sites` draws every link where chosen sites change in red,
  `edge_colour = "type"` or `"effect"` colours links by transition /
  transversion or synonymous / nonsynonymous change. In the interactive plot,
  hovering over a link shows its change.
* The app's Network tab has these options plus tables of changes and
  homoplasies.

# tcsR 0.1.0

First release.

## Haplotypes and networks

* `read_alignment()` reads aligned FASTA and NEXUS (optionally aligning with
  MAFFT); `input_alignment()`, `input_calls()` and `input_ngs()` attach
  sample metadata (`read_metadata()`).
* `tcs()`: statistical parsimony with the 95% connection limit (Templeton,
  Crandall & Sing 1992, eqs 6-8), unsampled intermediates, gap and
  ambiguity handling, and `connect_all = TRUE` to join all networks with
  longer branches.
* `plot()`: pie charts or colour scales by any metadata column, scale bar
  of mutational steps, collapsed long branches, interactive visNetwork
  plots; `export_network()` to GML, GraphML or CSV.

## NGS

* `map_reads()`, `read_diversity()`, `recommend_caller()`,
  `call_haplotypes()` (CliqueSNV, PredictHaplo, ShoRAH), `read_calls()`
  and `combine_calls()`.

## Statistics

* `diversity_stats()`, `hwe_test()`, `amova_test()`, `pairwise_fst()`,
  `snn_test()`, `mismatch_distribution()`.

## Association, time and recombination

* `nest_clades()` and `nested_anova()`: nested analysis of variance on the
  cladogram with the conditional permutation procedure, average excesses
  for diploid data, adjacent-subclade contrasts and nested exact
  contingency tests.
* `tree_scan()`, `omeclust_test()`, `deepbreaks_test()`.
* `time_layers()` and `plot_temporal()` for time-stamped data.
* `recombination_test()` (Crandall & Templeton 1999).

## App and documentation

* `run_app()` opens the Shiny app; three vignettes cover the workflow.
