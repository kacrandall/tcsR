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
