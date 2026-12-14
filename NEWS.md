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
