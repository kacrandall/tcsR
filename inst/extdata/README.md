# Example data

* `toy.fasta`, `toy.nex`: small made-up alignment (the same data in FASTA and
  interleaved NEXUS format) used in examples and tests.
* `A_alacalufi_16S.nex`: 16S rDNA alignment of *Aegla alacalufi*
  (42 sequences, 496 sites; MacClade 4 NEXUS with old Mac line endings).
  Sequence names end in the collecting locality. Source:
  Molecular Ecology (2009) 18:904-918, doi:10.1111/j.1365-294X.2008.04070.x.
* `calls/`: haplotype caller output examples (see `calls/README.md`).
* `HIV_LA_env.fasta`: 132 HIV-1 envelope (env) clone sequences from a
  transmission case study (patient, victim and local control samples),
  GenBank AY156743-AY156907, aligned with MAFFT (`--auto`). Labels are
  `<clone>_<group>`; `HIV_LA_env_accessions.csv` maps them to accessions.
  Source: PNAS (2002), doi:10.1073/pnas.222522599.
* `omeclust/clusters_HIV_LA.txt`: omeClust output for the HIV-1 env data
  (`omeclust_test(net, by = "group")`), used to test the parser.
* `deepbreaks/`: deepBreaks 1.1.2 report tables for the HIV-1 env data,
  classifying patient, victim and LA control sequences (3-fold
  cross-validation), used to test the reader. Positions are numbered as
  deepBreaks numbers them, after dropping columns with more than 70% gaps.
