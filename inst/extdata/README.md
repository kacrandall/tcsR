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
* `Orconectes_cave_16S.fasta`: mitochondrial 16S rDNA haplotypes of the
  stygobitic (cave) crayfishes *Orconectes australis packardi* (H01-H16),
  *O. incomptus* (H17-H20), *O.* sp. nov. (H21-H25, since described as
  *O. barri*) and *O. a. australis* (H26-H69), plus the outgroups
  *Cambarus gentryi* and *C. graysoni*. 71 sequences, GenBank
  AY853595-AY853665, aligned with MAFFT (`--auto`) to 485 sites, the
  length given in the paper. Haplotype numbers are the paper's.
  `Orconectes_cave_16S_accessions.csv` maps labels to accessions.
  Note that the GenBank sequences of haplotypes 1 and 7 are identical.
* `Orconectes_cave_samples.csv`: one row per sequenced individual (462),
  with its haplotype, species, cave, state and county, transcribed from
  Table 1 of the paper. Source: Buhay JE, Crandall KA (2005) Molecular
  Ecology 14:4259-4273, doi:10.1111/j.1365-294X.2005.02755.x. (The text
  of the paper says 421 individuals; Table 1 lists 462, of which 321 are
  *O. a. australis*.)
