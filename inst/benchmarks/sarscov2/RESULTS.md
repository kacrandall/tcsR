# tcsR on SARS-CoV-2 whole genomes

Run on 14 December 2026 on a 4-core, 16 GB Linux container (R 4.3.3).

## Data

Source: Nextstrain open SARS-CoV-2 data (GenBank-derived),
`https://data.nextstrain.org/files/ncov/open/metadata.tsv.zst` and
`sequences.fasta.zst`; reference MN908947.3.

| | records |
|---|---|
| metadata records | 9,448,682 |
| exact collection date (YYYY-MM-DD) | 9,358,222 |
| + region, country, human host, length >= 29,000, coverage >= 0.95, Nextclade QC good, unique strain name | **7,585,045** |
| ... of these with division (state/province) | 7,585,044 |
| ... with Pango lineage | 7,585,044 |
| ... with Nextstrain clade | 7,584,866 |
| ... with WHO clade | 6,805,654 |
| ... with originating lab | 6,826,832 |
| ... with sex | 1,804,734 |
| ... with age | 1,788,602 |
| ... with location (city) | 255,607 |

Genomes were sampled evenly over 415 region x collection-month cells
(`sample_genomes.py`, seed 1). The 1,000 set is a subset of the 10,000 set.

| set | regions | countries | dates |
|---|---|---|---|
| 1,000 | 6 | 62 | 2019-12-26 to 2026-11-23 |
| 10,000 | 6 | 96 | 2019-12-23 to 2026-11-23 |

All 10,000 strains were found in the sequence file; 9,999 mapped to the
reference with minimap2 (`align_to_ref.py`, 30 s). Strain lists are in
`results/`.

## Results (`bench.R`, default settings, 95% connection limit)

| | 1,000 genomes | 10,000 genomes |
|---|---|---|
| sites | 29,903 | 29,903 |
| haplotypes | 971 | 9,274 |
| connection limit (steps) | 77 | 77 |
| networks | 1 | 1 |
| intermediates | 3,283 | 13,293 |
| edges | 4,799 | 48,751 |
| independent cycles | 546 | 26,185 |
| pairwise differences, median / max | 67 / 192 | 70 / 201 |
| read alignment + metadata | 2.8 s | 25 s |
| `tcs()` | 27 s | 20.5 min |
| plot (png) | 63 s | 70 s |
| total wall time | 1 min 55 s | 24 min 23 s |
| peak memory (RSS) | 1.7 GB | 11.8 GB |

Because the limit for whole genomes is 77 steps and the median distance is
about 70, everything joins into one network at the 95% limit, so
`connect_all = TRUE` gives the same result and was not run separately.

Before the changes in this branch, `tcs()` took 210 s on the 1,000 set and
ran out of memory (13 GB) on the 10,000 set; the network for the 1,000 set
is identical before and after.
