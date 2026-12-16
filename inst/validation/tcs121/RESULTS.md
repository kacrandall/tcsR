# Concordance with TCS 1.21

This run compares tcsR with the original TCS 1.21 program (Clement, Posada and Crandall 2000) on the
three published alignments in `inst/extdata`. Gaps are treated both ways, as missing data (the TCS
default) and as a fifth state.

**TCS 1.21.** The binary is `TCS1.21.jar`, built 1 July 2005. It comes from the authors' `tcs1.21.zip`,
archived by the Internet Archive from `darwin.uvigo.es/download/` on 2006-10-28. The zip's SHA-1 is
`b4b42cd4e5fc9030ba3da5b081712d05a0566bdd`, which matches the archive's own record.

**Headless run.** TCS was run without its GUI by calling `clad.TCS.runTCS` from `java/RunTCS.java`.
TCS's message dialogs were redirected to stderr by `java/javax/swing/JOptionPane.java`. Nothing else
in TCS was changed.

**Inputs.** Both programs read the same alignment. tcsR reads it and writes it out as sequential PHYLIP
with 10-character ids, and TCS reads that PHYLIP file.

**To reproduce:**

    Rscript inst/validation/tcs121/compare_tcs121.R tcs121_results

You need a JDK (11 or later). Set `TCS121_JAR` to use a local copy of the jar instead of the download.

## 1. Connection limit: b = 2 versus b = 3

On all three data sets, TCS 1.21 and tcsR give the same 95% limit: 9 steps for *A. alacalufi* (496
sites), 13 for HIV-1 *env* (939) and 9 for the crayfish (485).

TCS 1.21 does hard-code `b = 3` (`clad.Utils.calcPars`). That choice is **not** what drives the
difference reported for long alignments. With tcsR's integration, `b = 2` and `b = 3` give the same
limit at every length tested, from 100 to 29,903 sites. The table below is `limit_by_length.csv`.

| sites | TCS 1.21 | tcsR b = 2 | tcsR b = 3 |
|---:|---:|---:|---:|
| 100 to 10,000 (11 lengths) | identical | identical | identical |
| 20,000 | 61 | 63 | 63 |
| 29,903 | **74** | **77** | **77** |

The gap above about 10 kb comes from TCS 1.21's numerical integration. It integrates the Templeton
et al. (1992) likelihood with a fixed 2,000-step Riemann sum over q in (0, 1), so the grid step is
0.0005. For long alignments the posterior of q sits within a few grid cells of zero, and the sum
overestimates the Pitman estimate of q. That pulls the cumulative probability down and the limit
with it.

`compare_tcs121.R` includes an exact R port of `calcPars`, and it reproduces the program's limits at
every length. Two checks isolate the cause:

- **Finer grid:** with 200,000 steps instead of 2,000, the port gives 63 and 77 steps, the same as tcsR.
- **b = 2 in the port:** the port still gives 61 and 74.

So the 77 against 73 to 74 difference is a quadrature artefact of TCS 1.21. It is not a modelling
choice of b, and tcsR's value is the more accurate one.

The comparison also exposed a bug in tcsR, now fixed. For b > 2 the last factor of Equation 6,
`1 - 2q(1 - q/b)`, turns negative near q = 1, and `parsimony_limit(b = 3)` failed with NaNs. The
likelihood is now integrated only where it is defined.

## 2. Haplotypes and networks

The full table is in `results/concordance.csv`.

| data set | gaps | haplotypes (same set) | networks | intermediates TCS / tcsR | total steps TCS / tcsR | loops TCS / tcsR | shortest paths equal (connected pairs) |
|---|---|---|---|---|---|---|---|
| *A. alacalufi* 16S | missing | 12 (yes) | 1 / 1 | 1 / 1 | 12 / 12 | 0 / 0 | 100% (isomorphic) |
| *A. alacalufi* 16S | fifth | 15 (yes) | 1 / 1 | 3 / 3 | 17 / 17 | 0 / 0 | 100% (isomorphic) |
| HIV-1 *env* | missing | 124 (yes) | 30 / 30 | 192 / 229 | 292 / 337 | 6 / 14 | 63% |
| HIV-1 *env* | fifth | 124 (yes) | 35 / 35 | 193 / 191 | 287 / 286 | 5 / 6 | 89% |
| crayfish 16S | missing | 70 (yes) | 4 / 4 | 37 / 44 | 110 / 119 | 7 / 9 | 91% |
| crayfish 16S | fifth | 70 (yes) | 4 / 4 | 43 / 50 | 115 / 124 | 6 / 8 | 91% |

**Agreement.** Across all six runs:

- The haplotype sets are identical.
- The number of networks is identical.
- Which haplotypes are connected to which is identical.
- The *A. alacalufi* networks are isomorphic to TCS 1.21's.

**Differences.** On HIV-1 and the crayfish, the networks differ in detail:

- **Crayfish (both gap settings) and HIV-1 with gaps as missing:** tcsR keeps more alternative
  connections (loops) and the intermediates they need. Its total step count is 8% higher on the
  crayfish and 15% higher on HIV-1.
- **HIV-1 with gaps as a fifth state:** the two programs nearly agree. tcsR has 286 steps against
  TCS's 287.

**Path lengths.** Where shortest-path lengths between sampled haplotypes differ, tcsR's are usually
the shorter:

| run | pairs shorter in tcsR | pairs shorter in TCS |
|---|---:|---:|
| crayfish, either gap setting | 124 | 4 |
| HIV-1, gaps as missing | 674 | 8 |
| HIV-1, fifth state | 105 | 23 |

**Cause.** tcsR keeps every equally parsimonious connection. TCS 1.21 keeps a subset, chosen by its
connection metric (`TCS.bestMetric`). Pinning this down to individual connections is the remaining
work.

## Files

- `compare_tcs121.R` runs the comparison.
- `java/` holds the headless runner, the dialog redirect and `LimitTCS.java`, which calls TCS's own
  `calcPars`.
- `results/` holds the CSV tables and run info. TCS 1.21's own logs and GML graphs for each run are in
  the project's validation folder.
