# tcsR compared with fastHaN

fastHaN (Chi et al. 2023, *Mol Ecol Resour*,
<https://github.com/ChenHuaLab/fastHaN>) is a C program that builds TCS
and median-joining networks. This comparison is TCS against TCS only. Both
programs ran on the same data, one at a time, on the same 4-core, 16 GB
Linux container (R 4.3.3), on 14 and 15 December 2026.

## Short answer

* **Speed.** On fastHaN's own SARS-CoV-2 benchmark sets, fastHaN is faster
  up to about 600 genomes. Above that its time grows much faster than
  tcsR's. At 2,000 genomes tcsR takes 36 s, fastHaN takes 45 min on one
  thread and 12.7 min on four threads. At 5,000 genomes tcsR takes 104 s;
  fastHaN did not finish 3,000 genomes in an hour on four threads, and its
  paper reports 99,757 s (28 h) for 5,000.
* **Memory.** fastHaN uses much less: 0.5 GB at 2,000 genomes against
  2.1 GB for tcsR. tcsR needs about 1 GB per 1,000 genomes (12.3 GB for
  10,000 whole genomes).
* **Networks.** On clean data the two programs build almost the same
  network: the same haplotypes every time, and path lengths that agree for
  89 to 97% of haplotype pairs. On A. alacalufi the networks are
  identical. fastHaN's networks are slightly shorter (up to 3% fewer steps
  on SARS-CoV-2). On simulated data with recombination they have fewer
  extra steps and loops.
* **Real genomes with missing data.** The programs disagree. fastHaN's
  "modified TCS" mode, the fast one, drops every column that has an N or a
  gap in any sequence. On our 1,000 Nextstrain genomes that removed all
  29,903 sites and gave one haplotype. fastHaN's "original TCS" mode keeps
  the data but took about 3 min for 200 genomes (tcsR: 5 s), and it groups
  sequences with Ns into haplotypes differently from tcsR.

## Setup

**fastHaN build.** The repository now ships only binaries. Its C source was
deleted in February 2024, so I built it from the last commit that had the
source (`3725cb7`) with the authors' makefile flags plus `-fcommon`, which
current gcc needs:
`gcc -O2 -mavx -mavx2 -mfma -fcommon -D_linux ... -lm -lpthread -lz`.
On the 200-genome set the build gives the same network as the shipped
`fastHaN_linux` binary, in the same time (1.7 s).

**fastHaN has two TCS modes, and they do different things:**

| | `original_tcs` | `modified_tcs` |
|---|---|---|
| origin | port of TCS 1.21 | the TCS variant in PopART |
| connection limit | 95% (TCS 1.21 formula) | none; always one network |
| gaps | fifth state | column dropped |
| N and ambiguity codes | missing | column dropped |
| collapsing sequences with missing data | joins the first compatible haplotype in file order | (no missing data left) |
| intermediates | one vertex per step | only at branch points; chains become weighted edges |

To compare like with like, each mode was matched by a tcsR setting on
identical input:

* **`modified_tcs` against tcsR with no limit** (`limit = 100000`) on the
  alignment with the same columns removed (`mask.py`). Suite A1.
* **`original_tcs` against tcsR with gaps as a fifth state**
  (`gaps = "fifth"`) and the connection limit set to fastHaN's value.
  Suites A2 and B.

**Connection limit.** For SARS-CoV-2 length alignments fastHaN's TCS 1.21
formula gives 73 steps (29,670 sites) or 74 (29,903 sites). tcsR's
`parsimony_limit()` gives 77 for both. The TCS 1.21 code uses b = 3 in
Templeton et al.'s equation; tcsR uses b = 2, following pegas and
haplotypes. The limit was fixed at fastHaN's value in the matched runs, so
only the algorithms differ. (`parsimony_limit(29670, b = 3)` fails with
NaN in tcsR, which is worth fixing separately.)

**Timing.** Wall time and peak resident memory are from `/usr/bin/time`
for the whole process. For tcsR this includes starting R, loading the
package and reading the FASTA (0.5 to 1 s for small sets). For fastHaN it
includes reading the PHYLIP file. Runs were stopped at 1 hour.

## Data

* **fastHaN's published benchmark** (`Benchmark/Test*.phy.gz` in their
  repository): 200 to 5,000 SARS-CoV-2 genomes of 29,670 aligned sites,
  the sets behind the paper's timing figure. They are clean: under 0.2%
  non-ACGT characters.
* **Nextstrain genomes**: the earlier tcsR benchmark set
  (`../sarscov2/`), taken from Nextstrain's open data again and aligned to
  MN908947.3 with `align_to_ref.py`. These are nested subsets of 200, 500,
  1,000 (the earlier 1,000 set), 2,000, 5,000 and 9,999 genomes
  (`subsets.py`, seed 1). Like most real genome sets they contain runs of
  N.
* **Standard examples**: HIV LA env (132 sequences, 939 sites) and
  *A. alacalufi* 16S (42 sequences, 496 sites) from `inst/extdata`.

## Speed and memory

![time](results/time_vs_n.png)

Suite A1, fastHaN's data, PopART-style TCS (`results/timings.csv`):

| genomes | tcsR | fastHaN, 1 thread | fastHaN, 4 threads | fastHaN paper (1 thread, i3) | peak memory tcsR / fastHaN 1 thread |
|---|---|---|---|---|---|
| 200 | 3.9 s | 1.6 s | 1.0 s | | 342 / 24 MB |
| 400 | 7.4 s | 4.7 s | 2.1 s | 9 s | 484 / 49 MB |
| 600 | 9.7 s | 21 s | 9.0 s | | 640 / 83 MB |
| 800 | 12 s | 65 s | 30 s | | 805 / 120 MB |
| 1,000 | 17 s | 126 s | 55 s | 232 s | 974 / 160 MB |
| 2,000 | 36 s | 45 min | 12.7 min | | 2.1 GB / 490 MB |
| 3,000 | 62 s | not run | > 1 h | | 3.0 GB / |
| 4,000 | 83 s | not run | not run | | 3.9 GB / |
| 5,000 | 104 s | not run | not run | 99,757 s (28 h) | 4.8 GB / |

Original TCS (TCS 1.21 algorithm, gaps as a fifth state):

| data | genomes | tcsR | fastHaN `original_tcs`, 4 threads |
|---|---|---|---|
| fastHaN's (A2) | 200 | 3.4 s | 207 s |
| fastHaN's (A2) | 5,000 | 158 s | not run (200 took more than 7 min on 1 thread) |
| Nextstrain (B) | 200 | 4.8 s | 176 s |
| Nextstrain (B) | 1,000 | 24 s | not run |
| Nextstrain (B) | 10,000 | 17 min, 12.3 GB | not run |

On the Nextstrain genomes, `modified_tcs` finished 1,000 genomes in 0.5 s
because it removed every site and returned a single haplotype.

Small examples (`results/small_datasets.csv`): fastHaN `original_tcs`
takes 0.3 s (HIV) and 0.01 s (*A. alacalufi*). tcsR's `tcs()` takes 0.2 s
for each, or 0.5 s with R start-up.

## Do the networks agree?

`compare.R` matches haplotypes by their member sequences and compares
shortest-path lengths between every pair of haplotypes found by both
programs (`results/network_comparison.csv`, `results/small_datasets.csv`).

| data | mode | haplotypes tcsR / fastHaN (identical) | intermediates tcsR / fastHaN | total steps tcsR / fastHaN | networks | pairs with equal path length |
|---|---|---|---|---|---|---|
| *A. alacalufi* | original | 15 / 15 (15) | 3 / 3 | 17 / 17 | 1 / 1 | 100% |
| HIV LA env | original | 124 / 124 (124) | 191 / 193 | 286 / 287 | 35 / 35 | 89% |
| fastHaN 200 | original | 188 / 188 (188) | 809 / 807 | 998 / 996 | 2 / 2 | 97% |
| fastHaN 200 | PopART-style | 188 / 188 (188) | 726 / 719* | 916 / 908 | 1 / 1 | 97% |
| fastHaN 1,000 | PopART-style | 873 / 873 (873) | 2,579 / 2,500* | 3,476 / 3,394 | 1 / 1 | 96% |
| fastHaN 2,000 | PopART-style | 1,711 / 1,711 (1,711) | | 6,463 / 6,247 | 1 / 1 | 94% |
| Nextstrain 200 | original | 199 / 195 (192) | | 1,353 / 1,269 | 1 / 1 | 8% |

\* fastHaN's PopART mode leaves out intermediates of degree 2; the count
shown is explicit intermediates plus the hidden ones on weighted edges.

* **Same haplotypes.** On every clean data set both programs group the
  sequences into exactly the same haplotypes.
* **fastHaN's networks are a little shorter.** At 2,000 genomes fastHaN
  places intermediates so that the network has 3.3% fewer steps. The
  difference grows with sample size. Where path lengths differ, they
  usually differ by one or two steps.
* **Missing data changes the answer.** On the Nextstrain 200 set, with Ns,
  the programs form different haplotypes (199 against 195) and the path
  lengths agree for only 8% of pairs. Two things cause this. fastHaN merges
  a sequence with Ns into the first compatible haplotype in file order,
  even when it fits more than one. tcsR processes sequences from most to
  least complete and merges only when exactly one haplotype fits. Also,
  with many Ns, network paths can be much shorter than sequence distances
  in both programs. Neither result is clearly right, but the results depend
  on how the program handles missing data.

## Accuracy against known genealogies

Woolley, Posada and Crandall (2008, *PLoS ONE* 3:e3122) compared network
methods on simulated data with known histories. This test follows that
design for the two TCS programs (`accuracy.R`). It uses 30 sequences of
800 sites simulated under the coalescent with `tcsR::simulate_arg()`:
θ = 0.003, 0.01 and 0.03 per site, recombination ρ = 0, 10 and 50, and 20
replicates of each, 180 data sets in all. Every network was scored with
`tcsR::compare_to_truth()`:

* excess steps: network length minus the true number of mutations
* loops
* split recall: the share of true splits that appear as a single link
* distance match: the share of haplotype pairs whose path length equals
  their sequence distance

fastHaN's PopART mode crashed on 11 of the 180 data sets ("Intermediate
vertex has degree less than 2"). Those replicates are left out for all four
methods (`results/accuracy_summary.csv`; raw values in
`results/accuracy.csv`).

Selected rows at θ = 0.01 and 0.03:

| ρ | θ | mode | excess steps tcsR / fastHaN | loops tcsR / fastHaN | split recall tcsR / fastHaN | distance match tcsR / fastHaN |
|---|---|---|---|---|---|---|
| 0 | 0.01 | 95% limit | -9.8 / -9.9 | 0.05 / 0.05 | 0.83 / 0.83 | 0.98 / 0.98 |
| 0 | 0.01 | no limit | 1.3 / 1.2 | 0.11 / 0.11 | 0.98 / 0.99 | 0.97 / 0.97 |
| 10 | 0.01 | 95% limit | 13.3 / 11.9 | 1.26 / 1.00 | 0.40 / 0.41 | 0.76 / 0.76 |
| 50 | 0.01 | 95% limit | 39.9 / 35.1 | 4.28 / 3.06 | 0.15 / 0.16 | 0.54 / 0.53 |
| 50 | 0.01 | no limit | 40.6 / 31.7 | 4.28 / 3.78 | 0.14 / 0.14 | 0.53 / 0.59 |
| 50 | 0.03 | no limit | 127 / 99 | 2.0 / 1.7 | 0.13 / 0.12 | 0.23 / 0.33 |

(Negative excess steps with the 95% limit mean that some mutations fall
between separate networks and are not counted.)

* **Without recombination the two programs perform the same.** They
  recover more than 80% of true splits with the 95% limit, and almost all
  of them with no limit.
* **With recombination both programs degrade, as Woolley et al. found for
  every method.** fastHaN's networks have 10 to 25% fewer extra steps and
  fewer loops. Split recall is about the same.
* The gap appears even between tcsR and fastHaN's port of TCS 1.21, so it
  lies in how tcsR picks intermediates and closes loops, not in the
  connection limit. This is the clearest place to improve tcsR.

## Reproduce

```sh
# fastHaN from source
git clone https://github.com/ChenHuaLab/fastHaN && cd fastHaN
mkdir ../fsrc && git archive 3725cb7 | tar -x -C ../fsrc && cd ../fsrc
make c1="gcc -ggdb -w -O2 -mavx -mavx2 -mfma -fcommon"
export FASTHAN=$PWD/fastHapNetwork

# data: fastHaN's sets -> data/fh/T{n}.phy + .fasta (awk one-liner below),
# masked copies -> data/fhm with mask.py, Nextstrain subsets -> data/ns
#   zcat Test1000.phy.gz > T1000.phy
#   awk 'NR>1{print ">"$1"\n"$2}' T1000.phy > T1000.fasta
#   python3 mask.py data/fh/T1000 data/fhm/T1000
#   python3 subsets.py n10000.aln.fasta ../sarscov2/results/n1000.strains.txt data/ns
#   Rscript to_phylip.R HIV_LA_env.fasta data/hiv   # any alignment -> .phy + .fasta

bash queue.sh data out                    # all timing runs, serially
Rscript summarise.R out results           # tables + plot
Rscript accuracy.R results/accuracy.csv 20
Rscript accuracy_summary.R results/accuracy.csv results/accuracy_summary.csv
```

For speed, the single-thread fastHaN run at 3,000 genomes and the
`original_tcs` runs at 400 and 500 genomes were stopped by hand: a smaller
or multi-threaded run had already shown they would take more than an hour.
