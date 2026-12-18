# Reads to network, end to end

This closes the experiment the review asked for: reads are simulated from a
known genealogy, haplotypes are called from them with the real callers, a
network is built from the calls, and that network is scored against the true
genealogy and against the network built from the true haplotypes. Because
the second network is scored the same way, the difference between the two
is the error the calling step adds.

CliqueSNV 2.0.3, VILOCA 1.2.0 and PredictHaplo 2.1.4 installed cleanly from
Bioconda (with minimap2 2.31 and samtools 1.24), so no caller was replaced
by a stand-in. PredictHaplo crashed on 18 of the 20 samples (see below).
Script: `reads_to_network.R`. Raw output: `results/`.

## Design

* **Truth.** `simulate_coalescent(n = 10, L = 1200, theta)`, infinite sites,
  at theta = 0.005 and 0.02, seeds 9000 + replicate. Identical sequences are
  merged, leaving 6.5 (theta 0.005) and 8.6 (theta 0.02) distinct
  haplotypes on average, at within-sample frequencies proportional to
  1 / rank (the rarest is about 3%).
* **Reads.** `simulate_reads()`: 2 × 250 paired-end, insert 600, 0.2%
  substitution error, 2,000× depth. Mapped with `map_reads()` (minimap2).
* **Calling.** `call_haplotypes()` with default settings, 4 threads,
  `min_freq = 0.01`. CliqueSNV returns full-length haplotypes. VILOCA returns
  local haplotypes in 201 bp windows; every window is scored (15 per sample)
  and windows are averaged within a replicate.
* **Networks.** `tcs(connect_all = TRUE)` on the true haplotypes and on the
  called haplotypes, over the same reference span.
* **Scoring.** Caller accuracy with `score_calls()`. For the network, every
  true haplotype is placed at its nearest call, each bridge of the network
  then splits the true haplotypes in two, and those splits are compared with
  the informative splits of the true genealogy inside the span (recall: share
  of true splits the network shows; precision: share of the network's splits
  that are true).
* **Replicates.** 10 per condition. VILOCA at theta = 0.02 has 5: it takes
  6 to 12 minutes a sample, and the run was stopped by a 2-hour limit on
  background jobs in the session it ran in. The weekly CI job runs all 10.
* **Depth.** CliqueSNV alone was also run at 500× and 5,000× (it takes
  seconds; VILOCA takes minutes).

Intervals are mean ± 1.96 SE over replicates, clipped to the range the
quantity can take.

## Results at 2,000×

| theta | caller | reps | haplotype recall | precision | frequency error | split recall, true-haplotype network | split recall, called network | split precision, called network |
| :-- | :-- | --: | :-- | :-- | :-- | :-- | :-- | :-- |
| 0.005 | CliqueSNV | 10 | 0.42 [0.29, 0.55] | 0.81 [0.59, 1.00] | 0.28 [0.18, 0.39] | 1.00 | 0.42 [0.18, 0.66] | 0.71 [0.42, 1.00] |
| 0.005 | VILOCA (201 bp windows) | 10 | 0.995 [0.99, 1.00] | 1.00 | 0.020 [0.015, 0.025] | 1.00 | 1.00 | 1.00 |
| 0.02 | CliqueSNV | 10 | 0.46 [0.38, 0.54] | 0.68 [0.58, 0.78] | 0.32 [0.22, 0.42] | 1.00 | 0.73 [0.58, 0.88] | 0.86 [0.71, 1.00] |
| 0.02 | VILOCA (201 bp windows) | 5 | 0.99 [0.98, 1.00] | 1.00 | 0.033 [0.027, 0.040] | 1.00 | 0.996 [0.99, 1.00] | 1.00 |

**The calling step is the whole of the error.** The network built from the
true haplotypes recovers every true split, with precision 1.00, in every
replicate of every condition. Every split the called network misses is
therefore lost in calling, not in network estimation.

**CliqueSNV loses haplotypes by merging near neighbours.** It called 3.2 of
6.5 haplotypes at theta = 0.005 and 5.7 of 8.6 at theta = 0.02. On average
1.6 to 2.0 calls per sample stood for two or more true haplotypes, which in
a coalescent sample are often one or two sites apart. Its spurious calls were
near misses, a mean of 2.7 to 2.8 sites from the nearest true haplotype,
not chimeras of distant ones. The cost to the network grows as diversity
falls: at theta = 0.005 the called network shows 42% of the true splits, at
0.02 it shows 73%. Among the haplotypes CliqueSNV did call exactly, the
topology was mostly right (split recall 1.00 at theta = 0.005 and 0.80
at 0.02, from the 4 and 5 replicates with at least four exact calls to
score). This matches
the propagation result in `ngs_end_to_end.csv`: missing haplotypes cost
tips, not topology. Here they also cost the splits that only the missing
haplotypes carried.

**VILOCA is near perfect, but only over 201 bp.** It recovered 99% of the
true local haplotypes with no spurious calls and frequency error 0.020 to
0.033, and its window networks match the truth. A 201 bp window holds little
of the genealogy, though: on average 2.8 haplotypes and 0.13 informative
splits per window at theta = 0.005, and 5.7 haplotypes and 1.7 splits at
0.02. Only 13% of windows at theta = 0.005 held any informative split, so the
VILOCA network scores at that diversity rest on 6 of the 10 replicates. The
windows are not joined into full-length haplotypes, so VILOCA output gives a
network for one region at a time, and a TCS analysis of a whole amplicon
needs a full-length caller.

**Cost.** CliqueSNV took 2 to 3 seconds a sample, VILOCA 7 to 9 minutes on
4 cores.

## PredictHaplo

PredictHaplo 2.1.4 was run on the same 20 samples at 2,000×. It completed
on 0 of 10 at theta = 0.005 and 2 of 10 at theta = 0.02. Every failure was
the same: PredictHaplo tiles local windows of about 420 bp along the genome,
the last window is shorter than the read overlap it requires, it finds no
reads there, and it stops with a floating-point exception or a segmentation
fault before writing any global haplotypes. The options that might avoid
this (`--min_overlap_factor`, `--local_window_size_factor`,
`--reconstruction_stop`) either are rejected as unrecognized by the
Bioconda build despite being listed in its help, or did not stop the crash.
Single-end reads give it 0 reads at all.

On the two samples where it finished, it called 3 haplotypes each, against
10 and 8 true ones, for mean recall 0.16 and precision 0.50; 2 and 3 of its
calls stood for two or more true haplotypes, and the called networks showed
17% and 60% of the true splits. Two samples are too few to compare with the other callers, so
PredictHaplo is not in the table above. To see whether read length or genome length drives the crash, it was run on
4 further samples at theta = 0.02 for each of 2 × 150 and 2 × 250 reads on
1.2 kb and 3 kb genomes: it completed 0 of 4 and 0 of 4 with 150 bp reads,
and 2 of 4 (1.2 kb) and 1 of 4 (3 kb) with 250 bp reads. Neither a longer
genome nor shorter reads avoids it. The window is about 1.7 read lengths
(420 bp for 250 bp reads) and a read must cover 85% of it, so whether the
last window can hold any reads depends on where the tiling happens to end;
with the overlap requirement relaxed to 50% the last window did get reads,
and PredictHaplo crashed with a segmentation fault instead. As installed
from Bioconda, PredictHaplo 2.1.4 is not usable on this design.

## CliqueSNV across read depth

| theta | depth | haplotype recall | precision | split recall, called network |
| :-- | --: | :-- | :-- | :-- |
| 0.005 | 500× | 0.25 [0.15, 0.36] | 0.67 [0.41, 0.92] | 0.20 [0.01, 0.40] |
| 0.005 | 2,000× | 0.42 [0.29, 0.55] | 0.81 [0.59, 1.00] | 0.42 [0.18, 0.66] |
| 0.005 | 5,000× | 0.47 [0.36, 0.57] | 0.82 [0.66, 0.99] | 0.49 [0.26, 0.72] |
| 0.02 | 500× | 0.12 [0.07, 0.17] | 0.38 [0.24, 0.52] | 0.35 [0.23, 0.47] |
| 0.02 | 2,000× | 0.46 [0.38, 0.54] | 0.68 [0.58, 0.78] | 0.73 [0.58, 0.88] |
| 0.02 | 5,000× | 0.49 [0.40, 0.59] | 0.64 [0.52, 0.75] | 0.80 [0.69, 0.91] |

Depth matters up to about 2,000× and little beyond it. Above that,
CliqueSNV's limit is resolving haplotypes a site or two apart, which more
reads do not fix.

## What this means for the manuscript

The NGS leg can now be described as validated end to end, with the caveat
stated plainly: with default settings, the haplotype caller, not the network
method, sets the accuracy of a reads-to-network analysis. Full-length calling
with CliqueSNV recovers about half the haplotypes of a low-diversity sample
and three quarters of its genealogy's splits at theta = 0.02. Window-based
calling with VILOCA is accurate but local. Users should sequence to at least
2,000× and treat a network from called haplotypes as a lower bound on the
sample's haplotype diversity.

Limits of this run: one sample size (10), one haplotype frequency profile
(1 / rank), one read design, default caller settings, no indels or
recombination, and 5 rather than 10 VILOCA replicates at theta = 0.02.
ShoRAH was not run, and PredictHaplo completed on too few samples to
score (above).

## Bugs found and fixed while running this

* `score_calls()` turned an `ngs_haplotypes` data frame into a vector of its
  seven columns, so every call from `call_haplotypes()` was scored as seven
  spurious haplotypes. The caller leg of `val_ngs_end_to_end()` had never run
  against a real caller, so this was never caught. It now takes caller output
  directly.
* `score_calls()` compared a window-based caller's haplotypes with the truth
  from position 1, not from the window's start. It now cuts the truth to the
  window and merges true haplotypes that are identical there.
* `read_calls()` stopped with "arguments imply differing number of rows" on
  any VILOCA or ShoRAH window with no haplotype above the posterior
  threshold. Such windows are now skipped.
* `call_haplotypes(caller = "predicthaplo")` passed PredictHaplo a
  coordinate-sorted SAM. PredictHaplo pairs mates by reading them one after
  the other, so it read 0 reads and crashed every time. The SAM is now
  sorted by name. It also read the first `ph_*.fas` file in alphabetical
  order, which is a partial reconstruction; it now reads the widest
  `ph_global_<start>_<end>.fas`.
* VILOCA's multi-process window step sometimes fails with "b2w run not
  successful" (a race on the BAM file). `call_haplotypes()` now retries once,
  then retries single-threaded.

## Reproducing

```sh
micromamba create -n tcsr-ngs -c conda-forge -c bioconda \
  cliquesnv=2.0.3 viloca=1.2.0 minimap2 samtools
micromamba activate tcsr-ngs
Rscript inst/validation/reads_to_network/reads_to_network.R 10 r2n_output
```

The `reads-to-network` job in `.github/workflows/validation.yaml` does this
weekly and on demand, and fails if a recall or precision mean leaves the
committed interval by more than 0.1 (`check_reads_to_network()`). VILOCA's
sampler is stochastic, so the check tolerates run-to-run noise rather than
requiring exact values.
