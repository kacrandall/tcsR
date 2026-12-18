# Committed validation output

The run these tables were taken from, so that the values in
`inst/validation/expected.csv` can be traced to the replicates behind them.

| File | Contents | Replicates |
| :-- | :-- | :-- |
| `recovery.csv` | network recovery against simulated genealogies (Table 1) | 50 per condition |
| `homoplasy.csv` | homoplasy arm of Table 2 (gamma shape Inf, 1, 0.3, 0.1) | 500 per condition |
| `arg_recombination.csv` | recombination arm of Table 2 (rho 0, 2, 10, 50) | 500 per condition |
| `table2.csv` | Table 2 with 95% intervals, pooled condition | derived |
| `table2_noise_floor.csv` | the same condition drawn twice, as a noise floor | derived |
| `stats.csv` | summary statistics against pegas (Table 4) | 33 |
| `stats_extra.csv` | the statistics that had no comparison (Table 4b) | 33 |
| `association.csv` | type I error and power of the association tests (Table 5) | 2,000 per effect size, 1,819 usable |
| `table5.csv` | Table 5 with 95% Wilson intervals | derived |
| `ngs_end_to_end.csv` | reads to network; caller leg skipped where no caller is installed | 10 per theta |
| `../reads_to_network/results/` | reads to network with CliqueSNV and VILOCA run for real; see `../reads_to_network/RESULTS.md` | 10 per condition |

tcsR 0.1.3, R 4.3.3, four cores. Regenerate with
`run_validation(out_dir, reps = 100, table2_reps = 500, assoc_reps = 2000, cores = 4)` and check
with `check_published_tables(out_dir)`; the `validation` workflow does both.

`gamma shape = Inf` in `homoplasy.csv` and `rho = 0` in
`arg_recombination.csv` are the same condition under different seeds
(5000 + r against 7000 + r). They are pooled in `table2.csv` and compared in
`table2_noise_floor.csv`.

A replicate is skipped when the true genealogy offers no split of a usable size to plant the effect on, which is why 1,819 of the 2,000 attempts yield a row. The skipped indices depend only on the replicate number, so the same 1,819 are used at every effect size and the design stays paired.
