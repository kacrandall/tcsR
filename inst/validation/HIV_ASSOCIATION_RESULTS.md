# omeClust and deepBreaks on the HIV-1 env data

Re-run on 16 December 2026 so that the paper's validation section cites a
saved run rather than an earlier report. Script: `hiv_association.R`
(tcsR 0.1.3 installed from `main`, R 4.3.3, four-core Linux container;
omeClust 1.1.9 and deepBreaks 1.1.2 from PyPI, with pandas 2.2.3 and
scikit-learn 1.5.2). Both tools were run through tcsR's wrappers,
`omeclust_test()` and `deepbreaks_test()`.

## Data

HIV-1 *env* clones from the Louisiana transmission case (Metzker et al.
2002, PNAS 99:14292; `inst/extdata/HIV_LA_env.fasta`): 132 sequences,
939 aligned sites, 124 haplotypes, 95% connection limit 13 steps, 30
networks. The phenotype is the sample group taken from the sequence
names: 53 patient, 53 victim, 26 Louisiana controls.

## omeClust (`omeclust_tests.csv`, `omeclust_community_by_group.csv`)

| | |
|---|---|
| communities | 17 (omeClust reports 3 major clusters) |
| NMI between community and group | 0.810 |
| permutation p (B = 999) | 0.001 |
| purity (share in their community's most common group) | 1.000 |

Every community holds sequences of one group only. The patient's 53
sequences form a single community (C15), the victim's 53 another (C14),
and the 26 unrelated control sequences split into 15 small communities of
1 to 6 sequences. omeClust also names `group` as the most influential
metadata variable for its clustering.

## deepBreaks (`deepbreaks_models.csv`, `deepbreaks_top_sites.csv`, `deepbreaks_top_features.csv`)

Classification of the same three groups, 10-fold cross-validation.

| model | accuracy | AUC | F1 |
|---|---|---|---|
| random forest | 0.9923 | 1.000 | 0.9896 |
| extra trees | 0.9923 | 1.000 | 0.9896 |
| logistic regression | 0.9923 | 1.000 | 0.9896 |
| gradient boosting | 0.9852 | 0.997 | 0.9823 |
| XGBoost | 0.9852 | 0.973 | 0.9823 |

Mean accuracy of the top five models: 0.9895. The highest-ranked feature
is site 71 (T), p = 4.2e-12, standing for a group of 90 collinear
positions; then sites 221, 534, 67, 269 and 50.

The report directory of the deepBreaks run is kept
(`deepbreaks_run/sequences_phenotype_2026-12-16_20-39-31`) without the
pickled model files. An earlier report bundled with the package
(`inst/extdata/deepbreaks`, used as a parser fixture) reports 96.2%
accuracy; it came from an earlier run and is superseded by this one.
