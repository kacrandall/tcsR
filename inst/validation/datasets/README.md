# Validation data sets

Each folder is one data set: an alignment, `expected.yaml` with the
results it should give, and optionally the GML file written by TCS 1.21
for the same alignment. Run them all with

```r
tcsR::validate_dataset(system.file("validation", "datasets", package = "tcsR"))
```

or a folder of your own with `validate_dataset("path/to/my_datasets")`.

To add a data set, make a folder with the alignment and an
`expected.yaml`:

```yaml
name: My data
alignment: my_alignment.fasta   # FASTA or NEXUS
prob: 0.95                      # optional
n_haplotypes: 25
limit: 11
n_networks: 2
network_length: 40              # optional
n_intermediates: 12             # optional
tcs_gml: my_alignment.gml       # optional: TCS 1.21 output to compare with
```

Keys left out are not checked. With `tcs_gml`, the haplotype grouping and
the path lengths (in steps) between every pair of haplotypes are compared
with the TCS 1.21 network.

The two included data sets hold values recorded from tcsR itself, so for
now they only guard against unintended changes. They become independent
checks once confirmed against TCS 1.21 or the published networks.
