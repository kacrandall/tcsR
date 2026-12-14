#!/usr/bin/env python3
"""Stream a (possibly compressed) FASTA and keep the named records.
usage: extract_fasta.py sequences.fasta[.zst|.xz|.gz] strains.txt out.fasta"""
import gzip, lzma, subprocess, sys
src, names, out = sys.argv[1:4]
want = set(l.strip() for l in open(names) if l.strip())
if src.endswith(".zst"):
    fh = subprocess.Popen(["zstd", "-dc", src], stdout=subprocess.PIPE, text=True).stdout
elif src.endswith(".xz"):
    fh = lzma.open(src, "rt")
elif src.endswith(".gz"):
    fh = gzip.open(src, "rt")
else:
    fh = open(src)
keep = False; found = 0
with open(out, "w") as o:
    for line in fh:
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            keep = name in want
            found += keep
        if keep:
            o.write(line)
sys.stderr.write(f"found {found} of {len(want)}\n")
