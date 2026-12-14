#!/usr/bin/env python3
"""Choose SARS-CoV-2 genomes with full metadata, spread over space and time.

Reads a Nextstrain-style metadata TSV (plain, .gz, .xz or .zst). Keeps human
genomes with a strain name, an exact collection date (YYYY-MM-DD), a region and a country,
length >= 29,000 and, where the columns exist, good Nextclade QC and
coverage >= 0.95. Then samples evenly across region x collection-month
cells: each round takes one random genome from every cell that still has
any, until `n` genomes are chosen.

usage: sample_genomes.py metadata.tsv[.zst|.xz|.gz] n out_prefix [seed]
writes out_prefix.strains.txt, out_prefix.metadata.tsv, out_prefix.counts.txt
"""
import csv, gzip, lzma, random, re, subprocess, sys
from collections import defaultdict

path, n, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
csv.field_size_limit(10**8)

def opener(p):
    if p.endswith(".zst"):
        return subprocess.Popen(["zstd", "-dc", p], stdout=subprocess.PIPE,
                                text=True).stdout
    if p.endswith(".xz"):
        return lzma.open(p, "rt")
    if p.endswith(".gz"):
        return gzip.open(p, "rt")
    return open(p)

KEEP = ["strain", "genbank_accession", "date", "region", "country", "division",
        "location", "host", "Nextstrain_clade", "pango_lineage", "Nextclade_pango",
        "clade_nextstrain", "clade_who", "length", "coverage", "missing_data",
        "QC_overall_status", "sex", "age", "date_submitted", "originating_lab",
        "submitting_lab"]
day = re.compile(r"^\d{4}-\d{2}-\d{2}$")
missing = {"", "?", "NA", "nan", "None", "unknown", "Unknown"}

EXTRA = ["division", "location", "pango_lineage", "Nextclade_pango",
         "clade_nextstrain", "clade_who", "age", "sex", "originating_lab",
         "submitting_lab"]

# Pass 1: filter, remembering only the row number of each passing record in
# its region x month cell (all of Nextstrain's ~9M records would not fit in
# memory as dictionaries).
total = with_date = passed = 0
cells = defaultdict(list)
seen = set()
filled = defaultdict(int)          # passing records with each extra field
rd = csv.DictReader(opener(path), delimiter="\t")
cols = [c for c in KEEP if c in rd.fieldnames]
for i, r in enumerate(rd):
    total += 1
    if not day.match(r.get("date", "")):
        continue
    with_date += 1
    if r.get("strain", "") in missing or r["strain"] in seen:
        continue      # sequences are looked up by strain name
    if r.get("region", "") in missing or r.get("country", "") in missing:
        continue
    if r.get("host", "Homo sapiens") not in ("Homo sapiens", "human", "Human"):
        continue
    try:
        if int(float(r.get("length") or 0)) < 29000:
            continue
        if "coverage" in r and r["coverage"] not in missing and float(r["coverage"]) < 0.95:
            continue
    except ValueError:
        continue
    if r.get("QC_overall_status", "good") not in ("good", ""):
        continue
    passed += 1
    seen.add(r["strain"])
    for c in EXTRA:
        if r.get(c, "") not in missing:
            filled[c] += 1
    cells[(r["region"], r["date"][:7])].append(i)
del seen

rng = random.Random(seed)
for v in cells.values():
    rng.shuffle(v)
picked = []
keys = sorted(cells)
depth = 0
while len(picked) < n:
    added = 0
    for k in keys:
        if depth < len(cells[k]) and len(picked) < n:
            picked.append(cells[k][depth]); added += 1
    if not added:
        break
    depth += 1
n_cells = len(cells)
del cells

# Pass 2: read the chosen records, in the order they were picked.
want = {i: j for j, i in enumerate(picked)}
chosen = [None] * len(picked)
for i, r in enumerate(csv.DictReader(opener(path), delimiter="\t")):
    if i in want:
        chosen[want[i]] = {c: r.get(c, "") for c in cols}

with open(prefix + ".strains.txt", "w") as f:
    f.write("\n".join(r["strain"] for r in chosen) + "\n")
with open(prefix + ".metadata.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["sample"] + cols, delimiter="\t",
                       extrasaction="ignore")
    w.writeheader()
    for r in chosen:
        w.writerow(dict(r, sample=r["strain"]))
with open(prefix + ".counts.txt", "w") as f:
    f.write(f"records\t{total}\nexact_date\t{with_date}\n"
            f"date_region_country_complete_good\t{passed}\n"
            f"region_month_cells\t{n_cells}\nchosen\t{len(chosen)}\n")
    for c in EXTRA:
        f.write(f"passing_with_{c}\t{filled[c]}\n")
    f.write(f"regions\t{len({r['region'] for r in chosen})}\n"
            f"countries\t{len({r['country'] for r in chosen})}\n"
            f"date_range\t{min(r['date'] for r in chosen)}\t{max(r['date'] for r in chosen)}\n")
sys.stderr.write(open(prefix + ".counts.txt").read())
