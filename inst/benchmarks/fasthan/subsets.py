"""Nested SARS-CoV-2 subsets (200 < 500 < 1000 < 2000 < 5000 < 10000).
The 1,000 set is the earlier tcsR benchmark set; the others are drawn with seed 1.
usage: subsets.py aligned.fasta n1000.strains.txt outdir"""
import random, sys
aln, s1000, out = sys.argv[1:4]
seqs, order = {}, []
name = None
for line in open(aln):
    if line.startswith(">"):
        name = line[1:].strip(); order.append(name); seqs[name] = []
    else:
        seqs[name].append(line.strip())
k1000 = [s for s in (l.strip() for l in open(s1000)) if s in seqs]
rest = [s for s in order if s not in set(k1000)]
rng = random.Random(1)
a = k1000[:]; rng.shuffle(a)
b = rest[:]; rng.shuffle(b)
sets = {200: a[:200], 500: a[:500], 1000: k1000, 2000: k1000 + b[:1000],
        5000: k1000 + b[:4000], 10000: order}
for n, names in sets.items():
    L = len("".join(seqs[names[0]]))
    with open(f"{out}/N{n}.fasta", "w") as f, open(f"{out}/N{n}.phy", "w") as p, \
         open(f"{out}/N{n}.names.tsv", "w") as m:
        p.write(f"{len(names)} {L}\n"); m.write("id\tstrain\n")
        for i, s in enumerate(names, 1):
            sid = f"S{i:06d}"; q = "".join(seqs[s])
            f.write(f">{sid}\n{q}\n"); p.write(f"{sid} {q}\n"); m.write(f"{sid}\t{s}\n")
    print(n, len(names))
