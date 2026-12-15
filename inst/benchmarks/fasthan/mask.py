"""Drop every alignment column that holds a gap or ambiguity code in any
sequence (what fastHaN modified_tcs and PopART do internally).
usage: mask.py in_prefix out_prefix   (reads/writes .phy and .fasta)"""
import sys
inp, out = sys.argv[1:3]
names, seqs = [], []
with open(inp + ".phy") as f:
    next(f)
    for line in f:
        n, s = line.split()
        names.append(n); seqs.append(s.upper())
L = len(seqs[0])
keep = [i for i in range(L) if all(s[i] in "ACGT" for s in seqs)]
ms = ["".join(s[i] for i in keep) for s in seqs]
with open(out + ".phy", "w") as p, open(out + ".fasta", "w") as f:
    p.write(f"{len(ms)} {len(keep)}\n")
    for n, s in zip(names, ms):
        p.write(f"{n} {s}\n"); f.write(f">{n}\n{s}\n")
print(f"{out}: kept {len(keep)} of {L} sites, {len(set(ms))} distinct sequences")
