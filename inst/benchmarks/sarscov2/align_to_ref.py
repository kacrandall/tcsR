#!/usr/bin/env python3
"""Pseudo-align SARS-CoV-2 genomes to the reference with minimap2.

Each genome is mapped to the reference (MN908947.3); bases are placed at
their reference coordinates, insertions relative to the reference are
dropped, deletions become '-', and uncovered positions become 'N'. The
problematic 5' and 3' ends (positions 1-55 and 29804-29903, as masked by
Nextstrain) are set to 'N'. Output is an aligned FASTA of reference length.

usage: align_to_ref.py reference.fasta sequences.fasta out.fasta [threads]
"""
import re, subprocess, sys

ref_path, seq_path, out_path = sys.argv[1:4]
threads = sys.argv[4] if len(sys.argv) > 4 else "4"
ref = "".join(l.strip() for l in open(ref_path) if not l.startswith(">"))
L = len(ref)
MASK5, MASK3 = 55, 100
cig = re.compile(r"(\d+)([MIDNSHP=X])")

p = subprocess.Popen(["minimap2", "-a", "-x", "asm20", "--secondary=no",
                      "--sam-hit-only", "-t", threads, ref_path, seq_path],
                     stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
seen = set()
n = 0
with open(out_path, "w") as out:
    for line in p.stdout:
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x904 or f[0] in seen:      # unmapped, secondary, supplementary
            continue
        seen.add(f[0])
        pos, seq = int(f[3]) - 1, f[9].upper()
        aln = ["N"] * L
        q = 0
        for num, op in cig.findall(f[5]):
            num = int(num)
            if op in "M=X":
                aln[pos:pos + num] = seq[q:q + num]
                pos += num; q += num
            elif op in "IS":
                q += num
            elif op in "DN":
                aln[pos:pos + num] = "-" * num
                pos += num
        s = "".join(aln[:L])
        s = "N" * MASK5 + s[MASK5:L - MASK3] + "N" * MASK3
        s = re.sub(r"[^ACGTRYSWKMBDHVN-]", "N", s)
        out.write(">" + f[0] + "\n" + s + "\n")
        n += 1
p.wait()
sys.stderr.write(f"aligned {n} genomes to {L} reference sites\n")
