#!/usr/bin/env python3
"""Write the terminal N bp of every contig end as FASTA.

Header: >contig|5p|<start0>  or  >contig|3p|<start0>, where start0 is the 0-based
offset of the window on the full contig, so hits can be mapped back.
Contigs shorter than 2*N give one window per end that may overlap.
Usage: terminal_windows.py assembly.fa[.gz] N out.fa [--fraction F]
  --fraction F  use F * contig length instead of N (e.g. 0.02 = terminal 2%)
"""
import argparse
import gzip


def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name = line[1:].split()[0].split("|")[-1]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


ap = argparse.ArgumentParser()
ap.add_argument("fasta")
ap.add_argument("n", type=int)
ap.add_argument("out")
ap.add_argument("--fraction", type=float, default=0)
a = ap.parse_args()
with open(a.out, "w") as out:
    for name, seq in fasta(a.fasta):
        L = len(seq)
        n = max(1, int(L * a.fraction)) if a.fraction else min(a.n, L)
        out.write(f">{name}|5p|0\n{seq[:n]}\n")
        out.write(f">{name}|3p|{L - n}\n{seq[L - n:]}\n")
