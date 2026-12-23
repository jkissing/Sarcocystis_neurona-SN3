#!/usr/bin/env python3
"""3. Known and variant telomere motif scan of the terminal 500 bp of each contig end.

Panel: TTAGGG, TTTAGGG, CCCTAA (each with exact reverse complement), plus the variant
motifs TTGGTG and TGTGGG; every motif instance may carry up to --mismatch mismatches.
Counts non-overlapping instances per strand and the bp they cover.

Usage: 03_motif_scan_terminal500.py assembly.fa[.gz] label out.tsv [--window 500] [--mismatch 1]
"""
import argparse
import gzip

PANEL = ["TTAGGG", "TTTAGGG", "CCCTAA", "TTGGTG", "TGTGGG"]
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf).upper()
                name = line[1:].split()[0].split("|")[-1]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf).upper()


def count(seq, motif, mm):
    """Greedy non-overlapping instances with <= mm mismatches."""
    k, i, n, cov = len(motif), 0, 0, 0
    while i <= len(seq) - k:
        if sum(a != b for a, b in zip(seq[i:i + k], motif)) <= mm:
            n += 1
            cov += k
            i += k
        else:
            i += 1
    return n, cov


ap = argparse.ArgumentParser()
ap.add_argument("fasta")
ap.add_argument("label")
ap.add_argument("out")
ap.add_argument("--window", type=int, default=500)
ap.add_argument("--mismatch", type=int, default=1)
a = ap.parse_args()

with open(a.out, "w") as out:
    out.write("assembly\tcontig\tcontig_len\tend_side\tmotif\tfwd_instances\trev_instances\t"
              "covered_bp\tpct_window_covered\n")
    for name, seq in fasta(a.fasta):
        L = len(seq)
        for side, w in (("5p", seq[:a.window]), ("3p", seq[-a.window:])):
            for m in PANEL:
                nf, cf = count(w, m, a.mismatch)
                nr, cr = count(w, rc(m), a.mismatch) if rc(m) != m else (0, 0)
                cov = cf + cr
                out.write(f"{a.label}\t{name}\t{L}\t{side}\t{m}\t{nf}\t{nr}\t{cov}\t"
                          f"{100 * cov / max(1, len(w)):.1f}\n")
