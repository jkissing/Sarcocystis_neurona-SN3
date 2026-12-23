#!/usr/bin/env python3
"""Find telomere-like tandem tracts in an assembly and say where they sit.

For each contig and motif (both strands) every perfect tandem tract of
>= --min-bp is reported with its distance to the nearest contig end. A contig end
"has a telomere" when a tract of >= --tel-bp lies within --edge bp of it.
Also writes per-contig end composition (AT%, first/last 60 bp) for inspection.

Outputs
  <prefix>.tracts.tsv    every tract >= min-bp
  <prefix>.ends.tsv      one row per contig end (5'/3') with best tract nearby
  <prefix>.contigs.tsv   contig lengths
"""
from __future__ import annotations

import argparse
import gzip
import re

MOTIFS = {
    "TTTAGGG": "coccidian",
    "TTCAGGG": "plasmodium",
    "TTTAGG": "cryptosporidium",
    "TTAGGG": "vertebrate",
    "TTAGG": "insect",
}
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
                h = line[1:].strip()
                # ENA headers: ENA|ACC|ACC.1 description ... contig: name
                name = h.split()[0].split("|")[-1]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf).upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("prefix")
    ap.add_argument("--label", default="")
    ap.add_argument("--min-bp", type=int, default=18)
    ap.add_argument("--tel-bp", type=int, default=50)
    ap.add_argument("--edge", type=int, default=10000)
    a = ap.parse_args()

    rx = []
    for m, grp in MOTIFS.items():
        for strand, mm in (("+", m), ("-", rc(m))):
            rx.append((m, grp, strand, re.compile(f"(?:{mm})+")))

    with open(a.prefix + ".tracts.tsv", "w") as tt, open(a.prefix + ".ends.tsv", "w") as et, \
            open(a.prefix + ".contigs.tsv", "w") as ct:
        tt.write("assembly\tcontig\tcontig_len\tmotif\tgroup\tstrand\tstart\tend\ttract_bp\tdist_to_end\tend_side\n")
        et.write("assembly\tcontig\tcontig_len\tend_side\tbest_motif\tbest_tract_bp\tbest_dist\t"
                 "telomere_call\ttelomeric_bp_in_edge\tAT_pct_1kb\tterminal_60bp\n")
        ct.write("assembly\tcontig\tlength\tGC_pct\n")
        for name, seq in fasta(a.fasta):
            L = len(seq)
            gc = (seq.count("G") + seq.count("C")) / max(1, L - seq.count("N")) * 100
            ct.write(f"{a.label}\t{name}\t{L}\t{gc:.2f}\n")
            best = {"5p": (None, 0, None), "3p": (None, 0, None)}
            cov = {"5p": bytearray(min(a.edge, L)), "3p": bytearray(min(a.edge, L))}
            for m, grp, strand, r in rx:
                for hit in r.finditer(seq):
                    s, e = hit.start(), hit.end()
                    tl = e - s
                    if tl >= 14:  # >= 2 copies: count toward terminal telomeric bp
                        n5 = len(cov["5p"])
                        for i in range(max(0, s), min(e, n5)):
                            cov["5p"][i] = 1
                        lo = L - len(cov["3p"])
                        for i in range(max(s, lo), e):
                            cov["3p"][i - lo] = 1
                    if tl < a.min_bp:
                        continue
                    d5, d3 = s, L - e
                    side = "5p" if d5 <= d3 else "3p"
                    d = min(d5, d3)
                    tt.write(f"{a.label}\t{name}\t{L}\t{m}\t{grp}\t{strand}\t{s}\t{e}\t{tl}\t{d}\t{side}\n")
                    if d <= a.edge and tl > best[side][1]:
                        best[side] = (m + strand, tl, d)
            for side in ("5p", "3p"):
                win = seq[:1000] if side == "5p" else seq[-1000:]
                at = (win.count("A") + win.count("T")) / max(1, len(win)) * 100
                term = seq[:60] if side == "5p" else seq[-60:]
                m, tl, d = best[side]
                call = "yes" if tl >= a.tel_bp else "no"
                et.write(f"{a.label}\t{name}\t{L}\t{side}\t{m or '-'}\t{tl}\t{'' if d is None else d}\t"
                         f"{call}\t{sum(cov[side])}\t{at:.1f}\t{term}\n")


if __name__ == "__main__":
    main()
