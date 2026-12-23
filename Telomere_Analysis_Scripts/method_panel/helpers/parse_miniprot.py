#!/usr/bin/env python3
"""Pick the best miniprot model (most matching residues) and report it.

miniprot ##PAF columns: qname qlen qs qe strand tname tlen ts te nmatch blocklen mapq tags...
The ##STA line that follows a ##PAF line holds the translated model.
Usage: parse_miniprot.py out.gff label proteins_to_append.faa >> hits.tsv
"""
import sys

gff, lab, faa = sys.argv[1:4]
best, cur = None, None
for line in open(gff):
    if line.startswith("##PAF"):
        cur = line.rstrip("\n").split("\t")[1:]
    elif line.startswith("##STA") and cur is not None:
        aa = line.rstrip("\n").split("\t")[1]
        nmatch = int(cur[9])
        if best is None or nmatch > best[0]:
            best = (nmatch, cur, aa)
        cur = None
if best is None:
    print(f"{lab}\tNA\tNA\tNA\tNA\t0\t0\t0\tNA\tNA\t0")
    sys.exit()
nmatch, f, aa = best
tags = {t.split(":")[0]: t.split(":")[-1] for t in f[12:] if t.count(":") >= 2}
qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
ident = nmatch / max(1, int(f[10]))
npos = int(tags.get("np", 0))
print(f"{lab}\t{f[5]}\t{f[7]}\t{f[8]}\t{f[4]}\t{ident:.3f}\t{npos / max(1, int(f[10])):.3f}\t"
      f"{(qe - qs) / qlen:.3f}\t{tags.get('fs', 0)}\t{tags.get('st', 0)}\t{len(aa.replace('*', ''))}")
with open(faa, "a") as o:
    o.write(f">{lab}_TERT_miniprot\n{aa.replace('*', 'X')}\n")
