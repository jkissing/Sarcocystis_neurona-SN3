#!/usr/bin/env python3
"""Parse TRF -ngs output for terminal windows back onto full-contig coordinates.

Usage: parse_trf_ends.py end5kb.fa trf.ngs label > trf_ends.tsv
Window headers are contig|5p|offset or contig|3p|offset (terminal_windows.py).
"""
import sys

fa, ngs, lab = sys.argv[1:4]
wlen = {}
name = None
for line in open(fa):
    if line.startswith(">"):
        name = line[1:].strip()
    else:
        wlen[name] = len(line.strip())

print("assembly\tcontig\tend_side\tstart\tend\tperiod\tcopies\tpct_match\tscore\tconsensus\t"
      "dist_to_end\tin_terminal_500bp")
win = None
for line in open(ngs):
    if line.startswith("@"):
        win = line[1:].strip()
        continue
    f = line.split()
    if len(f) < 14 or win is None:
        continue
    ctg, side, off = win.rsplit("|", 2)
    off = int(off)
    s, e = int(f[0]) - 1 + off, int(f[1]) + off
    d = s if side == "5p" else (off + wlen[win]) - e
    print(f"{lab}\t{ctg}\t{side}\t{s}\t{e}\t{f[2]}\t{f[3]}\t{f[5]}\t{f[7]}\t{f[13]}\t{d}\t"
          f"{'yes' if d <= 500 else 'no'}")
