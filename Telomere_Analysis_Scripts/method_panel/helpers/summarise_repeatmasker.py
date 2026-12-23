#!/usr/bin/env python3
"""Summarise a RepeatMasker -noint .out file by contig-end position.

Rows: one per contig end (5p/3p) with masked bp in the terminal 10 kb, plus the simple
repeat units ((TTTAGGG)n etc.) overlapping the terminal 1 kb; and one __GENOME__ row with
genome-wide masked % and terminal-vs-interior masked %.
Usage: summarise_repeatmasker.py genome.fa.out genome.fa label
"""
import sys
from collections import defaultdict

out, fa, lab = sys.argv[1:4]
E10, E1 = 10000, 1000
clen, name = {}, None
for line in open(fa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        clen[name] = 0
    else:
        clen[name] += len(line.strip())

ivs = defaultdict(list)
for line in open(out):
    f = line.split()
    if len(f) < 11 or not f[0].isdigit():
        continue
    ivs[f[4]].append((int(f[5]) - 1, int(f[6]), f[9], f[10]))


def ov(a, b, c, d):
    return max(0, min(b, d) - max(a, c))


print("assembly\tcontig\tcontig_len\tend_side\tmasked_bp_terminal10kb\tpct_terminal10kb\tunits_in_terminal1kb")
tot_m = term_m = term_av = 0
for c, L in clen.items():
    wins = {"5p": (0, min(E10, L)), "3p": (max(0, L - E10), L)}
    w1 = {"5p": (0, min(E1, L)), "3p": (max(0, L - E1), L)}
    for s, e, rep, cls in ivs[c]:
        tot_m += e - s
    for side, (a, b) in wins.items():
        m = sum(ov(s, e, a, b) for s, e, _, _ in ivs[c])
        units = sorted({rep for s, e, rep, _ in ivs[c] if ov(s, e, *w1[side]) > 0})
        term_m += m
        term_av += b - a
        print(f"{lab}\t{c}\t{L}\t{side}\t{m}\t{100 * m / max(1, b - a):.1f}\t{','.join(units[:8])}")
G = sum(clen.values())
inner_m, inner_av = tot_m - term_m, G - term_av
print(f"{lab}\t__GENOME__\t{G}\tall\t{tot_m}\t{100 * tot_m / G:.2f}\t"
      f"terminal10kb_pct={100 * term_m / max(1, term_av):.2f};interior_pct={100 * inner_m / max(1, inner_av):.2f}")
